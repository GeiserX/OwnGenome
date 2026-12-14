//! The local genome viewer (`og view serve`, `og_live::viewer`) on a
//! synthetic sample written here: a random 3 kb chr1 and 1 kb chr2
//! reference with its .fai, 30 reads on chr1 as a coordinate-sorted BAM with
//! its .bai, a bgzipped small-variant VCF with its .tbi and an SV VCF without
//! an index, each written byte by byte (no samtools or htslib).
//!
//! Moved here from tests/test_viewer.py, check for check: the config, the
//! locus check, the byte ranges, the refused paths and Host headers, the
//! loopback-only bind, and the page in a headless Chrome. New: a reversed
//! locus and a request a proxy forwarded are refused, and the VCF index the
//! viewer builds itself ("the VCF index the viewer serves" below).
//!
//! The browser check needs Chrome and the igv.js release versions.env pins
//! (downloaded once into the test's scratch and checked by sha256). Without
//! Chrome it says SKIP, and fails in CI. Its red control serves an empty
//! igv.min.js: the page must then report an error, not "ready".

use flate2::Compression;
use flate2::Crc;
use flate2::write::DeflateEncoder;
use og_browser::{Browser, Scratch, Value, chrome_or_skip, repo_root};
use og_live::viewer::{self, Config, Logger, Served, Server};
use pycompat::json;
use std::fs;
use std::io::{Read, Seek, SeekFrom, Write};
use std::net::{TcpStream, UdpSocket};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Arc, Mutex, mpsc};
use std::time::Duration;

const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

fn bgzf_block(data: &[u8]) -> Vec<u8> {
    bgzf_block_at(data, Compression::new(6))
}

/// A BGZF block at compression `level`; `Compression::none()` makes its
/// size depend on the length of `data` alone.
fn bgzf_block_at(data: &[u8], level: Compression) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), level);
    e.write_all(data).unwrap();
    let body = e.finish().unwrap();
    let mut crc = Crc::new();
    crc.update(data);
    let mut out = vec![0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff];
    out.extend(6u16.to_le_bytes());
    out.extend(b"BC");
    out.extend(2u16.to_le_bytes());
    out.extend(u16::try_from(body.len() + 25).unwrap().to_le_bytes());
    out.extend(&body);
    out.extend(crc.sum().to_le_bytes());
    out.extend(u32::try_from(data.len()).unwrap().to_le_bytes());
    out
}

fn reg2bin(beg: i64, end: i64) -> u32 {
    let end = end - 1;
    for (shift, off) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return (off + (beg >> shift)) as u32;
        }
    }
    0
}

/// The per-reference part of a BAI or TBI: every record (ref, beg, end)
/// sits in one BGZF block that starts at `rec_voff`.
fn binning_index(
    n_ref: usize,
    recs: &[(usize, i64, i64)],
    rec_voff: i64,
    end_voff: i64,
) -> Vec<u8> {
    let mut out = Vec::new();
    for r in 0..n_ref {
        let mine: Vec<_> = recs.iter().filter(|x| x.0 == r).collect();
        if mine.is_empty() {
            out.extend(0i32.to_le_bytes());
            out.extend(0i32.to_le_bytes());
            continue;
        }
        let mut bins: Vec<u32> = mine.iter().map(|&&(_, b, e)| reg2bin(b, e)).collect();
        bins.sort_unstable();
        bins.dedup();
        out.extend((bins.len() as i32).to_le_bytes());
        for b in bins {
            out.extend(b.to_le_bytes());
            out.extend(1i32.to_le_bytes());
            out.extend(rec_voff.to_le_bytes());
            out.extend(end_voff.to_le_bytes());
        }
        let last = mine.iter().map(|x| x.2).max().unwrap();
        let n_intv = ((last - 1) >> 14) + 1;
        out.extend((n_intv as i32).to_le_bytes());
        for _ in 0..n_intv {
            out.extend(rec_voff.to_le_bytes());
        }
    }
    out
}

/// A BAM of `reads` (ref index, 0-based pos, sequence), sorted, 50M each,
/// with its .bai.
fn write_bam(path: &Path, contigs: &[(String, String)], reads: &[(usize, i64, String)]) {
    let mut text = "@HD\tVN:1.6\tSO:coordinate\n".to_owned();
    for (n, s) in contigs {
        text.push_str(&format!("@SQ\tSN:{n}\tLN:{}\n", s.len()));
    }
    text.push_str("@RG\tID:S\tSM:S\n");
    let mut head = b"BAM\x01".to_vec();
    head.extend((text.len() as i32).to_le_bytes());
    head.extend(text.as_bytes());
    head.extend((contigs.len() as i32).to_le_bytes());
    for (n, s) in contigs {
        head.extend((n.len() as i32 + 1).to_le_bytes());
        head.extend(n.as_bytes());
        head.push(0);
        head.extend((s.len() as i32).to_le_bytes());
    }
    let code = |c: u8| "=ACMGRSVTWYHKDBN".bytes().position(|x| x == c).unwrap() as u8;
    let (mut body, mut recs) = (Vec::new(), Vec::new());
    for (i, (r, pos, seq)) in reads.iter().enumerate() {
        let name = format!("r{i}\0");
        let sb = seq.as_bytes();
        let packed: Vec<u8> = sb
            .chunks(2)
            .map(|c| (code(c[0]) << 4) | c.get(1).map_or(0, |&x| code(x)))
            .collect();
        let len = sb.len() as i64;
        let mut rec = Vec::new();
        rec.extend((*r as i32).to_le_bytes());
        rec.extend((*pos as i32).to_le_bytes());
        rec.push(name.len() as u8);
        rec.push(60);
        rec.extend((reg2bin(*pos, pos + len) as u16).to_le_bytes());
        rec.extend(1u16.to_le_bytes());
        rec.extend(0u16.to_le_bytes());
        rec.extend((len as i32).to_le_bytes());
        for v in [-1i32, -1, 0] {
            rec.extend(v.to_le_bytes());
        }
        rec.extend(name.as_bytes());
        rec.extend(((len as u32) << 4).to_le_bytes());
        rec.extend(&packed);
        rec.extend(std::iter::repeat_n(30u8, sb.len()));
        rec.extend(b"RGZS\0");
        body.extend((rec.len() as i32).to_le_bytes());
        body.extend(rec);
        recs.push((*r, *pos, pos + len));
    }
    let (b0, b1) = (bgzf_block(&head), bgzf_block(&body));
    let mut all = b0.clone();
    all.extend(&b1);
    all.extend(BGZF_EOF);
    fs::write(path, all).unwrap();
    let mut bai = b"BAI\x01".to_vec();
    bai.extend((contigs.len() as i32).to_le_bytes());
    bai.extend(binning_index(
        contigs.len(),
        &recs,
        (b0.len() as i64) << 16,
        ((b0.len() + b1.len()) as i64) << 16,
    ));
    fs::write(format!("{}.bai", path.display()), bai).unwrap();
}

/// A bgzipped VCF of `records` (chrom, 1-based pos, ref, alt, info), with
/// a .tbi when `index`.
fn write_vcf(
    path: &Path,
    contigs: &[(String, String)],
    records: &[(&str, i64, String, String, &str)],
    index: bool,
) {
    let (head, body) = vcf_text(contigs, records);
    let (b0, b1) = (bgzf_block(head.as_bytes()), bgzf_block(body.as_bytes()));
    let mut all = b0.clone();
    all.extend(&b1);
    all.extend(BGZF_EOF);
    fs::write(path, all).unwrap();
    if index {
        fs::write(
            format!("{}.tbi", path.display()),
            vcf_index_of(contigs, records, false),
        )
        .unwrap();
    }
}

/// The index of the VCF [`write_vcf`] writes for `records`, as BGZF: a
/// `.tbi`, or with `csi` a `.csi` (min_shift 14, depth 5, the tabix header
/// as its auxiliary data).
fn vcf_index_of(
    contigs: &[(String, String)],
    records: &[(&str, i64, String, String, &str)],
    csi: bool,
) -> Vec<u8> {
    let (head, body) = vcf_text(contigs, records);
    let (b0, b1) = (
        bgzf_block(head.as_bytes()).len() as i64,
        bgzf_block(body.as_bytes()).len() as i64,
    );
    let order: Vec<&str> = contigs.iter().map(|(n, _)| n.as_str()).collect();
    let mut names: Vec<&str> = records.iter().map(|r| r.0).collect();
    names.sort_by_key(|n| order.iter().position(|o| o == n));
    names.dedup();
    let nm: Vec<u8> = names.iter().flat_map(|n| n.bytes().chain([0])).collect();
    let recs: Vec<_> = records
        .iter()
        .map(|(c, p, r, _, _)| {
            let i = names.iter().position(|n| n == c).unwrap();
            (i, p - 1, p - 1 + r.len() as i64)
        })
        .collect();
    let mut conf = Vec::new();
    for v in [2, 1, 2, 0, i32::from(b'#'), 0, nm.len() as i32] {
        conf.extend(v.to_le_bytes());
    }
    conf.extend(&nm);
    let (rec_voff, end_voff) = (b0 << 16, (b0 + b1) << 16);
    let mut idx = Vec::new();
    if csi {
        idx.extend(b"CSI\x01");
        for v in [14, 5, conf.len() as i32] {
            idx.extend(v.to_le_bytes());
        }
        idx.extend(&conf);
        idx.extend((names.len() as i32).to_le_bytes());
        for r in 0..names.len() {
            let mut bins: Vec<u32> = recs
                .iter()
                .filter(|x| x.0 == r)
                .map(|&(_, b, e)| reg2bin(b, e))
                .collect();
            bins.sort_unstable();
            bins.dedup();
            idx.extend((bins.len() as i32).to_le_bytes());
            for b in bins {
                idx.extend(b.to_le_bytes());
                idx.extend(rec_voff.to_le_bytes());
                idx.extend(1i32.to_le_bytes());
                idx.extend(rec_voff.to_le_bytes());
                idx.extend(end_voff.to_le_bytes());
            }
        }
    } else {
        idx.extend(b"TBI\x01");
        idx.extend((names.len() as i32).to_le_bytes());
        idx.extend(&conf);
        idx.extend(binning_index(names.len(), &recs, rec_voff, end_voff));
    }
    let mut out = bgzf_block(&idx);
    out.extend(BGZF_EOF);
    out
}

/// The header and the record lines of a VCF of `records`.
fn vcf_text(
    contigs: &[(String, String)],
    records: &[(&str, i64, String, String, &str)],
) -> (String, String) {
    let mut head = "##fileformat=VCFv4.2\n".to_owned();
    for (n, s) in contigs {
        head.push_str(&format!("##contig=<ID={n},length={}>\n", s.len()));
    }
    head.push_str("##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n");
    head.push_str("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n");
    head.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    head.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n");
    let body: String = records
        .iter()
        .map(|(c, p, r, a, i)| format!("{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t{i}\tGT\t0/1\n"))
        .collect();
    (head, body)
}

/// A random sequence, the same on every run.
fn sequence(seed: &mut u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            *seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(*seed >> 62) as usize] as char
        })
        .collect()
}

/// The genome folder `gd`: reference/synthetic.fasta and sample S. The
/// FASTA path and the contigs.
/// The reads indexes of these tests go to their own cache folder, never
/// the account's.
fn reads_cache() -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("reads-index-cache");
    viewer::reads::set_cache_dir(&d);
    d
}

fn make_sample(gd: &Path) -> (PathBuf, Vec<(String, String)>) {
    reads_cache();
    let mut seed = 7;
    let contigs = vec![
        ("chr1".to_owned(), sequence(&mut seed, 3000)),
        ("chr2".to_owned(), sequence(&mut seed, 1000)),
    ];
    fs::create_dir_all(gd.join("reference")).unwrap();
    let fa = gd.join("reference/synthetic.fasta");
    let (mut fasta, mut fai, mut off) = (String::new(), String::new(), 0);
    for (n, s) in &contigs {
        off += n.len() + 2;
        fai.push_str(&format!("{n}\t{}\t{off}\t60\t61\n", s.len()));
        let lines: Vec<&str> = s
            .as_bytes()
            .chunks(60)
            .map(|c| std::str::from_utf8(c).unwrap())
            .collect();
        fasta.push_str(&format!(">{n}\n{}\n", lines.join("\n")));
        off += s.len() + lines.len();
    }
    fs::write(&fa, fasta).unwrap();
    fs::write(gd.join("reference/synthetic.fasta.fai"), fai).unwrap();
    let s = gd.join("S");
    for d in ["aligned", "vcf", "sv_merged"] {
        fs::create_dir_all(s.join(d)).unwrap();
    }
    let seq = &contigs[0].1;
    let reads: Vec<_> = (400..700)
        .step_by(10)
        .map(|p| (0, p as i64, seq[p..p + 50].to_owned()))
        .collect();
    write_bam(&s.join("aligned/S_sorted.bam"), &contigs, &reads);
    let r = &seq[450..451];
    let alt = "ACGT".replace(r, "")[..1].to_owned();
    write_vcf(
        &s.join("vcf/S.vcf.gz"),
        &contigs,
        &[("chr1", 451, r.to_owned(), alt, ".")],
        true,
    );
    write_vcf(
        &s.join("sv_merged/S_sv_consensus.vcf.gz"),
        &contigs,
        &[(
            "chr1",
            1000,
            seq[999..1000].to_owned(),
            "<DEL>".into(),
            "SVTYPE=DEL;END=1500",
        )],
        false,
    );
    (fa, contigs)
}

/// The config of the sample in `gd`, once the reads index is built.
fn sample_config(gd: &Path, fa: &Path, locus: Option<&str>) -> Config {
    let s = gd.join("S");
    ready(|| {
        viewer::build_config(
            "S",
            fa,
            Some(&s.join("aligned/S_sorted.bam")),
            Some(&s.join("vcf/S.vcf.gz")),
            Some(&s.join("sv_merged/S_sv_consensus.vcf.gz")),
            locus,
        )
        .unwrap()
    })
}

/// `config()` again until its reads index is no longer being prepared: the
/// viewer builds it in the background, after the reads are 2 s old.
fn ready(config: impl Fn() -> Config) -> Config {
    let t = std::time::Instant::now();
    loop {
        let c = config();
        match &c.pending {
            None => return c,
            Some(p) => assert!(
                t.elapsed() < Duration::from_secs(180),
                "the reads index is still being prepared: {p}"
            ),
        }
        std::thread::sleep(Duration::from_millis(100));
    }
}

/// The answer to one request: status, headers (lower-case names) and body.
fn get(
    port: u16,
    method: &str,
    path: &str,
    headers: &[(&str, &str)],
) -> (u16, Vec<(String, String)>, Vec<u8>) {
    let mut c = TcpStream::connect(("127.0.0.1", port)).unwrap();
    c.set_read_timeout(Some(Duration::from_secs(20))).unwrap();
    let mut req = format!("{method} {path} HTTP/1.1\r\n");
    if !headers.iter().any(|(k, _)| k.eq_ignore_ascii_case("host")) {
        req.push_str(&format!("Host: 127.0.0.1:{port}\r\n"));
    }
    for (k, v) in headers {
        req.push_str(&format!("{k}: {v}\r\n"));
    }
    req.push_str("\r\n");
    c.write_all(req.as_bytes()).unwrap();
    let mut raw = Vec::new();
    c.read_to_end(&mut raw).unwrap();
    let end = raw
        .windows(4)
        .position(|w| w == b"\r\n\r\n")
        .expect("a response head");
    let head = String::from_utf8(raw[..end].to_vec()).unwrap();
    let mut lines = head.split("\r\n");
    let code = lines
        .next()
        .unwrap()
        .split(' ')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    let hs = lines
        .filter_map(|l| l.split_once(':'))
        .map(|(k, v)| (k.trim().to_ascii_lowercase(), v.trim().to_owned()))
        .collect();
    (code, hs, raw[end + 4..].to_vec())
}

fn header<'a>(h: &'a [(String, String)], name: &str) -> Option<&'a str> {
    h.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str())
}

fn assets() -> PathBuf {
    repo_root().join("assets/viewer")
}

/// A stand-in igv.min.js for the HTTP checks, which never run it.
fn fake_igv(dir: &Path) -> PathBuf {
    let p = dir.join("igv.min.js");
    fs::write(&p, "// igv stand-in\n").unwrap();
    p
}

fn file_of(cfg: &Config, url: &str) -> Served {
    cfg.files[url.split('/').nth(1).unwrap().parse::<usize>().unwrap()].clone()
}

fn str_at<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    let mut v = v;
    for k in path {
        v = match v {
            Value::Object(m) => m.get(*k)?,
            Value::Array(a) => a.get(k.parse::<usize>().ok()?)?,
            _ => return None,
        };
    }
    match v {
        Value::Str(s) => Some(s),
        _ => None,
    }
}

fn tracks(v: &Value) -> Vec<Value> {
    match v {
        Value::Object(m) => match m.get("tracks") {
            Some(Value::Array(a)) => a.clone(),
            _ => Vec::new(),
        },
        _ => Vec::new(),
    }
}

#[test]
fn the_config_names_the_samples_files_and_checks_the_locus() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-config");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    assert_eq!(viewer::BIND, "127.0.0.1");
    assert_eq!(cfg.locus, "chr1:451");
    assert!(
        cfg.files[0].path().ends_with("reference/synthetic.fasta")
            && cfg.files[1].path().ends_with("synthetic.fasta.fai")
    );
    assert_eq!(
        str_at(&cfg.json, &["reference", "fastaURL"]),
        Some("data/0/synthetic.fasta")
    );
    let t = tracks(&cfg.json);
    let kinds: Vec<(String, String, String)> = t
        .iter()
        .map(|x| {
            (
                str_at(x, &["type"]).unwrap().to_owned(),
                str_at(x, &["format"]).unwrap().to_owned(),
                file_of(&cfg, str_at(x, &["url"]).unwrap()).name(),
            )
        })
        .collect();
    assert_eq!(
        kinds,
        [
            ("alignment".into(), "bam".into(), "S_sorted.bam".into()),
            ("variant".into(), "vcf".into(), "S.vcf.gz".into()),
            (
                "variant".into(),
                "vcf".into(),
                "S_sv_consensus.vcf.gz".into()
            ),
        ]
    );
    // The reads get the index the viewer builds from them, never the file
    // beside them; both URLs carry the reads' generation.
    let bam = gd.join("S/aligned/S_sorted.bam");
    let (url, index) = (
        str_at(&t[0], &["url"]).unwrap(),
        str_at(&t[0], &["indexURL"]).unwrap(),
    );
    assert_eq!(file_of(&cfg, url), Served::Reads(bam.clone()));
    assert_eq!(file_of(&cfg, index), Served::ReadsIndex(bam.clone()));
    assert!(index.ends_with("/S_sorted.bam.bai"), "{index}");
    let g = |u: &str| u.split('/').nth(2).unwrap().to_owned();
    assert!(g(url).len() == 16 && g(index) == g(url), "{url} {index}");
    // Each VCF gets the index the viewer builds from it, never the file
    // beside it; the SV VCF, which has none beside it, too. Both URLs carry
    // the VCF's generation, the same in both.
    for (track, vcf) in [
        (&t[1], "vcf/S.vcf.gz"),
        (&t[2], "sv_merged/S_sv_consensus.vcf.gz"),
    ] {
        let (url, index) = (
            str_at(track, &["url"]).unwrap(),
            str_at(track, &["indexURL"]).unwrap(),
        );
        assert!(index.ends_with(".vcf.gz.tbi"), "{index}");
        assert_eq!(file_of(&cfg, url), Served::Vcf(gd.join("S").join(vcf)));
        assert_eq!(
            file_of(&cfg, index),
            Served::PrivateTbi(gd.join("S").join(vcf))
        );
        let generation = |u: &str| u.split('/').nth(2).unwrap().to_owned();
        let g = generation(url);
        assert!(
            g.len() == 16 && g.bytes().all(|b| b.is_ascii_hexdigit()) && generation(index) == g,
            "{url} {index}"
        );
    }
    assert_eq!(viewer::WHOLE_LIMIT, LIMIT);
    // The same bytes Python's json.dumps(cfg, indent=1) wrote.
    assert!(cfg.to_json().starts_with("{\n \"sample\": \"S\",\n \"locus\": \"chr1:451\",\n \"reference\": {\n  \"id\": \"reference\""));
    assert_eq!(json::loads(&cfg.to_json()).unwrap(), cfg.json);

    assert_eq!(
        sample_config(&gd, &fa, None).locus,
        "chr1",
        "no locus opens the first contig"
    );
    for bad in [
        "chr9:100",
        "chr1:99999",
        "chr1;alert(1)",
        "BRCA1 x",
        "chr1:2000-1000",
    ] {
        assert!(
            viewer::build_config("S", &fa, None, None, None, Some(bad)).is_err(),
            "locus {bad} was accepted"
        );
    }
    // A BAM with no index beside it is shown too, through the viewer's own.
    fs::rename(
        gd.join("S/aligned/S_sorted.bam.bai"),
        scratch.path().join("bai"),
    )
    .unwrap();
    let c = ready(|| viewer::build_config("S", &fa, Some(&bam), None, None, None).unwrap());
    assert_eq!(
        tracks(&c.json).len(),
        1,
        "a BAM without an index: {:?}",
        c.notes
    );
    let e = viewer::build_config(
        "S",
        &gd.join("reference/none.fasta"),
        None,
        None,
        None,
        None,
    )
    .unwrap_err();
    assert!(e.contains("needs its FASTA and .fai"), "{e}");
}

#[test]
fn manta_diploid_svs_come_before_the_consensus() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-files");
    let s = scratch.path().join("S");
    fs::create_dir_all(s.join("sv_merged")).unwrap();
    fs::write(s.join("sv_merged/S_sv_consensus.vcf.gz"), "").unwrap();
    let f = viewer::sample_files(&s, "S");
    assert_eq!((f.reads, f.vcf), (None, None));
    assert_eq!(
        f.sv_vcf,
        Some(s.join("sv_merged/S_sv_consensus.vcf.gz")),
        "the consensus when Manta's is missing"
    );
    fs::create_dir_all(s.join("manta/results/variants")).unwrap();
    fs::write(s.join("manta/results/variants/diploidSV.vcf.gz"), "").unwrap();
    fs::create_dir_all(s.join("aligned")).unwrap();
    fs::write(s.join("aligned/S_sorted.cram"), "").unwrap();
    let f = viewer::sample_files(&s, "S");
    assert_eq!(
        f.sv_vcf,
        Some(s.join("manta/results/variants/diploidSV.vcf.gz"))
    );
    assert_eq!(f.reads, Some(s.join("aligned/S_sorted.cram")));
    fs::write(s.join("aligned/S_sorted.bam"), "").unwrap();
    assert_eq!(
        viewer::sample_files(&s, "S").reads,
        Some(s.join("aligned/S_sorted.bam")),
        "the BAM before the CRAM"
    );
}

/// An address of this machine that is not loopback, if it has one.
fn other_address() -> Option<String> {
    let so = UdpSocket::bind("0.0.0.0:0").ok()?;
    so.connect("192.0.2.1:9").ok()?;
    let ip = so.local_addr().ok()?.ip().to_string();
    (!ip.starts_with("127.") && ip != "0.0.0.0").then_some(ip)
}

#[test]
fn the_server_answers_only_what_the_config_names() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-http");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let srv = Server::start(&cfg, &assets(), &fake_igv(scratch.path()), 0, None).unwrap();
    let port = srv.port();

    let (code, h, body) = get(port, "GET", "/", &[]);
    let csp = header(&h, "content-security-policy").unwrap_or_default();
    assert!(
        code == 200 && String::from_utf8_lossy(&body).contains("igv.min.js"),
        "{code}"
    );
    assert!(
        csp.contains("connect-src 'self'")
            && csp.contains("default-src 'none'")
            && csp.contains("frame-ancestors 'none'"),
        "{csp}"
    );
    assert_eq!(csp, viewer::CSP);
    assert_eq!(header(&h, "x-content-type-options"), Some("nosniff"));
    assert_eq!(header(&h, "cache-control"), Some("no-store"));

    let (code, h, body) = get(port, "GET", "/config.json", &[]);
    assert_eq!(
        (code, header(&h, "content-type")),
        (200, Some("application/json"))
    );
    let sc = json::loads(std::str::from_utf8(&body).unwrap()).unwrap();
    assert_eq!(sc, cfg.json);
    let st = tracks(&sc);
    let names: Vec<&str> = st
        .iter()
        .map(|t| str_at(t, &["url"]).unwrap().rsplit('/').next().unwrap())
        .collect();
    assert_eq!(names, ["S_sorted.bam", "S.vcf.gz", "S_sv_consensus.vcf.gz"]);

    let raw = fs::read(gd.join("S/aligned/S_sorted.bam")).unwrap();
    let bam = format!("/{}", str_at(&tracks(&sc)[0], &["url"]).unwrap());
    let (code, h, body) = get(port, "GET", &bam, &[("Range", "bytes=10-109")]);
    assert_eq!((code, body.as_slice()), (206, &raw[10..110]));
    assert_eq!(
        header(&h, "content-range").map(str::to_owned),
        Some(format!("bytes 10-109/{}", raw.len()))
    );
    let (code, _, body) = get(port, "GET", &bam, &[("Range", "bytes=-28")]);
    assert_eq!(
        (code, body.as_slice()),
        (206, &BGZF_EOF[..]),
        "a suffix range (the BGZF EOF block)"
    );
    let (code, h, body) = get(port, "GET", &bam, &[]);
    assert_eq!(
        (code, body.len(), header(&h, "accept-ranges")),
        (200, raw.len(), Some("bytes"))
    );
    let past = format!("bytes={}-", raw.len() + 5);
    let (code, h, _) = get(port, "GET", &bam, &[("Range", &past)]);
    assert_eq!(code, 416);
    assert_eq!(
        header(&h, "content-range").map(str::to_owned),
        Some(format!("bytes */{}", raw.len()))
    );
    let (code, h, body) = get(port, "HEAD", &bam, &[("Range", "bytes=0-9")]);
    assert_eq!(
        (code, header(&h, "content-length"), body.len()),
        (206, Some("10"), 0),
        "HEAD sends no body"
    );

    for p in [
        "/data/0/../../reference/synthetic.fasta.fai",
        "/data/2/..%2F..%2Fvcf%2FS.vcf.gz",
        "/data/99/S_sorted.bam",
        "/serve.py",
        "/data/2/S.vcf.gz",
    ] {
        assert_eq!(get(port, "GET", p, &[]).0, 404, "{p} must be 404");
    }
    assert_eq!(
        get(
            port,
            "GET",
            "/config.json",
            &[("Host", "attacker.example:8765")]
        )
        .0,
        403,
        "a foreign Host"
    );
    assert_eq!(
        get(port, "GET", "/config.json", &[("Host", "localhost:8765")]).0,
        200
    );
    assert_eq!(get(port, "POST", "/config.json", &[]).0, 405);
    // D12: the viewer has no password, so a request a proxy forwarded is refused.
    for (k, v) in [
        ("X-Forwarded-For", "203.0.113.9"),
        ("Forwarded", "for=203.0.113.9"),
        ("X-Forwarded-Host", "genome.example"),
        ("X-Forwarded-Proto", "https"),
        ("X-Real-IP", "203.0.113.9"),
    ] {
        let (code, _, body) = get(port, "GET", "/config.json", &[(k, v)]);
        assert_eq!(code, 403, "a request with {k} must be refused");
        assert!(
            String::from_utf8_lossy(&body).contains("ssh"),
            "the refusal says how to reach it"
        );
    }

    if let Some(ip) = other_address() {
        assert!(
            TcpStream::connect_timeout(
                &format!("{ip}:{port}").parse().unwrap(),
                Duration::from_secs(2)
            )
            .is_err(),
            "the viewer must not be reachable on {ip}"
        );
    } else {
        println!("[SKIP] no non-loopback address to test the bind against");
    }
    drop(srv);

    // A file name with a space, '#' or '?' (a REF_FASTA the user named so).
    let odd = scratch.path().join("odd");
    fs::create_dir_all(&odd).unwrap();
    fs::copy(&fa, odd.join("my ref#1?.fasta")).unwrap();
    fs::copy(
        gd.join("reference/synthetic.fasta.fai"),
        odd.join("my ref#1?.fasta.fai"),
    )
    .unwrap();
    let ocfg =
        viewer::build_config("S", &odd.join("my ref#1?.fasta"), None, None, None, None).unwrap();
    let url = str_at(&ocfg.json, &["reference", "fastaURL"])
        .unwrap()
        .to_owned();
    assert_eq!(url, "data/0/my%20ref%231%3F.fasta");
    let osrv = Server::start(&ocfg, &assets(), &fake_igv(scratch.path()), 0, None).unwrap();
    let (code, _, body) = get(
        osrv.port(),
        "GET",
        &format!("/{url}"),
        &[("Range", "bytes=0-4")],
    );
    assert_eq!((code, body.as_slice()), (206, &b">chr1"[..]));
}

#[test]
fn og_view_serve_refuses_a_bad_start() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-cli");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    // Every run names a port that is taken, so a check that stops failing
    // ends with exit 1 instead of a server that never returns.
    let busy = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let busy_port = busy.local_addr().unwrap().port().to_string();
    let run = |extra: &[&str]| {
        let mut args: Vec<String> = ["--sample", "S", "--fasta"]
            .iter()
            .map(|s| (*s).to_owned())
            .collect();
        args.push(fa.display().to_string());
        args.extend([
            "--igv-js".into(),
            igv.display().to_string(),
            "--assets".into(),
            assets().display().to_string(),
        ]);
        args.extend(["--port".into(), busy_port.clone()]);
        args.extend(extra.iter().map(|s| (*s).to_owned()));
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = viewer::cli(&args, &mut out, &mut err);
        (code, String::from_utf8(err).unwrap())
    };
    let (code, err) = run(&["--locus", "chr1:2000-1000"]);
    assert_eq!(code, 2);
    assert!(
        err.starts_with("ERROR: 'chr1:2000-1000' ends before it starts"),
        "{err}"
    );
    let (code, err) = run(&["--port", "http"]);
    assert!(code == 2 && err.contains("is not a port number"), "{err}");
    let (code, err) = run(&["--og-scaffold-probe"]);
    assert!(code == 2 && err.contains("unrecognized arguments"), "{err}");
    let (code, err) = run(&["--assets", "/nonexistent"]);
    assert!(
        code == 2 && err.contains("the viewer page not found"),
        "{err}"
    );
    // A port that is taken: exit 1 with the variable to set.
    let (code, err) = run(&[]);
    assert!(
        code == 1 && err.contains("Set OWNGENOME_VIEW_PORT"),
        "{err}"
    );
}

// --- the VCF index the viewer serves ---------------------------------------------------------

/// The largest VCF the viewer loads whole ([`viewer::WHOLE_LIMIT`]).
const LIMIT: u64 = 16 << 20;

/// Two records on chr1, 2.4 kb apart: a region query at 2900 shows whether
/// an index finds the second one.
fn two_records(
    contigs: &[(String, String)],
) -> Vec<(&'static str, i64, String, String, &'static str)> {
    let seq = &contigs[0].1;
    [451, 2900]
        .into_iter()
        .map(|p: usize| {
            let r = seq[p - 1..p].to_owned();
            let alt = "ACGT".replace(&r, "")[..1].to_owned();
            ("chr1", p as i64, r, alt, ".")
        })
        .collect()
}

/// [`two_records`] with the second record moved to `chrom`:`pos`.
fn moved_records(
    contigs: &[(String, String)],
    chrom: &'static str,
    pos: i64,
) -> Vec<(&'static str, i64, String, String, &'static str)> {
    let mut r = two_records(contigs);
    let seq = &contigs[usize::from(chrom == "chr2")].1;
    let p = pos as usize;
    r[1].0 = chrom;
    r[1].1 = pos;
    r[1].2 = seq[p - 1..p].to_owned();
    r[1].3 = "ACGT".replace(&r[1].2, "")[..1].to_owned();
    r
}

/// The VCF of `records` as BGZF with stored (uncompressed) blocks: two VCFs
/// whose text has the same length have the same size.
fn stored_vcf(
    contigs: &[(String, String)],
    records: &[(&str, i64, String, String, &str)],
) -> Vec<u8> {
    let (head, body) = vcf_text(contigs, records);
    let mut all = bgzf_block_at(head.as_bytes(), Compression::none());
    all.extend(bgzf_block_at(body.as_bytes(), Compression::none()));
    all.extend(BGZF_EOF);
    all
}

/// Writes at `path` a BGZF VCF of `records` (as given, so out of order
/// when they are) behind header padding, of exactly `size` bytes: the
/// header block, padding blocks of stored `##note` lines, the records
/// block and the EOF block.
fn padded_vcf(
    path: &Path,
    contigs: &[(String, String)],
    records: &[(&str, i64, String, String, &str)],
    size: u64,
) {
    let (head, body) = vcf_text(contigs, records);
    padded_vcf_text(path, &head, &body, size);
}

/// [`padded_vcf`] of the VCF text `head` and `body`, as given.
fn padded_vcf_text(path: &Path, head: &str, body: &str, size: u64) {
    let (first, rest) = head.split_once('\n').unwrap();
    let start = bgzf_block(format!("{first}\n").as_bytes());
    let end = bgzf_block(format!("{rest}{body}").as_bytes());
    let note = |n: usize| {
        bgzf_block_at(
            format!("##note={}\n", "A".repeat(n)).as_bytes(),
            Compression::none(),
        )
    };
    let (full, overhead) = (60_000, note(60_000).len() - 60_000);
    let fixed = (start.len() + end.len() + BGZF_EOF.len()) as u64;
    let left = size - fixed;
    let per = (full + overhead) as u64;
    let (mut n, last) = (left / per, left % per);
    // The rest goes in the last padding blocks, each with room for its own
    // overhead and a "##note=\n" line: one block, or two that share a
    // full block and a rest too small for a block of its own.
    let mut tail = vec![last];
    if last > 0 && last < (overhead + 9) as u64 {
        n -= 1;
        let both = per + last;
        tail = vec![both / 2, both - both / 2];
    }
    let mut f = std::io::BufWriter::new(fs::File::create(path).unwrap());
    f.write_all(&start).unwrap();
    let block = note(full);
    for _ in 0..n {
        f.write_all(&block).unwrap();
    }
    for len in tail.into_iter().filter(|&l| l > 0) {
        // Stored deflate splits long data into more blocks, so the size of
        // a block is found by trying.
        let mut text = len as usize - overhead;
        let mut rest = note(text);
        for _ in 0..4 {
            text = (text as i64 + len as i64 - rest.len() as i64) as usize;
            rest = note(text);
        }
        assert!(
            rest.len() as u64 == len && rest.len() <= 65536,
            "a padding block of {} bytes, want {len}",
            rest.len()
        );
        f.write_all(&rest).unwrap();
    }
    f.write_all(&end).unwrap();
    f.write_all(&BGZF_EOF).unwrap();
    drop(f);
    assert_eq!(
        fs::metadata(path).unwrap().len(),
        size,
        "{}",
        path.display()
    );
}

/// A real index of another file (`other.vcf.gz` in `dir`): the same contig
/// and records behind a longer header, so every offset in it is wrong for
/// the sample's VCF. A `.tbi`, or with `csi` a `.csi`. That file's path and
/// the index's bytes.
fn foreign_index(dir: &Path, contigs: &[(String, String)], csi: bool) -> (PathBuf, Vec<u8>) {
    let mut more = contigs.to_vec();
    more.push(("chrUn_padding_contig_name".into(), "A".repeat(10)));
    let other = dir.join("other.vcf.gz");
    write_vcf(&other, &more, &two_records(contigs), false);
    (other, vcf_index_of(&more, &two_records(contigs), csi))
}

/// og-io's index of the VCF at `vcf` as it is now, inflated.
fn built_index(vcf: &Path) -> Vec<u8> {
    og_io::tabix_write::build(fs::File::open(vcf).unwrap())
        .unwrap()
        .into_bytes()
}

/// Index bytes as served, inflated when they are BGZF.
fn inflated(dir: &Path, bytes: &[u8]) -> Vec<u8> {
    let p = dir.join("inflate.tmp");
    fs::write(&p, bytes).unwrap();
    let mut out = Vec::new();
    og_io::open(&p).unwrap().read_to_end(&mut out).unwrap();
    out
}

/// The positions of the records of `vcf` in `chrom`:`beg`-`end` that the
/// index `index` (a `.tbi` or `.csi`, read by its magic) finds, or the
/// error the reader met. htslib reads it, as igv.js would, through a link
/// to `vcf` with the index beside the link: og-io opens no index it did not
/// build (`og_io::owned_index`).
fn query(
    dir: &Path,
    vcf: &Path,
    index: &[u8],
    chrom: &str,
    beg: u64,
    end: u64,
) -> Result<Vec<String>, String> {
    use rust_htslib::tbx::{Read as _, Reader};
    let link = dir.join("query.vcf.gz");
    for ext in ["", ".tbi", ".csi"] {
        let _ = fs::remove_file(format!("{}{ext}", link.display()));
    }
    std::os::unix::fs::symlink(std::path::absolute(vcf).unwrap(), &link).unwrap();
    let mut magic = Vec::new();
    og_io::open(&{
        let p = dir.join("query.idx");
        fs::write(&p, index).unwrap();
        p
    })
    .and_then(|r| r.take(4).read_to_end(&mut magic))
    .map_err(|e| e.to_string())?;
    let ext = if magic == b"CSI\x01" { ".csi" } else { ".tbi" };
    fs::write(format!("{}{ext}", link.display()), index).unwrap();
    let mut r = Reader::from_path(&link).map_err(|e| e.to_string())?;
    let tid = r.tid(chrom).map_err(|e| e.to_string())?;
    r.fetch(tid, beg, end).map_err(|e| e.to_string())?;
    let mut out = Vec::new();
    for l in r.records() {
        let l = l.map_err(|e| e.to_string())?;
        out.push(
            String::from_utf8_lossy(&l)
                .split('\t')
                .nth(1)
                .unwrap_or_default()
                .to_owned(),
        );
    }
    Ok(out)
}

/// [`query`] on chr1 that must succeed.
fn found_through(dir: &Path, vcf: &Path, index: &[u8], beg: u64, end: u64) -> Vec<String> {
    query(dir, vcf, index, "chr1", beg, end)
        .unwrap_or_else(|e| panic!("reading {} through the index: {e}", vcf.display()))
}

/// og live serve on the genome folder `gd`, its viewer on `fa`, with run S.
fn live_site(gd: &Path, fa: &Path, igv: &Path) -> og_live::server::Server {
    fs::write(gd.join("S/run_manifest.tsv"), "").unwrap();
    let r = repo_root();
    let mut c = og_live::server::Config::new(gd);
    c.state_dir = gd.with_extension("live-state");
    c.access_log = c.state_dir.join("access.log");
    c.port = 0;
    c.assets = r.join("assets/live");
    c.repo_assets = r.join("assets");
    c.steps = r.join("assets/steps.tsv");
    c.quiet = true;
    c.viewer_fasta = Some(fa.to_owned());
    c.viewer_igv_js = Some(igv.to_owned());
    og_live::server::Server::start(c).unwrap()
}

/// The config the viewer at `base` serves.
fn served_config(port: u16, base: &str) -> Value {
    let (code, _, body) = get(port, "GET", &format!("{base}/config.json"), &[]);
    assert_eq!(code, 200, "{base}/config.json");
    json::loads(std::str::from_utf8(&body).unwrap()).unwrap()
}

/// The track of the VCF named `vcf_name` in the config the viewer at
/// `base` serves, and every `data/` URL of that config.
fn track_of(port: u16, base: &str, vcf_name: &str) -> (Option<Value>, Vec<String>) {
    let cfg = served_config(port, base);
    let t = tracks(&cfg);
    let mut urls = vec![
        str_at(&cfg, &["reference", "fastaURL"]).unwrap().to_owned(),
        str_at(&cfg, &["reference", "indexURL"]).unwrap().to_owned(),
    ];
    for x in &t {
        urls.extend(
            ["url", "indexURL"]
                .iter()
                .filter_map(|k| str_at(x, &[k]).map(str::to_owned)),
        );
    }
    let suffix = format!("/{vcf_name}");
    let track = t
        .into_iter()
        .find(|x| str_at(x, &["url"]).is_some_and(|u| u.ends_with(&suffix)));
    (track, urls)
}

/// The `url` and `indexURL` of the sample's small-variant track at `base`.
fn vcf_urls(port: u16, base: &str, what: &str) -> (String, String) {
    let (track, _) = track_of(port, base, "S.vcf.gz");
    let track = track.unwrap_or_else(|| panic!("{what}: no small-variant track"));
    let at = |k: &str| {
        format!(
            "{base}/{}",
            str_at(&track, &[k]).unwrap_or_else(|| panic!("{what}: no {k} in {track:?}"))
        )
    };
    (at("url"), at("indexURL"))
}

/// Checks what the viewer at `base` serves as the index of the sample's VCF
/// `vcf`: a `.tbi` URL whose bytes are og-io's index of the VCF on disk now,
/// which finds chr1:2900, and byte ranges of it. No URL of the config, and
/// no `data/` URL that names an index beside the VCF, answers with one of
/// the files in `beside`. Returns the served bytes.
fn check_served_index(
    port: u16,
    base: &str,
    vcf: &Path,
    beside: &[Vec<u8>],
    dir: &Path,
    what: &str,
) -> Vec<u8> {
    let (_, urls) = track_of(port, base, "S.vcf.gz");
    let (vcf_url, url) = vcf_urls(port, base, what);
    assert!(url.ends_with("/S.vcf.gz.tbi"), "{what}: {url}");
    let (code, h, served) = get(port, "GET", &url, &[]);
    assert_eq!(code, 200, "{what}: {url}");
    assert_eq!(header(&h, "accept-ranges"), Some("bytes"), "{what}");
    assert!(
        inflated(dir, &served) == built_index(vcf),
        "{what}: the served index is not the one built from the VCF"
    );
    assert_eq!(
        found_through(dir, vcf, &served, 2899, 2900),
        ["2900"],
        "{what}: the served index must find chr1:2900"
    );
    let n = served.len();
    let (code, h, body) = get(port, "GET", &url, &[("Range", "bytes=0-9")]);
    assert_eq!((code, body.as_slice()), (206, &served[..10]), "{what}");
    assert_eq!(
        header(&h, "content-range").map(str::to_owned),
        Some(format!("bytes 0-9/{n}"))
    );
    let (code, _, body) = get(port, "GET", &url, &[("Range", "bytes=-28")]);
    assert_eq!(
        (code, body.as_slice()),
        (206, &BGZF_EOF[..]),
        "{what}: a suffix range"
    );
    let past = format!("bytes={n}-");
    let (code, h, _) = get(port, "GET", &url, &[("Range", &past)]);
    assert_eq!(code, 416, "{what}");
    assert_eq!(
        header(&h, "content-range").map(str::to_owned),
        Some(format!("bytes */{n}"))
    );
    let (code, h, body) = get(port, "HEAD", &url, &[]);
    assert_eq!(
        (
            code,
            header(&h, "content-length").map(str::to_owned),
            body.len()
        ),
        (200, Some(n.to_string()), 0),
        "{what}: HEAD"
    );
    for u in urls {
        let (_, _, body) = get(port, "GET", &format!("{base}/{u}"), &[]);
        assert!(
            !beside.contains(&body),
            "{what}: {u} sent a file beside the VCF"
        );
    }
    // Every slot asked for the names of the index files beside the VCF,
    // with and without the VCF's generation: none of them is sent.
    let generation = vcf_url.rsplit('/').nth(1).unwrap().to_owned();
    for n in 0..10 {
        for name in ["S.vcf.gz.tbi", "S.vcf.gz.csi"] {
            for u in [
                format!("{base}/data/{n}/{name}"),
                format!("{base}/data/{n}/{generation}/{name}"),
            ] {
                let (code, _, body) = get(port, "GET", &u, &[]);
                assert!(
                    !beside.contains(&body),
                    "{what}: {u} sent a file beside the VCF"
                );
                if u != url {
                    assert_eq!(code, 404, "{what}: {u}");
                }
            }
        }
    }
    served
}

/// Every index file beside the VCF is left as it was: (path, bytes, mtime).
fn unchanged(files: &[(PathBuf, Vec<u8>, std::time::SystemTime)]) {
    for (p, bytes, mtime) in files {
        assert_eq!(&fs::read(p).unwrap(), bytes, "{} changed", p.display());
        assert_eq!(
            &fs::metadata(p).unwrap().modified().unwrap(),
            mtime,
            "{}",
            p.display()
        );
    }
}

/// One case of the index files beside the sample's two-record VCF, on
/// `og view serve` or, with `live`, the live site: the viewer serves its own
/// index, never those files, and leaves them as they were.
fn index_case(name: &str, case: &str, live: bool) {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), name);
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    let (tbi, csi) = (gd.join("S/vcf/S.vcf.gz.tbi"), gd.join("S/vcf/S.vcf.gz.csi"));
    // write_vcf gives the VCF its own good .tbi.
    write_vcf(&vcf, &contigs, &two_records(&contigs), true);
    let foreign = match case {
        "a stale .tbi" => {
            let (other, bytes) = foreign_index(scratch.path(), &contigs, false);
            fs::write(&tbi, &bytes).unwrap();
            (other, bytes)
        }
        "a foreign .csi beside a good .tbi" => {
            let (other, bytes) = foreign_index(scratch.path(), &contigs, true);
            fs::write(&csi, &bytes).unwrap();
            (other, bytes)
        }
        "a foreign .csi alone" => {
            let (other, bytes) = foreign_index(scratch.path(), &contigs, true);
            fs::remove_file(&tbi).unwrap();
            fs::write(&csi, &bytes).unwrap();
            (other, bytes)
        }
        _ => unreachable!("{case}"),
    };
    // Controls: the foreign index is a valid index (of its own file it
    // finds chr1:2900), and on the sample's VCF it does not find it.
    assert_eq!(
        found_through(scratch.path(), &foreign.0, &foreign.1, 2899, 2900),
        ["2900"],
        "control: the foreign index is the index of its own file"
    );
    let through = query(scratch.path(), &vcf, &foreign.1, "chr1", 2899, 2900);
    assert!(
        !through
            .as_ref()
            .is_ok_and(|v| v.iter().any(|p| p == "2900")),
        "control: the foreign index must not find chr1:2900 in the sample's VCF: {through:?}"
    );
    let beside: Vec<(PathBuf, Vec<u8>, std::time::SystemTime)> = [&tbi, &csi]
        .into_iter()
        .filter(|p| p.is_file())
        .map(|p| {
            (
                p.clone(),
                fs::read(p).unwrap(),
                fs::metadata(p).unwrap().modified().unwrap(),
            )
        })
        .collect();
    let bytes: Vec<Vec<u8>> = beside.iter().map(|b| b.1.clone()).collect();
    if live {
        let site = live_site(&gd, &fa, &igv);
        check_served_index(
            site.port(),
            "/runs/S/viewer",
            &vcf,
            &bytes,
            scratch.path(),
            &format!("live site, {case}"),
        );
        // The site still leaves out a VCF that is a symlink out of the run.
        let outside = scratch.path().join("outside.vcf.gz");
        fs::rename(&vcf, &outside).unwrap();
        std::os::unix::fs::symlink(&outside, &vcf).unwrap();
        assert!(
            track_of(site.port(), "/runs/S/viewer", "S.vcf.gz")
                .0
                .is_none(),
            "a VCF outside the run has no track"
        );
    } else {
        let cfg = sample_config(&gd, &fa, Some("chr1:451"));
        let srv = Server::start(&cfg, &assets(), &igv, 0, None).unwrap();
        check_served_index(
            srv.port(),
            "",
            &vcf,
            &bytes,
            scratch.path(),
            &format!("og view serve, {case}"),
        );
    }
    unchanged(&beside);
}

#[test]
fn a_stale_tbi_is_never_served_by_og_view_serve() {
    index_case("viewer-stale-tbi", "a stale .tbi", false);
}

#[test]
fn a_stale_tbi_is_never_served_by_the_live_site() {
    index_case("viewer-stale-tbi-live", "a stale .tbi", true);
}

#[test]
fn a_foreign_csi_beside_a_good_tbi_is_never_served_by_og_view_serve() {
    index_case("viewer-bad-csi", "a foreign .csi beside a good .tbi", false);
}

#[test]
fn a_foreign_csi_beside_a_good_tbi_is_never_served_by_the_live_site() {
    index_case(
        "viewer-bad-csi-live",
        "a foreign .csi beside a good .tbi",
        true,
    );
}

#[test]
fn a_foreign_csi_alone_is_never_served_by_og_view_serve() {
    index_case("viewer-csi-alone", "a foreign .csi alone", false);
}

#[test]
fn a_foreign_csi_alone_is_never_served_by_the_live_site() {
    index_case("viewer-csi-alone-live", "a foreign .csi alone", true);
}

#[test]
fn a_vcf_without_an_index_is_read_through_the_viewers_own() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-no-index");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    write_vcf(&vcf, &contigs, &two_records(&contigs), false);
    let live = live_site(&gd, &fa, &igv);
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let srv = Server::start(&cfg, &assets(), &igv, 0, None).unwrap();
    for (port, base) in [(srv.port(), ""), (live.port(), "/runs/S/viewer")] {
        check_served_index(
            port,
            base,
            &vcf,
            &[],
            scratch.path(),
            &format!("no index, {base:?}"),
        );
        let (url, _) = vcf_urls(port, base, "no index");
        let raw = fs::read(&vcf).unwrap();
        let (code, _, body) = get(port, "GET", &url, &[("Range", "bytes=0-17")]);
        assert_eq!(
            (code, body.as_slice()),
            (206, &raw[..18]),
            "{base:?}: the VCF by ranges"
        );
    }
}

#[test]
fn a_small_vcf_no_index_can_be_built_for_is_read_whole() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-unindexable");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    let tbi = gd.join("S/vcf/S.vcf.gz.tbi");
    let live = live_site(&gd, &fa, &igv);
    // Loaded whole, never through the stale .tbi beside it, and never an
    // error page.
    let (_, foreign) = foreign_index(scratch.path(), &contigs, false);
    let (head, body) = vcf_text(&contigs, &two_records(&contigs));
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), Compression::new(6));
    gz.write_all(format!("{head}{body}").as_bytes()).unwrap();
    let mut backwards = two_records(&contigs);
    backwards.reverse();
    for (what, bytes) in [
        ("plain gzip, not BGZF", gz.finish().unwrap()),
        ("unsorted", stored_vcf(&contigs, &backwards)),
    ] {
        fs::write(&vcf, &bytes).unwrap();
        fs::write(&tbi, &foreign).unwrap();
        let cfg = sample_config(&gd, &fa, Some("chr1:451"));
        let srv = Server::start(&cfg, &assets(), &igv, 0, None).unwrap();
        for (port, base) in [(srv.port(), ""), (live.port(), "/runs/S/viewer")] {
            let (track, urls) = track_of(port, base, "S.vcf.gz");
            let Some(Value::Object(t)) = track else {
                panic!("{what}, {base:?}: no small-variant track")
            };
            assert_eq!(
                t.get("indexed"),
                Some(&Value::Bool(false)),
                "{what}, {base:?}: {t:?}"
            );
            assert!(!t.contains_key("indexURL"), "{what}, {base:?}: {t:?}");
            for u in urls {
                let (code, _, body) = get(port, "GET", &format!("{base}/{u}"), &[]);
                // The VCF itself comes whole, byte for byte.
                let whole = !u.ends_with("/S.vcf.gz") || body == bytes;
                assert!(
                    code == 200 && body != foreign && whole,
                    "{what}, {base:?}: {u} answered {code}, {} bytes",
                    body.len()
                );
            }
        }
    }
}

/// One index build runs at a time in the process, for every test. Held
/// by the test that times builds and by the tests that make the most of
/// them, so the timing never waits behind the others' builds.
static BUILDS_TIMED: Mutex<()> = Mutex::new(());

fn timed_alone() -> std::sync::MutexGuard<'static, ()> {
    BUILDS_TIMED
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

#[test]
fn a_vcf_no_index_can_be_built_for_is_left_out_above_16_mib() {
    let _alone = timed_alone();
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-whole-limit");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    let live = live_site(&gd, &fa, &igv);
    // Unsorted, so no index can be built: one byte over 16 MiB it is left
    // out, with the reason; at 16 MiB it is loaded whole. Above the limit a
    // marker stands in the contig name of the unsorted records, which the
    // builder's reason names, and in a malformed record (a POS no index can
    // read), which its reason used to quote. The marker never reaches a
    // note, a config or stderr: a VCF's text is genome data.
    let mut backwards = two_records(&contigs);
    backwards.reverse();
    let (head, body) = vcf_text(&contigs, &backwards);
    let malformed = body.replacen("\t2900\t", &format!("\t{MARKER}\t"), 1);
    let marked = body.replace("chr1\t", &format!("{MARKER}\t"));
    assert!(malformed != body && marked != body);
    for (case, size) in [
        ("unsorted", LIMIT + 1),
        ("malformed", LIMIT + 1),
        ("unsorted", LIMIT),
    ] {
        let text = match (case, size > LIMIT) {
            ("malformed", _) => &malformed,
            (_, true) => &marked,
            _ => &body,
        };
        padded_vcf_text(&vcf, &head, text, size);
        let cfg = sample_config(&gd, &fa, Some("chr1:451"));
        let srv = Server::start(&cfg, &assets(), &igv, 0, None).unwrap();
        let (generation, _, _) = viewer::vcf_index(&vcf).unwrap();
        if size > LIMIT {
            let err = startup_stderr(&gd, &fa, &igv);
            assert!(
                err.contains("NOTE: S small variants are not shown") && err.contains("16 MiB"),
                "{case}: {err}"
            );
            for text in [err, format!("{:?}", cfg.notes), cfg.to_json()] {
                assert!(!text.contains(MARKER), "{case}: a record's text: {text}");
            }
        }
        for (port, base) in [(srv.port(), ""), (live.port(), "/runs/S/viewer")] {
            let what = format!("{case}, {size} bytes, {base:?}");
            let (_, _, raw) = get(port, "GET", &format!("{base}/config.json"), &[]);
            assert!(
                !String::from_utf8_lossy(&raw).contains(MARKER),
                "{what}: a record's text in the config"
            );
            let served = served_config(port, base);
            let notes = match &served {
                Value::Object(m) => format!("{:?}", m.get("notes")),
                _ => String::new(),
            };
            let (track, _) = track_of(port, base, "S.vcf.gz");
            // A request for all of the VCF, whatever generation it names:
            // at the limit it is sent, above it refused.
            let whole = format!("{base}/data/4/0000000000000000/S.vcf.gz");
            let (whole_code, _, body) = get(port, "GET", &whole, &[]);
            if size == LIMIT {
                let Some(Value::Object(t)) = track else {
                    panic!("{what}: no small-variant track")
                };
                assert_eq!(t.get("indexed"), Some(&Value::Bool(false)), "{what}");
                assert_eq!(notes, "None", "{what}");
                let url = format!("{base}/{}", str_at(&Value::Object(t), &["url"]).unwrap());
                let (code, h, _) = get(port, "HEAD", &url, &[]);
                assert_eq!(
                    (code, header(&h, "content-length")),
                    (200, Some(LIMIT.to_string().as_str())),
                    "{what}: sent whole"
                );
                assert_eq!(
                    whole_code, 409,
                    "{what}: a made-up generation is refused as stale"
                );
            } else {
                assert!(track.is_none(), "{what}: {track:?}");
                assert!(
                    notes.contains("S small variants are not shown")
                        && notes.contains("S.vcf.gz")
                        && notes.contains("16 MiB"),
                    "{what}: {notes}"
                );
                assert!(
                    whole_code == 413 && String::from_utf8_lossy(&body).contains("16 MiB"),
                    "{what}: {whole_code}"
                );
                // With its real generation: all of it, whole or as a range
                // over every byte, is refused, and HEAD sends no bytes; a
                // range within the limit is sent.
                let url = format!("{base}/data/4/{generation}/S.vcf.gz");
                let all = format!("bytes=-{size}");
                for range in [
                    None,
                    Some("bytes=0-"),
                    Some(all.as_str()),
                    Some("bytes=0-99999999"),
                ] {
                    let h: Vec<(&str, &str)> = range.map(|r| ("Range", r)).into_iter().collect();
                    let (code, _, body) = get(port, "GET", &url, &h);
                    assert!(
                        code == 413 && String::from_utf8_lossy(&body).contains("16 MiB"),
                        "{what}: {range:?} answered {code} with {} bytes",
                        body.len()
                    );
                    let (code, _, body) = get(port, "HEAD", &url, &h);
                    assert_eq!((code, body.len()), (413, 0), "{what}: HEAD {range:?}");
                }
                let (code, _, body) = get(port, "GET", &url, &[("Range", "bytes=0-9")]);
                assert_eq!(
                    (code, body),
                    (206, fs::read(&vcf).unwrap()[..10].to_vec()),
                    "{what}: a range within the limit"
                );
            }
        }
    }
    // A range within the limit, of a made-up generation, is refused as
    // stale.
    let (code, _, body) = get(
        live.port(),
        "GET",
        "/runs/S/viewer/data/4/0000000000000000/S.vcf.gz",
        &[("Range", "bytes=0-9")],
    );
    assert_eq!(
        (code, body.len()),
        (409, STALE_TEXT.len() + 1),
        "a range of an old generation is refused as stale"
    );
}

/// What a request of an old generation of a VCF or its index answers.
const STALE_TEXT: &str = "this VCF changed after the page loaded: reload the page";

/// A marker in a malformed record: text that must never leave the VCF.
const MARKER: &str = "OG-MARKER-QX7";

/// A writer the test can read while another thread holds it.
#[derive(Clone, Default)]
struct Captured(Arc<Mutex<Vec<u8>>>);

impl Write for Captured {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl Captured {
    fn text(&self) -> String {
        String::from_utf8_lossy(&self.0.lock().unwrap()).into_owned()
    }
}

/// What `og view serve` on the sample in `gd` writes to stderr before it
/// serves: its notes. It then serves on a free port until the tests end.
fn startup_stderr(gd: &Path, fa: &Path, igv: &Path) -> String {
    let s = gd.join("S");
    let p = |x: &Path| x.display().to_string();
    let args: Vec<String> = [
        ("--sample", "S".to_owned()),
        ("--fasta", p(fa)),
        ("--reads", p(&s.join("aligned/S_sorted.bam"))),
        ("--vcf", p(&s.join("vcf/S.vcf.gz"))),
        ("--sv-vcf", p(&s.join("sv_merged/S_sv_consensus.vcf.gz"))),
        ("--locus", "chr1:451".to_owned()),
        ("--igv-js", p(igv)),
        ("--assets", p(&assets())),
        ("--port", "0".to_owned()),
    ]
    .into_iter()
    .flat_map(|(k, v)| [k.to_owned(), v])
    .collect();
    let (out, err) = (Captured::default(), Captured::default());
    let (mut o, mut e) = (out.clone(), err.clone());
    std::thread::spawn(move || viewer::cli(&args, &mut o, &mut e));
    for _ in 0..1200 {
        if out.text().contains("Press Ctrl-C") {
            return err.text();
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    panic!("og view serve did not start: {}", err.text());
}

/// Each server: (port, base), with `og view serve` started on a config
/// built now.
fn both(gd: &Path, fa: &Path, igv: &Path) -> (Server, og_live::server::Server) {
    let cfg = sample_config(gd, fa, Some("chr1:451"));
    (
        Server::start(&cfg, &assets(), igv, 0, None).unwrap(),
        live_site(gd, fa, igv),
    )
}

#[test]
fn a_replaced_vcf_is_never_read_through_the_old_index() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-replaced");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    // A has its second record on chr1, B on chr2:900.
    let a = stored_vcf(&contigs, &two_records(&contigs));
    let b = stored_vcf(&contigs, &moved_records(&contigs, "chr2", 900));
    let (local, live) = {
        fs::write(&vcf, &a).unwrap();
        both(&gd, &fa, &igv)
    };
    for (port, base) in [(local.port(), ""), (live.port(), "/runs/S/viewer")] {
        let what = format!("{base:?}");
        fs::write(&vcf, &a).unwrap();
        let (url, index_url) = vcf_urls(port, base, &what);
        let (code, _, index) = get(port, "GET", &index_url, &[]);
        assert_eq!(code, 200, "{what}");
        assert_eq!(
            inflated(scratch.path(), &index),
            built_index(&vcf),
            "{what}"
        );
        // Replaced by a rename between the index request and the range
        // read: the old URLs no longer answer with any bytes of B.
        let next = gd.join("S/vcf/S.vcf.gz.new");
        fs::write(&next, &b).unwrap();
        fs::rename(&next, &vcf).unwrap();
        for u in [&url, &index_url] {
            let (code, _, body) = get(port, "GET", u, &[("Range", "bytes=0-")]);
            assert_eq!(
                (code, String::from_utf8_lossy(&body).trim_end()),
                (409, STALE_TEXT),
                "{what}: {u} after the VCF was replaced"
            );
        }
        // A reload: the new URLs serve B and B's index, which finds chr2:900.
        let (url2, index_url2) = vcf_urls(port, base, &what);
        assert_ne!(url2, url, "{what}");
        let (code, _, index2) = get(port, "GET", &index_url2, &[]);
        assert_eq!(code, 200, "{what}");
        assert_eq!(
            inflated(scratch.path(), &index2),
            built_index(&vcf),
            "{what}"
        );
        assert_eq!(
            query(scratch.path(), &vcf, &index2, "chr2", 899, 900),
            Ok(vec!["900".to_owned()]),
            "{what}"
        );
        let (code, _, body) = get(port, "GET", &url2, &[("Range", "bytes=0-")]);
        assert_eq!((code, body), (206, b.clone()), "{what}");
    }
}

/// `len` bytes from byte `start` of `body`, as a sender reads them, with
/// `between` run after the first 16.
fn read_body(body: &mut viewer::Body, start: u64, len: usize, between: impl FnOnce()) -> Vec<u8> {
    body.reader.seek(SeekFrom::Start(start)).unwrap();
    let mut first = vec![0; 16.min(len)];
    body.reader.read_exact(&mut first).unwrap();
    between();
    let mut rest = Vec::new();
    body.reader
        .by_ref()
        .take((len - first.len()) as u64)
        .read_to_end(&mut rest)
        .unwrap();
    first.extend(rest);
    first
}

#[test]
fn a_vcf_written_in_place_after_its_range_is_accepted_sends_the_old_bytes() {
    // A tab has A's generation and index. Its range request is accepted;
    // then, before or while the range is sent, A is written over in place
    // with B, of the same size and with another index. What is sent must
    // be A's bytes (or nothing): never B's through A's index.
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-in-place");
    let gd = scratch.path().join("genome");
    let (_, contigs) = make_sample(&gd);
    let vcf = gd.join("S/vcf/S.vcf.gz");
    let a = stored_vcf(&contigs, &two_records(&contigs));
    let b = stored_vcf(&contigs, &moved_records(&contigs, "chr2", 1000));
    assert_eq!(a.len(), b.len());
    let write_in_place = |bytes: &[u8]| {
        let mut f = fs::OpenOptions::new().write(true).open(&vcf).unwrap();
        f.write_all(bytes).unwrap();
    };
    let replace = |bytes: &[u8]| {
        let next = vcf.with_extension("gz.new");
        fs::write(&next, bytes).unwrap();
        fs::rename(&next, &vcf).unwrap();
    };
    let ranges = [
        (None, 0, a.len()),
        (Some("bytes=0-"), 0, a.len()),
        (Some("bytes=40-"), 40, a.len() - 40),
    ];
    for (when, how) in [
        ("before the read", "in place"),
        ("between chunks", "in place"),
        ("before the read", "by a rename"),
    ] {
        for &(range, start, len) in &ranges {
            let what = format!("written {how} {when}, {range:?}");
            fs::write(&vcf, &a).unwrap();
            let (generation, _, index) = viewer::vcf_index(&vcf).unwrap();
            assert!(
                matches!(index, viewer::Index::Built(_)),
                "{what}: A is indexed"
            );
            let accepted = viewer::open_slot(&Served::Vcf(vcf.clone()), Some(&generation), range);
            let Ok(mut body) = accepted else {
                panic!("{what}: A's own range was refused")
            };
            let change = || {
                if how == "in place" {
                    write_in_place(&b);
                } else {
                    replace(&b);
                }
            };
            if when == "before the read" {
                change();
            }
            let sent = read_body(&mut body, start, len, || {
                if when == "between chunks" {
                    change();
                }
            });
            assert!(
                sent == a[start as usize..start as usize + len],
                "{what}: the bytes sent are not A's"
            );
            assert_ne!(
                viewer::vcf_index(&vcf).unwrap().0,
                generation,
                "{what}: B has a generation of its own"
            );
        }
    }
}

#[test]
fn a_vcf_written_in_place_while_its_range_is_read_is_refused() {
    // The bytes are read, then sent only if the open file still has its
    // generation's key. Here another thread writes over the VCF in place
    // while the answer is read: the answer is the old bytes, whole, or a
    // refusal, never a mix. Timings are compared to count the trials where
    // the write overlapped the read; the test needs refusals among them,
    // so it shows the check firing, not only writes that came too late.
    let scratch = Scratch::new(
        Path::new(env!("CARGO_TARGET_TMPDIR")),
        "viewer-in-place-read",
    );
    let vcf = scratch.path().join("S.vcf.gz");
    let len = LIMIT as usize;
    let (a, b) = (vec![b'a'; len], vec![b'b'; len]);
    let (mut overlapped, mut refused, mut trials) = (0, 0, 0);
    while refused < 3 {
        trials += 1;
        assert!(
            trials <= 400,
            "{trials} trials: {overlapped} writes overlapped a read, only {refused} of them refused"
        );
        fs::write(&vcf, &a).unwrap();
        let (generation, _, _) = viewer::vcf_index(&vcf).unwrap();
        let go = Arc::new(std::sync::Barrier::new(2));
        let delay = Duration::from_micros(500 * (trials % 12));
        let writer = {
            let (go, vcf, b) = (Arc::clone(&go), vcf.clone(), b.clone());
            std::thread::spawn(move || {
                let mut f = fs::OpenOptions::new().write(true).open(&vcf).unwrap();
                go.wait();
                std::thread::sleep(delay);
                let t0 = std::time::Instant::now();
                f.write_all(&b).unwrap();
                (t0, std::time::Instant::now())
            })
        };
        go.wait();
        // The window is open_slot alone: it reads the bytes; the copy out
        // of them after it never touches the file.
        let s0 = std::time::Instant::now();
        let answer = viewer::open_slot(
            &Served::Vcf(vcf.clone()),
            Some(&generation),
            Some("bytes=0-"),
        );
        let s1 = std::time::Instant::now();
        let answer = answer.map(|mut body| read_body(&mut body, 0, len, || {}));
        let (t0, t1) = writer.join().unwrap();
        match answer {
            Ok(sent) => assert!(
                sent == a,
                "trial {trial}: {n} bytes of B were sent",
                trial = trials,
                n = sent.iter().filter(|&&c| c == b'b').count()
            ),
            // 409: the bytes read differ from the build's; 503: the file
            // changed while the build for this request read it.
            Err((409 | 503, _)) if t0 < s1 && t1 > s0 => refused += 1,
            Err((409 | 503, _)) => {}
            Err(e) => panic!("trial {trials}: {e:?}"),
        }
        overlapped += u32::from(t0 < s1 && t1 > s0);
    }
    println!("{trials} trials: {overlapped} writes overlapped a read, {refused} refused");
}

#[test]
fn a_vcf_replaced_while_it_is_opened_is_opened_again() {
    // The viewer opens a VCF, then checks that the path still names the
    // file it opened. Here the open waits on a FIFO at the VCF's path (an
    // open for reading waits until a writer opens the FIFO), and the path
    // is replaced by the VCF B before a writer comes. The open file is then
    // not the file at the path: the viewer must open B, and give out B's
    // generation and size, never the FIFO's.
    use rustix::fs::{Mode, OFlags};
    use rustix::io::Errno;
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-reopened");
    let gd = scratch.path().join("genome");
    let (_, contigs) = make_sample(&gd);
    let b = stored_vcf(&contigs, &two_records(&contigs));
    let vcf = gd.join("S/vcf/S.vcf.gz");
    let (fifo, next) = (vcf.with_extension("gz.fifo"), vcf.with_extension("gz.new"));
    // A writer opens a FIFO without waiting only while a reader waits on
    // it (else ENXIO), so it tells whether the viewer's open came before
    // the path was replaced.
    let writer = || {
        rustix::fs::open(
            &fifo,
            OFlags::WRONLY | OFlags::NONBLOCK | OFlags::CLOEXEC,
            Mode::empty(),
        )
    };
    let mut wait = Duration::from_millis(200);
    for attempt in 1..=6 {
        let _ = fs::remove_file(&vcf);
        let _ = fs::remove_file(&fifo);
        let made = Command::new("mkfifo").arg(&vcf).status().unwrap();
        assert!(made.success(), "mkfifo {}", vcf.display());
        fs::write(&next, &b).unwrap();
        let (tx, rx) = mpsc::channel();
        let path = vcf.clone();
        std::thread::spawn(move || {
            let _ = tx.send(viewer::vcf_index(&path));
        });
        std::thread::sleep(wait);
        fs::rename(&vcf, &fifo).unwrap();
        fs::rename(&next, &vcf).unwrap();
        match writer() {
            Ok(w) => {
                let got = rx
                    .recv_timeout(Duration::from_secs(60))
                    .expect("the viewer never answered");
                drop(w);
                let (generation, size, _) = got.expect("the viewer could not open the VCF");
                let (now, _, _) = viewer::vcf_index(&vcf).unwrap();
                assert_eq!(
                    (generation.as_str(), size),
                    (now.as_str(), b.len() as u64),
                    "opened while the path was replaced, the viewer gave out another file's \
                     generation and size"
                );
                let served = viewer::open_slot(
                    &Served::Vcf(vcf.clone()),
                    Some(&generation),
                    Some("bytes=0-"),
                );
                let mut body = Vec::new();
                match served {
                    Ok(mut s) => s.reader.read_to_end(&mut body).unwrap(),
                    Err(e) => panic!("the generation the viewer gave out is refused: {e:?}"),
                };
                assert!(body == b, "that generation serves other bytes than B's");
                println!("attempt {attempt}: the open waited on the FIFO while B replaced it");
                return;
            }
            Err(e) if e == Errno::NXIO => {
                // The open came after the swap and read B: wait for it, and
                // let it go if it reached the FIFO after all.
                let deadline = std::time::Instant::now() + Duration::from_secs(60);
                loop {
                    match rx.recv_timeout(Duration::from_millis(50)) {
                        Ok(_) => break,
                        Err(mpsc::RecvTimeoutError::Disconnected) => {
                            panic!("attempt {attempt}: the viewer's open ended without an answer")
                        }
                        Err(mpsc::RecvTimeoutError::Timeout) => {}
                    }
                    assert!(
                        std::time::Instant::now() < deadline,
                        "attempt {attempt}: the viewer's open gave no answer in 60 s"
                    );
                    if let Ok(w) = writer() {
                        let _ = rx.recv_timeout(Duration::from_secs(60));
                        drop(w);
                        break;
                    }
                }
                wait *= 2;
                println!("attempt {attempt}: the open came after the swap; next wait {wait:?}");
            }
            Err(e) => panic!("opening the FIFO to write: {e}"),
        }
    }
    panic!("the viewer's open never waited on the FIFO");
}

/// A BGZF VCF of the two records behind about `mib` MiB of stored header
/// padding: sorted, so an index can be built, and large enough that the
/// build takes a while.
fn big_vcf(path: &Path, contigs: &[(String, String)], mib: u64) {
    padded_vcf(path, contigs, &two_records(contigs), mib << 20);
}

/// Runs `f` while another thread sets the mtime of `path` to now every
/// 10 ms (the content stays as it is). Its result and how many times the
/// mtime was set while it ran.
fn touched_during<T: Send>(path: &Path, f: impl FnOnce() -> T + Send) -> (T, usize) {
    std::thread::scope(|scope| {
        let task = scope.spawn(f);
        let file = fs::OpenOptions::new().write(true).open(path).unwrap();
        let mut n = 0;
        while !task.is_finished() {
            std::thread::sleep(Duration::from_millis(10));
            file.set_modified(std::time::SystemTime::now()).unwrap();
            n += 1;
        }
        (task.join().unwrap(), n)
    })
}

#[test]
fn a_vcf_touched_while_its_index_builds_is_not_loaded_whole() {
    // Its builds are long: the settle trial must not wait behind them.
    let _alone = timed_alone();
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-touched");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    let live = live_site(&gd, &fa, &igv);
    // A larger VCF until the build is long enough to be touched during it.
    let mut mib = 32;
    let (cfg, live_cfg) = loop {
        big_vcf(&vcf, &contigs, mib);
        let (cfg, n) = touched_during(&vcf, || sample_config(&gd, &fa, Some("chr1:451")));
        let (live_cfg, m) = touched_during(&vcf, || served_config(live.port(), "/runs/S/viewer"));
        if n >= 5 && m >= 5 {
            println!(
                "a {mib} MiB VCF: touched {n} times while og view serve built its config, {m} times while the live site did"
            );
            break (cfg, live_cfg);
        }
        assert!(
            mib < 512,
            "the build of {mib} MiB was touched only {n} and {m} times"
        );
        mib *= 2;
    };
    // Built while the VCF changed: the track keeps its index URL, so the
    // next request builds again; it is never loaded whole.
    let local = Server::start(&cfg, &assets(), &igv, 0, None).unwrap();
    for (port, base, during) in [
        (local.port(), "", cfg.json.clone()),
        (live.port(), "/runs/S/viewer", live_cfg),
    ] {
        let what = format!("{base:?}");
        let t = tracks(&during)
            .into_iter()
            .find(|x| str_at(x, &["url"]).is_some_and(|u| u.ends_with("/S.vcf.gz")))
            .unwrap_or_else(|| panic!("{what}: no small-variant track"));
        let Value::Object(m) = &t else { panic!() };
        assert!(
            !m.contains_key("indexed") && m.contains_key("indexURL"),
            "{what}: built while the VCF changed: {t:?}"
        );
        // A touch changes no byte: the generation names the bytes, so the
        // URL of the build made during the touches is the URL of the build
        // after them, and it is served.
        let old = format!("{base}/{}", str_at(&t, &["indexURL"]).unwrap());
        let (_, index_url) = vcf_urls(port, base, &what);
        assert_eq!(old, index_url, "{what}");
        let (code, _, index) = get(port, "GET", &index_url, &[]);
        assert_eq!(code, 200, "{what}");
        assert_eq!(
            inflated(scratch.path(), &index),
            built_index(&vcf),
            "{what}"
        );
        assert_eq!(
            found_through(scratch.path(), &vcf, &index, 2899, 2900),
            ["2900"]
        );
    }
}

#[test]
fn a_vcf_changed_just_before_its_build_is_built_again() {
    let _alone = timed_alone();
    // A build is kept only when the VCF's last change (ctime) was 2 s or
    // more before the build started. The verdict is the number of builds of
    // the VCF (viewer::index_builds): a kept build answers the next request
    // without a build. Times only choose when to ask, and a trial whose
    // times cannot show the case is tried again.
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-settled");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    let live = live_site(&gd, &fa, &igv);
    let at = std::path::absolute(&vcf).unwrap();
    let builds = || viewer::index_builds(&at);
    let config = || {
        served_config(live.port(), "/runs/S/viewer");
    };
    let touch = || {
        let f = fs::OpenOptions::new().write(true).open(&vcf).unwrap();
        f.set_modified(std::time::SystemTime::now()).unwrap();
        std::time::Instant::now()
    };
    let settle = || {
        touch();
        std::thread::sleep(Duration::from_millis(2200));
    };
    // Control: a build of a VCF changed more than 2 s before is kept.
    settle();
    let n = builds();
    config();
    assert_eq!(builds(), n + 1, "control: a settled VCF is built once");
    config();
    assert_eq!(builds(), n + 1, "control: and that build is kept");

    // A build that started and ended within 2 s of the change.
    let mut shown = false;
    for _ in 0..6 {
        let changed = touch();
        let n = builds();
        config();
        let after = changed.elapsed();
        if after >= Duration::from_millis(1900) || builds() != n + 1 {
            continue;
        }
        config();
        assert!(
            builds() > n + 1,
            "a build that ended {after:?} after the change was kept"
        );
        shown = true;
        break;
    }
    assert!(shown, "no build ended within 2 s of the change");

    // A build that started before the 2 s mark and ended after it: the age
    // that counts is the one at the start. D, how long one build takes, is
    // measured here, back to back, on a VCF grown until D is at least 0.8 s.
    let mut mib = 32;
    let d = loop {
        big_vcf(&vcf, &contigs, mib);
        settle();
        let n = builds();
        let t = std::time::Instant::now();
        config();
        let d = t.elapsed();
        assert_eq!(builds(), n + 1, "control: the grown VCF is built once");
        if d >= Duration::from_millis(800) {
            break d;
        }
        assert!(mib < 1024, "a build of {mib} MiB took only {d:?}");
        mib *= 2;
    };
    let mark = Duration::from_secs(2);
    let mut seen = Vec::new();
    for _ in 0..6 {
        let changed = touch();
        // A build longer than 4 s (a loaded machine) starts at once.
        std::thread::sleep(mark.saturating_sub(d / 2).saturating_sub(changed.elapsed()));
        let before = changed.elapsed();
        let n = builds();
        config();
        let after = changed.elapsed();
        let one = builds() == n + 1;
        seen.push((before, after, one));
        // The case only when the request went out well before the mark (so
        // its build started before it), ended after it, and built once. The
        // margin is a quarter of a build, at most 1 s, so a slow build
        // (over 8 s on a loaded machine) can still show it.
        if before + (d / 4).min(Duration::from_secs(1)) > mark || after < mark || !one {
            continue;
        }
        config();
        assert!(
            builds() > n + 1,
            "a build of {mib} MiB that started about {before:?} after the change and ended \
             {after:?} after it was kept (a build takes {d:?})"
        );
        return;
    }
    panic!(
        "no build started before the 2 s mark and ended after it: {seen:?}, a build takes {d:?}"
    );
}

#[test]
fn each_change_of_the_vcf_gets_its_own_index() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-index-cache");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    // Three VCFs of one size: both records on chr1, one on each contig,
    // both on chr2.
    let one = stored_vcf(&contigs, &two_records(&contigs));
    let mut moved = moved_records(&contigs, "chr2", 1000);
    let two = stored_vcf(&contigs, &moved);
    moved[0] = moved_records(&contigs, "chr2", 451)[1].clone();
    let three = stored_vcf(&contigs, &moved);
    assert!(one.len() == two.len() && two.len() == three.len());
    let builds: Vec<Vec<u8>> = [&one, &two, &three]
        .iter()
        .map(|v| {
            let p = scratch.path().join("each.vcf.gz");
            fs::write(&p, v).unwrap();
            built_index(&p)
        })
        .collect();
    assert!(builds[0] != builds[1] && builds[1] != builds[2] && builds[0] != builds[2]);
    fs::write(&vcf, &one).unwrap();
    // Each request comes more than 2 s after the change, so each build may
    // be kept, and the next change must not be answered from it.
    let settle = || std::thread::sleep(Duration::from_millis(2200));
    settle();
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let srv = Server::start(&cfg, &assets(), &fake_igv(scratch.path()), 0, None).unwrap();
    let index = |what: &str| {
        let (_, url) = vcf_urls(srv.port(), "", what);
        let (code, _, body) = get(srv.port(), "GET", &url, &[]);
        assert_eq!(code, 200, "{what}");
        (url, inflated(scratch.path(), &body))
    };
    let (url1, first) = index("first");
    assert_eq!(first, builds[0]);
    let before = fs::metadata(&vcf).unwrap();

    // Written in place: the same inode and size, and the old mtime put back.
    let mut f = fs::OpenOptions::new().write(true).open(&vcf).unwrap();
    f.write_all(&two).unwrap();
    f.set_modified(before.modified().unwrap()).unwrap();
    drop(f);
    let after = fs::metadata(&vcf).unwrap();
    {
        use std::os::unix::fs::MetadataExt;
        assert_eq!(
            (after.ino(), after.len(), after.modified().unwrap()),
            (before.ino(), before.len(), before.modified().unwrap())
        );
    }
    settle();
    let (url2, second) = index("written in place");
    assert!(
        second == builds[1] && url2 != url1,
        "written in place with its mtime put back, the VCF must get a new index and a new URL"
    );
    assert_eq!(
        index("again").1,
        builds[1],
        "the second VCF's index, asked again"
    );

    // Replaced by a rename with a third VCF of the same size.
    let tmp = gd.join("S/vcf/S.vcf.gz.new");
    fs::write(&tmp, &three).unwrap();
    fs::rename(&tmp, &vcf).unwrap();
    settle();
    let (url3, third) = index("replaced");
    assert!(
        third == builds[2] && url3 != url2,
        "a VCF replaced by a rename must get a new index and a new URL"
    );
}

/// The igv.js release versions.env pins, downloaded once into `dir` and
/// checked by sha256.
fn pinned_igv(dir: &Path) -> PathBuf {
    let env = fs::read_to_string(repo_root().join("versions.env")).unwrap();
    let pin = |k: &str| {
        env.lines()
            .find_map(|l| l.strip_prefix(&format!("{k}=\"")))
            .and_then(|v| v.strip_suffix('"'))
            .unwrap_or_else(|| panic!("versions.env sets no {k}"))
            .to_owned()
    };
    let (version, sha) = (pin("IGV_JS_VERSION"), pin("IGV_JS_SHA256"));
    let path = dir.join(format!("igv-{version}.min.js"));
    let sha256 = |p: &Path| {
        let sum = Command::new("shasum")
            .args(["-a", "256"])
            .arg(p)
            .output()
            .or_else(|_| Command::new("sha256sum").arg(p).output())
            .expect("shasum or sha256sum");
        String::from_utf8_lossy(&sum.stdout)
            .split_whitespace()
            .next()
            .unwrap_or_default()
            .to_owned()
    };
    if !path.is_file() {
        // Tests share the cache, in threads and in processes: each downloads
        // to its own file and publishes it only once it has the pinned hash,
        // so none reads a partial download.
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let part = dir.join(format!(
            "igv-{version}.min.js.{}-{n}.part",
            std::process::id()
        ));
        let url = format!("https://cdn.jsdelivr.net/npm/igv@{version}/dist/igv.min.js");
        let ok = Command::new("curl")
            .args(["-fsSL", "--retry", "3", "-o"])
            .arg(&part)
            .arg(&url)
            .status()
            .is_ok_and(|s| s.success());
        if !ok {
            let _ = fs::remove_file(&part);
            panic!("cannot download {url}");
        }
        let got = sha256(&part);
        if got != sha {
            let _ = fs::remove_file(&part);
            panic!("the downloaded igv.min.js has sha256 {got}, versions.env pins {sha}");
        }
        fs::rename(&part, &path).unwrap();
    }
    let got = sha256(&path);
    if got != sha {
        let _ = fs::remove_file(&path);
        panic!("igv.min.js has sha256 {got}, versions.env pins {sha}");
    }
    path
}

/// The writer of `tests/mapped_writer.c`, built once into `dir` with the
/// C compiler the Rust toolchain links with.
fn mapped_writer(dir: &Path) -> PathBuf {
    let exe = dir.join("mapped-writer");
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/mapped_writer.c");
    let ok = Command::new("cc")
        .args(["-Wall", "-Wextra", "-Werror", "-o"])
        .arg(&exe)
        .arg(&src)
        .status()
        .unwrap()
        .success();
    assert!(ok, "cc could not build {}", src.display());
    exe
}

/// A writer that holds a shared writable mapping of a file open
/// (`tests/mapped_writer.c`): [`Mapped::write`] copies the bytes of another
/// file into the mapping. A write through a mapping whose pages are already
/// writable leaves the file's size, mtime and ctime as they were (APFS and
/// Linux), so only the bytes tell.
struct Mapped {
    child: std::process::Child,
    out: std::io::BufReader<std::process::ChildStdout>,
}

impl Mapped {
    fn open(writer: &Path, path: &Path) -> Mapped {
        let mut child = Command::new(writer)
            .arg(path)
            .stdin(std::process::Stdio::piped())
            .stdout(std::process::Stdio::piped())
            .spawn()
            .expect("the mapped writer runs");
        let out = std::io::BufReader::new(child.stdout.take().unwrap());
        Mapped { child, out }
    }

    /// Copies the bytes of `from` over the file through the mapping.
    fn write(&mut self, from: &Path) {
        use std::io::BufRead;
        let stdin = self.child.stdin.as_mut().unwrap();
        writeln!(stdin, "{}", from.display()).unwrap();
        stdin.flush().unwrap();
        let mut line = String::new();
        self.out.read_line(&mut line).unwrap();
        assert_eq!(line.trim(), "ok", "the mapped writer failed");
    }
}

impl Drop for Mapped {
    fn drop(&mut self) {
        drop(self.child.stdin.take());
        let _ = self.child.wait();
    }
}

/// What makes the file the same file to the viewer's cache: size, mtime
/// and ctime, to the nanosecond, with device and inode.
fn stat_key(path: &Path) -> [i64; 7] {
    use std::os::unix::fs::MetadataExt;
    let m = fs::metadata(path).unwrap();
    [
        m.dev() as i64,
        m.ino() as i64,
        m.size() as i64,
        m.mtime(),
        m.mtime_nsec(),
        m.ctime(),
        m.ctime_nsec(),
    ]
}

fn slot_bytes(f: &Served, generation: &str, range: Option<&str>) -> Result<Vec<u8>, u16> {
    let mut body = viewer::open_slot(f, Some(generation), range).map_err(|e| e.0)?;
    let start = match range {
        Some(r) => r
            .trim_start_matches("bytes=")
            .split('-')
            .next()
            .unwrap()
            .parse()
            .unwrap_or(0),
        None => 0,
    };
    body.reader.seek(SeekFrom::Start(start)).unwrap();
    let mut got = Vec::new();
    body.reader.read_to_end(&mut got).unwrap();
    Ok(got)
}

#[test]
fn a_mapped_write_is_never_sent_under_the_old_index() {
    // A is written over with B through a shared writable mapping that stays
    // open: the file's key does not move. A tab with A's generation must
    // get 409 for B's bytes and for B's index, both when the viewer still
    // keeps A's build (a cache hit) and when it builds again (a miss).
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-mapped");
    let gd = scratch.path().join("genome");
    let (_, contigs) = make_sample(&gd);
    let vcf = gd.join("S/vcf/S.vcf.gz");
    let writer = mapped_writer(scratch.path());
    let (pa, pb) = (scratch.path().join("A"), scratch.path().join("B"));
    let a = stored_vcf(&contigs, &two_records(&contigs));
    let b = stored_vcf(&contigs, &moved_records(&contigs, "chr2", 1000));
    assert_eq!(a.len(), b.len());
    fs::write(&pa, &a).unwrap();
    fs::write(&pb, &b).unwrap();
    fs::write(&vcf, &a).unwrap();
    let (tbi, data) = (Served::PrivateTbi(vcf.clone()), Served::Vcf(vcf.clone()));
    // Written now, so they are old enough to be kept when they are built.
    let others: Vec<PathBuf> = (0..8)
        .map(|n| {
            let p = scratch.path().join(format!("other{n}.vcf.gz"));
            fs::write(&p, &a).unwrap();
            p
        })
        .collect();
    for case in ["hit", "miss"] {
        let mut w = Mapped::open(&writer, &vcf);
        // The write of B must leave the key as it was. On Linux, writeback
        // can make the mapped pages read-only again, and the next write
        // through the mapping then moves mtime. Such an attempt shows
        // nothing, so it is made again, up to 6 times.
        let mut ga = None;
        for attempt in 1..=6 {
            // Through the mapping first, so its pages are writable before
            // the key is taken; then old enough for a build of it to be kept.
            w.write(&pa);
            std::thread::sleep(Duration::from_millis(2200));
            let (g, _, ia) = viewer::vcf_index(&vcf).unwrap();
            assert!(
                matches!(ia, viewer::Index::Built(_)),
                "{case}: A is indexed"
            );
            let before = stat_key(&vcf);
            w.write(&pb);
            if stat_key(&vcf) == before {
                println!("{case}: the mapped write left the key as it was on attempt {attempt}");
                ga = Some(g);
                break;
            }
            println!("{case}: attempt {attempt}: the mapped write moved the key; again");
        }
        let ga = ga.unwrap_or_else(|| {
            panic!("{case}: every mapped write moved the key, so this run cannot show a write the key misses")
        });
        assert_eq!(fs::read(&vcf).unwrap(), b, "{case}: the file holds B");
        if case == "miss" {
            // Eight builds of other files push A's out of the cache (it
            // keeps eight), so the next request builds again.
            for other in &others {
                viewer::vcf_index(other).unwrap();
            }
        }
        assert_eq!(
            slot_bytes(&data, &ga, Some("bytes=40-")),
            Err(409),
            "{case}: B's bytes were sent under A's generation"
        );
        assert_eq!(
            slot_bytes(&tbi, &ga, None),
            Err(409),
            "{case}: an index was sent under A's generation after A was written over"
        );
        // A new build of B: its own generation, and B's bytes under it.
        let (gb, _, _) = viewer::vcf_index(&vcf).unwrap();
        assert_ne!(gb, ga, "{case}: B has A's generation");
        assert_eq!(
            slot_bytes(&data, &gb, Some("bytes=40-")),
            Ok(b[40..].to_vec())
        );
        drop(w);
        fs::write(&vcf, &a).unwrap();
    }
}

#[test]
fn a_refused_vcf_repaired_through_a_mapping_shows_on_reload() {
    // A refusal is bound to no metadata: a VCF over the whole-load limit
    // is broken through a shared writable mapping (refused, its track left
    // out), then repaired through the same mapping with its key unchanged.
    // The next config must show the track. Its refusals of a VCF over
    // 16 MiB are read twice each and never kept, so it runs apart from the
    // timed build test.
    let _alone = timed_alone();
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-repaired");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    big_indexed_vcf(&vcf, &contigs, LIMIT + (1 << 20));
    let good = fs::read(&vcf).unwrap();
    let mut bad = good.clone();
    bad[0] = 0; // no longer BGZF: no index can be built
    let (pgood, pbad) = (scratch.path().join("good"), scratch.path().join("bad"));
    fs::write(&pgood, &good).unwrap();
    fs::write(&pbad, &bad).unwrap();
    let writer = mapped_writer(scratch.path());
    let mut w = Mapped::open(&writer, &vcf);
    let small_variants = |cfg: &Config| {
        tracks(&cfg.json)
            .into_iter()
            .find(|x| str_at(x, &["url"]).is_some_and(|u| u.ends_with("/S.vcf.gz")))
    };
    // The repair must leave the key as it was (see the mapped-write test:
    // writeback can make a mapped write move mtime on Linux).
    let mut repaired = false;
    for attempt in 1..=6 {
        w.write(&pbad);
        // Old enough for a build of it to be kept.
        std::thread::sleep(Duration::from_millis(2200));
        let cfg = sample_config(&gd, &fa, Some("chr1:451"));
        assert!(
            small_variants(&cfg).is_none(),
            "a broken VCF over the limit is left out: {:?}",
            cfg.notes
        );
        let before = stat_key(&vcf);
        w.write(&pgood);
        if stat_key(&vcf) == before {
            println!("the repair left the key as it was on attempt {attempt}");
            repaired = true;
            break;
        }
        println!("attempt {attempt}: the repair moved the key; again");
    }
    assert!(
        repaired,
        "every repair moved the key, so this run cannot show a refusal the key would keep"
    );
    // A reload: the track is there, read through its index, with no note.
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    drop(w);
    let t = small_variants(&cfg)
        .unwrap_or_else(|| panic!("the repaired VCF is still left out: {:?}", cfg.notes));
    let Value::Object(m) = &t else { panic!() };
    assert!(m.contains_key("indexURL"), "{t:?}");
    assert!(cfg.notes.is_empty(), "{:?}", cfg.notes);
}

#[test]
fn an_immutable_vcf_leaves_nothing_beside_it() {
    // Answering a VCF reads it and writes nothing: not beside the VCF, even
    // when the VCF cannot be removed (an immutable file keeps any copy made
    // of it).
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-immutable");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let igv = fake_igv(scratch.path());
    let vcf = gd.join("S/vcf/S.vcf.gz");
    write_vcf(&vcf, &contigs, &two_records(&contigs), false);
    let dir = vcf.parent().unwrap().to_owned();
    let listing = || {
        let mut v: Vec<String> = fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        v
    };
    let before = listing();
    let flag = |on: bool| {
        if cfg!(target_vendor = "apple") {
            let s = Command::new("chflags")
                .arg(if on { "uchg" } else { "nouchg" })
                .arg(&vcf)
                .status()
                .unwrap();
            assert!(s.success(), "chflags");
        }
    };
    flag(true);
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let srv = Server::start(&cfg, &assets(), &igv, 0, None).unwrap();
    let (url, tbi) = vcf_urls(srv.port(), "", "immutable");
    let mut codes = Vec::new();
    for method in ["GET", "HEAD"] {
        for range in [None, Some("bytes=0-9")] {
            let h: Vec<(&str, &str)> = range.map(|r| ("Range", r)).into_iter().collect();
            codes.push(get(srv.port(), method, &url, &h).0);
        }
        codes.push(get(srv.port(), method, &tbi, &[]).0);
    }
    drop(srv);
    let after = listing();
    flag(false);
    assert_eq!(codes, [200, 206, 200, 200, 206, 200], "the answers");
    assert_eq!(after, before, "an answer left a file beside the VCF");
}

/// Writes at `path` a sorted BGZF VCF on chr1 of `contigs` whose records
/// take more than `at_least` bytes as stored: one run of records in one
/// bin, so its index holds one chunk of nearly all of the file.
fn big_indexed_vcf(path: &Path, contigs: &[(String, String)], at_least: u64) {
    let (head, _) = vcf_text(contigs, &[]);
    let mut f = std::io::BufWriter::new(fs::File::create(path).unwrap());
    let mut size = 0u64;
    let mut put = |f: &mut std::io::BufWriter<fs::File>, text: &[u8]| {
        let b = bgzf_block(text);
        size += b.len() as u64;
        f.write_all(&b).unwrap();
        size
    };
    put(&mut f, head.as_bytes());
    let (mut x, mut i, mut text) = (0x9e37_79b9_7f4a_7c15u64, 0u64, String::new());
    loop {
        let mut info = String::new();
        for _ in 0..8 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            info.push_str(&format!("{x:016x}"));
        }
        let pos = 1 + (i / 100).min(2998);
        text.push_str(&format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\tX={info}\n"));
        i += 1;
        if text.len() > 60_000 {
            if put(&mut f, text.as_bytes()) > at_least {
                break;
            }
            text.clear();
        }
    }
    f.write_all(&BGZF_EOF).unwrap();
}

/// Opens the viewer of `cfg` in Chrome: the browser, the server and the
/// server's request log.
fn open_viewer(
    chrome: &Path,
    scratch: &Path,
    name: &str,
    cfg: &Config,
    igv: &Path,
) -> (Browser, Server, Arc<Mutex<Vec<String>>>) {
    let lines = Arc::new(Mutex::new(Vec::new()));
    let sink = Arc::clone(&lines);
    let log: Logger = Box::new(move |l: &str| sink.lock().unwrap().push(l.to_owned()));
    let srv = Server::start(cfg, &assets(), igv, 0, Some(log)).unwrap();
    let mut b = Browser::launch(chrome, &scratch.join(format!("chrome-{name}"))).unwrap();
    let hook = format!(r#"{{"source": {}}}"#, og_browser::js_str(KEEP_IGV));
    b.call(
        "Page.addScriptToEvaluateOnNewDocument",
        json::loads(&hook).unwrap(),
    )
    .unwrap();
    b.go(&format!("http://127.0.0.1:{}/#chr1:451", srv.port()))
        .unwrap();
    (b, srv, lines)
}

fn page_text(b: &mut Browser, expr: &str) -> String {
    match b.eval(expr) {
        Ok(Value::Str(s)) => s,
        _ => String::new(),
    }
}

const STATUS: &str = "document.documentElement.dataset.pgpStatus || ''";
const NOTES: &str =
    "(function(){var n=document.getElementById('notes');return n&&!n.hidden?n.textContent:'';})()";

#[test]
fn an_indexed_vcf_answers_413_just_over_16_mib_and_the_page_says_zoom_in() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-big-chunk");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let vcf = gd.join("S/vcf/S.vcf.gz");
    fs::remove_file(gd.join("S/vcf/S.vcf.gz.tbi")).unwrap();
    big_indexed_vcf(&vcf, &contigs, LIMIT + (1 << 20));
    let (g, size, index) = viewer::vcf_index(&vcf).unwrap();
    assert!(matches!(index, viewer::Index::Built(_)), "{index:?}");
    assert!(size > LIMIT + 1, "{size}");
    // At the limit an answer is sent, one byte over it is refused.
    let data = Served::Vcf(vcf.clone());
    let at = format!("bytes=0-{}", LIMIT - 1);
    let over = format!("bytes=0-{LIMIT}");
    let tail_over = format!("bytes={}-", size - LIMIT - 1);
    assert_eq!(
        slot_bytes(&data, &g, Some(&at)).map(|b| b.len() as u64),
        Ok(LIMIT)
    );
    assert_eq!(slot_bytes(&data, &g, Some(&over)), Err(413));
    assert_eq!(slot_bytes(&data, &g, Some(&tail_over)), Err(413));
    let e = viewer::open_slot(&data, Some(&g), Some(&over))
        .err()
        .unwrap();
    assert!(e.1.contains("zoom in"), "{}", e.1);

    // igv.js reads the one chunk as one range: 413, and the page says to
    // zoom in, not that it is ready. igv.js shows an indexed VCF only in
    // views of about 10 kB of it on average (its default visibility
    // window), so here the records are asked for the way a view asks.
    let Some(chrome) = chrome_or_skip("load the viewer page") else {
        return;
    };
    let igv = pinned_igv(Path::new(env!("CARGO_TARGET_TMPDIR")));
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let (mut b, srv, lines) = open_viewer(&chrome, scratch.path(), "big", &cfg, &igv);
    b.wait(&format!("({STATUS}) === 'ready'"), Duration::from_secs(60));
    b.eval(
        "(function(){var t=window.pgpTestBrowser.tracks.find(function(t){\
         return /small variants$/.test(t.name);});\
         t.featureSource.getFeatures({chr:'chr1',start:0,end:3000}).catch(function(){});\
         return true;})()",
    )
    .unwrap();
    b.wait(
        "document.documentElement.dataset.pgpTrackErrors",
        Duration::from_secs(60),
    );
    let (status, notes) = (page_text(&mut b, STATUS), page_text(&mut b, NOTES));
    drop(b);
    drop(srv);
    let all = lines.lock().unwrap().join("\n");
    assert!(
        all.contains("/S.vcf.gz HTTP/1.1\" 413"),
        "igv.js asked for the chunk in one range:\n{all}"
    );
    assert!(
        notes.contains("Zoom in to view variants"),
        "the page says to zoom in: {notes:?}\n{all}"
    );
    assert!(
        status.starts_with("track failed: 413"),
        "the page reported {status:?}"
    );
}

#[test]
fn a_track_that_fails_says_reload_and_a_reload_recovers() {
    let Some(chrome) = chrome_or_skip("load the viewer page") else {
        return;
    };
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-reload");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let vcf = gd.join("S/vcf/S.vcf.gz");
    // A record on chr2 too, which the page does not read until asked.
    write_vcf(&vcf, &contigs, &moved_records(&contigs, "chr2", 900), false);
    let igv = pinned_igv(Path::new(env!("CARGO_TARGET_TMPDIR")));
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let (mut b, srv, lines) = open_viewer(&chrome, scratch.path(), "reload", &cfg, &igv);
    b.wait(&format!("({STATUS}) === 'ready'"), Duration::from_secs(60));
    assert_eq!(page_text(&mut b, STATUS), "ready");
    // The VCF changes after the page read its config: igv.js asks for
    // records it has not read yet, under the old generation, and gets 409.
    write_vcf(&vcf, &contigs, &moved_records(&contigs, "chr2", 700), false);
    b.eval(
        "(function(){var t=window.pgpTestBrowser.tracks.find(function(t){\
         return /small variants$/.test(t.name);});\
         t.featureSource.getFeatures({chr:'chr2',start:0,end:1000}).catch(function(){});\
         return true;})()",
    )
    .unwrap();
    b.wait(
        "document.documentElement.dataset.pgpTrackErrors",
        Duration::from_secs(30),
    );
    let (status, notes) = (page_text(&mut b, STATUS), page_text(&mut b, NOTES));
    let all = lines.lock().unwrap().join("\n");
    assert!(
        status.starts_with("track failed: 409"),
        "the page reported {status:?}:\n{all}"
    );
    assert!(notes.contains("reload the page"), "{notes:?}");
    // A reload reads the new config: ready, and no note.
    b.go("about:blank").unwrap();
    b.go(&format!("http://127.0.0.1:{}/#chr1:451", srv.port()))
        .unwrap();
    b.wait(&format!("({STATUS}) === 'ready'"), Duration::from_secs(60));
    let (status, notes) = (page_text(&mut b, STATUS), page_text(&mut b, NOTES));
    assert_eq!(
        (status.as_str(), notes.as_str()),
        ("ready", ""),
        "after the reload"
    );
    // The VCF is removed: the next records igv.js asks for get 404, and the
    // page says to reload instead of staying "ready".
    fs::remove_file(&vcf).unwrap();
    b.eval(
        "(function(){var t=window.pgpTestBrowser.tracks.find(function(t){\
         return /small variants$/.test(t.name);});\
         t.featureSource.getFeatures({chr:'chr2',start:0,end:1000}).catch(function(){});\
         return true;})()",
    )
    .unwrap();
    b.wait(
        "document.documentElement.dataset.pgpTrackErrors",
        Duration::from_secs(30),
    );
    let (status, notes) = (page_text(&mut b, STATUS), page_text(&mut b, NOTES));
    drop(b);
    drop(srv);
    let all = lines.lock().unwrap().join("\n");
    assert!(
        status.starts_with("track failed: 404"),
        "after the VCF was removed the page reported {status:?}:\n{all}"
    );
    assert!(notes.contains("reload the page"), "{notes:?}");
}

/// Keeps the browser igv.js creates as `window.pgpTestBrowser`, so the
/// check can ask igv.js which variants it read.
const KEEP_IGV: &str = "(function(){var v;Object.defineProperty(window,'igv',{configurable:true,\
    get:function(){return v;},set:function(x){var c=x.createBrowser;x.createBrowser=function(){\
    return c.apply(x,arguments).then(function(b){window.pgpTestBrowser=b;return b;});};v=x;}});})()";

/// Asks igv.js for the small-variant track's records on chr1, read through
/// the index it was given: their starts as `"450,2899"`, `"none"`, or
/// `"error: ..."`.
const ASK_VARIANTS: &str = "(function(){var t=window.pgpTestBrowser.tracks.find(function(t){\
    return /small variants$/.test(t.name);});window.pgpTestVariants='';\
    t.featureSource.getFeatures({chr:'chr1',start:0,end:3000}).then(function(f){\
    window.pgpTestVariants=f.map(function(x){return x.start;}).join(',')||'none';},\
    function(e){window.pgpTestVariants='error: '+e;});return true;})()";

/// What the page did: its status, what the policy blocked, the requests it
/// made, the small variants igv.js read ([`ASK_VARIANTS`]), and the notes
/// it shows.
struct Page {
    status: String,
    blocked: String,
    log: Vec<String>,
    variants: String,
    notes: String,
}

/// Opens the viewer of `cfg` in Chrome with `igv` as igv.min.js.
fn load_page(chrome: &Path, scratch: &Path, name: &str, cfg: &Config, igv: &Path) -> Page {
    let lines = Arc::new(Mutex::new(Vec::new()));
    let sink = Arc::clone(&lines);
    let log: Logger = Box::new(move |l: &str| sink.lock().unwrap().push(l.to_owned()));
    let srv = Server::start(cfg, &assets(), igv, 0, Some(log)).unwrap();
    let mut b = Browser::launch(chrome, &scratch.join(format!("chrome-{name}"))).unwrap();
    let hook = format!(r#"{{"source": {}}}"#, og_browser::js_str(KEEP_IGV));
    b.call(
        "Page.addScriptToEvaluateOnNewDocument",
        json::loads(&hook).unwrap(),
    )
    .unwrap();
    b.go(&format!("http://127.0.0.1:{}/#chr1:451", srv.port()))
        .unwrap();
    let done = "(function(){var s=document.documentElement.dataset.pgpStatus||'';return s==='ready'||s.indexOf('error')===0;})()";
    b.wait(done, Duration::from_secs(60));
    // igv.js reads the reads after it reports ready; give it the time.
    b.wait(
        "performance.getEntriesByType('resource').some(function(e){return /S_sorted\\.bam$/.test(e.name);})",
        Duration::from_secs(20),
    );
    let text = |v: Result<Value, String>| match v {
        Ok(Value::Str(s)) => s,
        _ => String::new(),
    };
    let status = text(b.eval("document.documentElement.dataset.pgpStatus || ''"));
    let blocked = text(b.eval("document.documentElement.dataset.pgpBlocked || ''"));
    let notes = text(b.eval(
        "(function(){var n=document.getElementById('notes');\
         return n&&!n.hidden?n.textContent:'';})()",
    ));
    let variants = match b.eval(ASK_VARIANTS) {
        Ok(_) => text(Ok(b
            .wait("window.pgpTestVariants", Duration::from_secs(20))
            .unwrap_or(Value::Null))),
        Err(e) => format!("not asked: {e}"),
    };
    drop(b);
    drop(srv);
    let log = lines.lock().unwrap().clone();
    Page {
        status,
        blocked,
        log,
        variants,
        notes,
    }
}

#[test]
fn the_page_starts_igv_on_the_config() {
    let Some(chrome) = chrome_or_skip("load the viewer page") else {
        return;
    };
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-browser");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    // Two variants, and beside them a stale .tbi that hides the second: the
    // page must read the index the viewer builds, never that file.
    let vcf = gd.join("S/vcf/S.vcf.gz");
    write_vcf(&vcf, &contigs, &two_records(&contigs), false);
    fs::write(
        gd.join("S/vcf/S.vcf.gz.tbi"),
        foreign_index(scratch.path(), &contigs, false).1,
    )
    .unwrap();
    // And beside the BAM a stale .bai that finds none of its reads.
    stale_bai(&gd, scratch.path(), &contigs);
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let igv = pinned_igv(Path::new(env!("CARGO_TARGET_TMPDIR")));

    let Page {
        status,
        blocked,
        log,
        variants,
        notes,
    } = load_page(&chrome, scratch.path(), "real", &cfg, &igv);
    let all = log.join("\n");
    assert!(
        notes.starts_with(STALE_NOTE) && !notes.contains("not shown"),
        "no track is left out, and the stale .bai is named: {notes:?}"
    );
    assert_eq!(
        variants, "450,2899",
        "igv.js read both variants through the served index; requests:\n{all}"
    );
    assert!(
        log.iter()
            .any(|l| l.contains("/S.vcf.gz.tbi HTTP/1.1\" 200"))
            && log.iter().any(|l| l.contains("/S.vcf.gz HTTP/1.1\" 206")),
        "igv.js fetched the VCF's index whole and the VCF by ranges:\n{all}"
    );
    assert!(
        !log.iter().any(|l| l.contains("/S.vcf.gz HTTP/1.1\" 200")),
        "igv.js never fetched all of the indexed VCF:\n{all}"
    );
    assert_eq!(
        status, "ready",
        "igv.js did not start on the config; requests:\n{all}"
    );
    assert_eq!(blocked, "", "the policy blocked what the page needed");
    assert!(
        all.contains("S_sorted.bam.bai")
            && log
                .iter()
                .any(|l| l.starts_with("\"GET /data/") && l.contains("/S_sorted.bam HTTP")),
        "igv.js read the BAM's index and a range of the BAM:\n{all}"
    );
    assert!(
        all.contains("synthetic.fasta") && all.contains("S.vcf.gz"),
        "igv.js read the reference and the VCF:\n{all}"
    );
    assert!(
        !log.iter().any(|l| l.contains("\" 4")),
        "every request of the page was served:\n{all}"
    );

    // Red control: an empty igv.min.js. The same check must see an error.
    let empty = scratch.path().join("empty-igv.min.js");
    fs::write(&empty, "").unwrap();
    let page = load_page(&chrome, scratch.path(), "control", &cfg, &empty);
    assert!(
        page.status.starts_with("error: "),
        "control: the page reported {:?} without igv.js",
        page.status
    );

    // A small VCF no index can be built for (plain gzip), with the stale
    // .tbi still beside it: igv.js loads it whole and shows both variants.
    let (head, body) = vcf_text(&contigs, &two_records(&contigs));
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), Compression::new(6));
    gz.write_all(format!("{head}{body}").as_bytes()).unwrap();
    fs::write(&vcf, gz.finish().unwrap()).unwrap();
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let page = load_page(&chrome, scratch.path(), "whole", &cfg, &igv);
    let all = page.log.join("\n");
    assert_eq!(
        (page.status.as_str(), page.variants.as_str()),
        ("ready", "450,2899"),
        "igv.js loaded the VCF whole; requests:\n{all}"
    );
    assert!(
        page.log
            .iter()
            .any(|l| l.contains("/S.vcf.gz HTTP/1.1\" 200"))
            && !all.contains("S.vcf.gz.tbi"),
        "igv.js fetched the VCF whole and no index:\n{all}"
    );

    // One byte over the limit, and no index can be built: the track is
    // left out, and the page says why.
    let mut backwards = two_records(&contigs);
    backwards.reverse();
    padded_vcf(&vcf, &contigs, &backwards, LIMIT + 1);
    let cfg = sample_config(&gd, &fa, Some("chr1:451"));
    let page = load_page(&chrome, scratch.path(), "left-out", &cfg, &igv);
    let all = page.log.join("\n");
    assert_eq!(page.status, "ready", "requests:\n{all}");
    assert!(
        page.notes.contains("S small variants are not shown") && page.notes.contains("16 MiB"),
        "the page says why the VCF is left out: {:?}",
        page.notes
    );
    assert!(
        !page.log.iter().any(|l| l.contains("S.vcf.gz HTTP")),
        "the page never asked for the VCF:\n{all}"
    );
}

// --- the reads index the viewer serves -----------------------------------------------------

/// htslib's .bai of the BAM `bam`, as samtools index writes it (with the
/// per-reference counts in its pseudo-bins).
fn htslib_bai(bam: &Path, scratch: &Path) -> Vec<u8> {
    let out = scratch.join("htslib.bai");
    rust_htslib::bam::index::build(
        bam,
        Some(out.as_path()),
        rust_htslib::bam::index::Type::Bai,
        1,
    )
    .unwrap();
    fs::read(out).unwrap()
}

/// Writes `bytes` as the .bai beside the sample's BAM, with the BAM's own
/// mtime.
fn bai_beside(gd: &Path, bytes: &[u8]) {
    let bam = gd.join("S/aligned/S_sorted.bam");
    let side = gd.join("S/aligned/S_sorted.bam.bai");
    fs::write(&side, bytes).unwrap();
    let m = fs::metadata(&bam).unwrap().modified().unwrap();
    fs::File::options()
        .write(true)
        .open(&side)
        .unwrap()
        .set_modified(m)
        .unwrap();
}

/// Writes beside the sample's BAM the .bai samtools index writes for a BAM
/// whose one read is on chr2, with the BAM's own mtime: a stale index
/// through which igv.js would find none of the reads on chr1. Its bytes.
fn stale_bai(gd: &Path, scratch: &Path, contigs: &[(String, String)]) -> Vec<u8> {
    let one = scratch.join("one.bam");
    write_bam(
        &one,
        contigs,
        &[(1, 100, contigs[1].1[100..150].to_owned())],
    );
    let bai = htslib_bai(&one, scratch);
    bai_beside(gd, &bai);
    bai
}

/// The note on a .bai beside the BAM that does not match it.
const STALE_NOTE: &str = "The index file beside S_sorted.bam (S_sorted.bam.bai) does not match it";

/// How many reads on chr1 htslib finds in `reads` through `index` (a CRAM
/// with its reference `fa`).
fn reads_found(dir: &Path, reads: &Path, index: &[u8], fa: Option<&Path>) -> usize {
    use rust_htslib::bam::Read as _;
    let idx = dir.join(if fa.is_some() {
        "found.crai"
    } else {
        "found.bai"
    });
    fs::write(&idx, index).unwrap();
    let mut r = rust_htslib::bam::IndexedReader::from_path_and_index(reads, idx.as_path()).unwrap();
    if let Some(fa) = fa {
        r.set_reference(fa).unwrap();
    }
    r.fetch("chr1").unwrap();
    r.records().inspect(|x| assert!(x.is_ok())).count()
}

/// The config the live site's viewer at `base` serves, once the reads
/// index is built.
fn live_ready(port: u16, base: &str) -> Value {
    let t = std::time::Instant::now();
    loop {
        let c = served_config(port, base);
        if str_at(&c, &["pending"]).is_none() {
            return c;
        }
        assert!(
            t.elapsed() < Duration::from_secs(180),
            "the live site's reads index is still being prepared"
        );
        std::thread::sleep(Duration::from_millis(100));
    }
}

/// The config of sample S with only the reads `reads`.
fn reads_only(fa: &Path, reads: &Path) -> Config {
    viewer::build_config("S", fa, Some(reads), None, None, None).unwrap()
}

#[test]
fn a_stale_bai_is_never_served() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-stale-bai");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let stale = stale_bai(&gd, scratch.path(), &contigs);
    let bam = gd.join("S/aligned/S_sorted.bam");
    assert_eq!(
        reads_found(scratch.path(), &bam, &stale, None),
        0,
        "control: the stale index hides every read"
    );
    let cfg = sample_config(&gd, &fa, None);
    assert!(
        cfg.notes.len() == 1 && cfg.notes[0].starts_with(STALE_NOTE),
        "{:?}",
        cfg.notes
    );
    let srv = Server::start(&cfg, &assets(), &fake_igv(scratch.path()), 0, None).unwrap();
    let index = format!("/{}", str_at(&tracks(&cfg.json)[0], &["indexURL"]).unwrap());
    let (code, _, body) = get(srv.port(), "GET", &index, &[]);
    assert_eq!(code, 200, "og view serve: {index}");
    assert_ne!(body, stale, "og view serve sent the stale .bai");
    assert_eq!(reads_found(scratch.path(), &bam, &body, None), 30);
    drop(srv);

    let live = live_site(&gd, &fa, &fake_igv(scratch.path()));
    let sc = live_ready(live.port(), "/runs/S/viewer");
    let t = tracks(&sc);
    assert_eq!(str_at(&t[0], &["type"]), Some("alignment"));
    let index = format!("/runs/S/viewer/{}", str_at(&t[0], &["indexURL"]).unwrap());
    let (code, _, body) = get(live.port(), "GET", &index, &[]);
    assert_eq!(code, 200, "live site: {index}");
    assert_ne!(body, stale, "the live site sent the stale .bai");
    assert_eq!(reads_found(scratch.path(), &bam, &body, None), 30);
    let reads = format!("/runs/S/viewer/{}", str_at(&t[0], &["url"]).unwrap());
    let raw = fs::read(&bam).unwrap();
    let (code, _, body) = get(live.port(), "GET", &reads, &[("Range", "bytes=0-99")]);
    assert_eq!((code, body.as_slice()), (206, &raw[..100]));
}

#[test]
fn only_a_bai_whose_counts_differ_is_called_stale() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-stale-note");
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    let notes = || ready(|| reads_only(&fa, &bam)).notes;
    // The .bai written here (another writer: no pseudo-bins) is valid.
    assert_eq!(notes(), Vec::<String>::new(), "another writer's valid .bai");
    let good = htslib_bai(&bam, scratch.path());
    bai_beside(&gd, &good);
    assert_eq!(
        notes(),
        Vec::<String>::new(),
        "samtools' own .bai of this BAM"
    );
    bai_beside(&gd, b"not an index");
    assert_eq!(notes(), Vec::<String>::new(), "a file that is no .bai");
    stale_bai(&gd, scratch.path(), &contigs);
    let n = notes();
    assert!(n.len() == 1 && n[0].starts_with(STALE_NOTE), "{n:?}");
    // The stem's .bai is found too.
    fs::rename(
        gd.join("S/aligned/S_sorted.bam.bai"),
        gd.join("S/aligned/S_sorted.bai"),
    )
    .unwrap();
    let n = notes();
    assert!(
        n.len() == 1 && n[0].contains("(S_sorted.bai) does not match it"),
        "{n:?}"
    );
}

#[test]
fn a_cram_is_read_through_the_index_the_viewer_builds() {
    use rust_htslib::bam::{self, Read as _};
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-cram");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    let cram = gd.join("S/aligned/S_sorted.cram");
    {
        let mut r = bam::Reader::from_path(&bam).unwrap();
        let h = bam::Header::from_template(r.header());
        let mut w = bam::Writer::from_path(&cram, &h, bam::Format::Cram).unwrap();
        w.set_reference(&fa).unwrap();
        for rec in r.records() {
            w.write(&rec.unwrap()).unwrap();
        }
    }
    fs::write(gd.join("S/aligned/S_sorted.cram.crai"), b"stale").unwrap();
    let cfg = ready(|| reads_only(&fa, &cram));
    let t = tracks(&cfg.json);
    assert_eq!(str_at(&t[0], &["format"]), Some("cram"));
    let index = str_at(&t[0], &["indexURL"]).unwrap();
    assert!(index.ends_with("/S_sorted.cram.crai"), "{index}");
    let srv = Server::start(&cfg, &assets(), &fake_igv(scratch.path()), 0, None).unwrap();
    let (code, _, body) = get(srv.port(), "GET", &format!("/{index}"), &[]);
    assert_eq!(code, 200);
    assert_ne!(body, b"stale", "the .crai beside the CRAM was sent");
    assert_eq!(reads_found(scratch.path(), &cram, &body, Some(&fa)), 30);
}

#[test]
fn a_bam_rewritten_in_place_gets_a_new_index() {
    use std::os::unix::fs::MetadataExt;
    let scratch = Scratch::new(
        Path::new(env!("CARGO_TARGET_TMPDIR")),
        "viewer-reads-rewrite",
    );
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    let cfg = ready(|| reads_only(&fa, &bam));
    let n = viewer::reads::index_builds(&bam);
    assert_eq!(n, 1, "one build of the BAM");
    let t = tracks(&cfg.json);
    let (url, index) = (
        format!("/{}", str_at(&t[0], &["url"]).unwrap()),
        format!("/{}", str_at(&t[0], &["indexURL"]).unwrap()),
    );
    let srv = Server::start(&cfg, &assets(), &fake_igv(scratch.path()), 0, None).unwrap();
    assert_eq!(get(srv.port(), "GET", &index, &[]).0, 200);
    // A kept index answers without a build.
    let again = ready(|| reads_only(&fa, &bam));
    assert_eq!(again.json, cfg.json);
    assert_eq!(
        viewer::reads::index_builds(&bam),
        n,
        "the kept index was used"
    );

    // The same size, the same inode and the mtime put back: only the ctime
    // tells this version from the last.
    let before = fs::metadata(&bam).unwrap();
    let bytes = fs::read(&bam).unwrap();
    std::thread::sleep(Duration::from_millis(20));
    let mut f = fs::File::options().write(true).open(&bam).unwrap();
    f.write_all(&bytes).unwrap();
    f.set_modified(before.modified().unwrap()).unwrap();
    drop(f);
    let after = fs::metadata(&bam).unwrap();
    assert_eq!(
        (after.len(), after.ino(), after.mtime(), after.mtime_nsec()),
        (
            before.len(),
            before.ino(),
            before.mtime(),
            before.mtime_nsec()
        )
    );
    assert_ne!(
        (after.ctime(), after.ctime_nsec()),
        (before.ctime(), before.ctime_nsec())
    );
    assert_eq!(
        get(srv.port(), "GET", &url, &[("Range", "bytes=0-9")]).0,
        409
    );
    assert_eq!(get(srv.port(), "GET", &index, &[]).0, 409);
    let new = ready(|| reads_only(&fa, &bam));
    let new_index = str_at(&tracks(&new.json)[0], &["indexURL"])
        .unwrap()
        .to_owned();
    assert_ne!(format!("/{new_index}"), index, "a new generation");
    assert_eq!(viewer::reads::index_builds(&bam), n + 1, "built again");
    let (code, _, body) = get(srv.port(), "GET", &format!("/{new_index}"), &[]);
    assert_eq!(code, 200);
    assert_eq!(reads_found(scratch.path(), &bam, &body, None), 30);
}

#[test]
fn a_cut_short_bam_is_left_out_with_the_reason() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-reads-cut");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    let raw = fs::read(&bam).unwrap();
    fs::write(&bam, &raw[..raw.len() - 10]).unwrap();
    let cfg = ready(|| reads_only(&fa, &bam));
    assert!(tracks(&cfg.json).is_empty());
    assert!(
        cfg.notes.len() == 1
            && cfg.notes[0].starts_with("S reads are not shown: ")
            && cfg.notes[0].contains("cut short"),
        "{:?}",
        cfg.notes
    );
    let g = viewer::reads::version(&bam).unwrap();
    let f = Served::ReadsIndex(bam.clone());
    assert_eq!(
        viewer::open_slot(&f, Some(&g), None).err().map(|e| e.0),
        Some(409)
    );
    // An unsorted BAM: refused too, never shown through an index.
    let seq = make_sample(&scratch.path().join("g2")).1[0].1.clone();
    let gd2 = scratch.path().join("g2");
    let bam2 = gd2.join("S/aligned/S_sorted.bam");
    let contigs = vec![
        ("chr1".to_owned(), seq.clone()),
        ("chr2".to_owned(), "A".repeat(1000)),
    ];
    write_bam(
        &bam2,
        &contigs,
        &[
            (0, 600, seq[600..650].to_owned()),
            (0, 400, seq[400..450].to_owned()),
        ],
    );
    let cfg = ready(|| reads_only(&fa, &bam2));
    assert!(tracks(&cfg.json).is_empty());
    assert!(
        cfg.notes.iter().any(|n| n.contains("coordinate-sorted")),
        "{:?}",
        cfg.notes
    );
}

#[test]
fn the_reads_index_is_prepared_in_the_background() {
    use std::os::unix::fs::PermissionsExt;
    let scratch = Scratch::new(
        Path::new(env!("CARGO_TARGET_TMPDIR")),
        "viewer-reads-pending",
    );
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    // The BAM changes now: its build waits until it is 2 s old, longer
    // than the checks of the pending state below take.
    fs::File::options()
        .write(true)
        .open(&bam)
        .unwrap()
        .set_modified(std::time::SystemTime::now())
        .unwrap();
    let c = reads_only(&fa, &bam);
    assert!(tracks(&c.json).is_empty(), "no reads track while it builds");
    let p = c
        .pending
        .clone()
        .expect("a note while the index is prepared");
    assert!(p.contains("preparing the reads index ("), "{p}");
    assert_eq!(str_at(&c.json, &["pending"]), Some(p.as_str()));
    let g = viewer::reads::version(&bam).unwrap();
    let f = Served::ReadsIndex(bam.clone());
    assert_eq!(
        viewer::open_slot(&f, Some(&g), None).err(),
        Some((503, viewer::reads::PREPARING))
    );
    assert_eq!(
        viewer::open_slot(&f, Some("0000000000000000"), None)
            .err()
            .map(|e| e.0),
        Some(409),
        "another generation"
    );
    let c = ready(|| reads_only(&fa, &bam));
    assert_eq!(tracks(&c.json).len(), 1);
    assert_eq!(viewer::reads::index_builds(&bam), 1);
    assert!(viewer::open_slot(&f, Some(&g), None).is_ok());
    // The index is kept in the private cache folder, outside the sample.
    let dir = reads_cache();
    assert_eq!(
        fs::metadata(&dir).unwrap().permissions().mode() & 0o777,
        0o700
    );
    let kept: Vec<_> = fs::read_dir(&dir)
        .unwrap()
        .flatten()
        .filter(|e| e.file_name().to_string_lossy().ends_with(".bai"))
        .collect();
    assert!(!kept.is_empty());
    for e in kept {
        assert_eq!(e.metadata().unwrap().permissions().mode() & 0o777, 0o600);
    }
    assert_eq!(
        fs::read_dir(gd.join("S/aligned")).unwrap().count(),
        2,
        "nothing new beside the reads"
    );
}

#[test]
fn a_data_request_starts_no_reads_index_build() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-reads-data");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    // The slots of a data request: no build, no note.
    let data = viewer::build_config_with("S", &fa, Some(&bam), None, None, None, false).unwrap();
    assert!(data.pending.is_none() && data.notes.is_empty());
    let g = viewer::reads::version(&bam).unwrap();
    let f = Served::ReadsIndex(bam.clone());
    let preparing = Some((503, viewer::reads::PREPARING));
    assert_eq!(viewer::open_slot(&f, Some(&g), None).err(), preparing);
    std::thread::sleep(Duration::from_secs(3));
    assert_eq!(
        viewer::reads::index_builds(&bam),
        0,
        "a data request started a build"
    );
    assert_eq!(viewer::open_slot(&f, Some(&g), None).err(), preparing);
    // The config request starts it.
    let c = ready(|| reads_only(&fa, &bam));
    assert_eq!(tracks(&c.json).len(), 1);
    assert!(viewer::open_slot(&f, Some(&g), None).is_ok());
}

#[test]
fn the_live_site_prepares_the_reads_index_at_start() {
    let scratch = Scratch::new(Path::new(env!("CARGO_TARGET_TMPDIR")), "viewer-reads-early");
    let gd = scratch.path().join("genome");
    let (fa, _) = make_sample(&gd);
    let bam = gd.join("S/aligned/S_sorted.bam");
    let _live = live_site(&gd, &fa, &fake_igv(scratch.path()));
    // No request: the site starts the build itself.
    let t = std::time::Instant::now();
    while viewer::reads::index_builds(&bam) == 0 {
        assert!(
            t.elapsed() < Duration::from_secs(180),
            "the live site did not build the reads index at start"
        );
        std::thread::sleep(Duration::from_millis(100));
    }
}

#[test]
fn the_page_adds_the_reads_when_their_index_is_ready() {
    let Some(chrome) = chrome_or_skip("load the viewer page while the reads index builds") else {
        return;
    };
    let scratch = Scratch::new(
        Path::new(env!("CARGO_TARGET_TMPDIR")),
        "viewer-browser-pending",
    );
    let gd = scratch.path().join("genome");
    let (fa, contigs) = make_sample(&gd);
    // A stale .bai beside the BAM: its note comes only with the config that
    // has the reads, after the page loaded.
    stale_bai(&gd, scratch.path(), &contigs);
    // The BAM keeps changing (its time is set every 0.3 s) until the page
    // shows the note: each change is a new version, whose build waits 2 s.
    let s = gd.join("S");
    let bam = s.join("aligned/S_sorted.bam");
    let busy = Arc::new(std::sync::atomic::AtomicBool::new(true));
    let toucher = {
        let (busy, bam) = (Arc::clone(&busy), bam.clone());
        std::thread::spawn(move || {
            while busy.load(std::sync::atomic::Ordering::SeqCst) {
                fs::File::options()
                    .write(true)
                    .open(&bam)
                    .unwrap()
                    .set_modified(std::time::SystemTime::now())
                    .unwrap();
                std::thread::sleep(Duration::from_millis(300));
            }
        })
    };
    let cfg = viewer::build_config(
        "S",
        &fa,
        Some(&s.join("aligned/S_sorted.bam")),
        Some(&s.join("vcf/S.vcf.gz")),
        None,
        Some("chr1:451"),
    )
    .unwrap();
    assert!(cfg.pending.is_some(), "the index is still being prepared");
    let igv = pinned_igv(Path::new(env!("CARGO_TARGET_TMPDIR")));
    let lines = Arc::new(Mutex::new(Vec::new()));
    let sink = Arc::clone(&lines);
    let log: Logger = Box::new(move |l: &str| sink.lock().unwrap().push(l.to_owned()));
    let srv = Server::start(&cfg, &assets(), &igv, 0, Some(log)).unwrap();
    let mut b = Browser::launch(&chrome, &scratch.path().join("chrome")).unwrap();
    b.go(&format!("http://127.0.0.1:{}/#chr1:451", srv.port()))
        .unwrap();
    let pending = b.wait(
        "document.documentElement.dataset.pgpPending || ''",
        Duration::from_secs(60),
    );
    let text = |v: Option<Value>| match v {
        Some(Value::Str(s)) => s,
        _ => String::new(),
    };
    let pending = text(pending);
    busy.store(false, std::sync::atomic::Ordering::SeqCst);
    toucher.join().unwrap();
    if !pending.contains("preparing the reads index (") {
        let state = b
            .eval(
                "JSON.stringify([document.documentElement.dataset.pgpStatus, \
                 document.documentElement.dataset.pgpTracks, \
                 (document.getElementById('notes')||{}).textContent, \
                 performance.getEntriesByType('resource').map(function(e){return e.name;})])",
            )
            .ok();
        let all = lines.lock().unwrap().join("\n");
        let (_, _, now) = get(srv.port(), "GET", "/config.json", &[]);
        let (_, _, js) = get(srv.port(), "GET", "/viewer.js", &[]);
        panic!(
            "the page says the reads are being prepared: {pending:?}; page {state:?}; \
             errors {:?}; js has awaitReads {}; config now {}; requests:\n{all}",
            b.page_errors(),
            String::from_utf8_lossy(&js).contains("awaitReads"),
            String::from_utf8_lossy(&now)
        );
    }
    assert_eq!(
        text(Some(
            b.eval("document.documentElement.dataset.pgpTracks || ''")
                .unwrap()
        )),
        "1",
        "the VCF works meanwhile"
    );
    // The page asks again every 5 s, and adds the reads once they are ready.
    let added = b.wait(
        "(function(){var d=document.documentElement.dataset;\
         return d.pgpTracks==='2'&&!d.pgpPending;})()",
        Duration::from_secs(90),
    );
    let all = lines.lock().unwrap().join("\n");
    assert!(
        added.is_some(),
        "the reads track was not added; requests:\n{all}"
    );
    b.wait(
        "performance.getEntriesByType('resource').some(function(e){return /S_sorted\\.bam$/.test(e.name);})",
        Duration::from_secs(20),
    );
    let status = text(Some(
        b.eval("document.documentElement.dataset.pgpStatus || ''")
            .unwrap(),
    ));
    let notes = text(Some(
        b.eval(
            "(function(){var n=document.getElementById('notes');\
             return n&&!n.hidden?n.textContent:'';})()",
        )
        .unwrap(),
    ));
    let listed = text(Some(
        b.eval("document.documentElement.dataset.pgpNotes || ''")
            .unwrap(),
    ));
    drop(b);
    drop(srv);
    let log = lines.lock().unwrap().clone();
    let all = log.join("\n");
    assert_eq!(status, "ready", "requests:\n{all}");
    assert!(
        notes.starts_with(STALE_NOTE)
            && notes.matches(STALE_NOTE).count() == 1
            && !notes.contains("preparing the reads index"),
        "once the reads show, the page says the .bai beside them is stale, once: {notes:?}"
    );
    assert!(listed.starts_with(STALE_NOTE), "data-pgp-notes: {listed:?}");
    assert!(
        log.iter()
            .any(|l| l.contains("/S_sorted.bam.bai HTTP/1.1\" 200"))
            && log
                .iter()
                .any(|l| l.contains("/S_sorted.bam HTTP/1.1\" 206")),
        "igv.js read the built index and ranges of the BAM:\n{all}"
    );
    assert!(
        !log.iter().any(|l| l.contains("\" 4") || l.contains("\" 5")),
        "every request of the page was served:\n{all}"
    );
}
