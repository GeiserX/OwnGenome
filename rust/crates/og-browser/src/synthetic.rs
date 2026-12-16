//! Small synthetic genome files for the viewer checks: a BGZF block, a BAM
//! with its .bai, a bgzipped VCF with its .tbi, a FASTA with its .fai and a
//! random sequence that is the same on every run. They are written byte by
//! byte here, so a test needs no samtools, bcftools or htslib. The live
//! map's viewer test (`tests/live_map.rs`), og-live's `port_viewer` test and
//! the viewer page test (`tests/rv_viewer_shell.rs`) share them. Each writer
//! panics on an error: it runs in a test, where a panic is the failure.

use std::fs;
use std::io::Write;
use std::path::Path;

/// The empty BGZF block that ends every BGZF file.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// One BGZF block holding `data`, deflated at level 6.
pub fn bgzf_block(data: &[u8]) -> Vec<u8> {
    bgzf_block_at(data, flate2::Compression::new(6))
}

/// A BGZF block at compression `level`; `Compression::none()` makes its
/// size depend on the length of `data` alone.
pub fn bgzf_block_at(data: &[u8], level: flate2::Compression) -> Vec<u8> {
    let mut e = flate2::write::DeflateEncoder::new(Vec::new(), level);
    e.write_all(data).unwrap();
    let body = e.finish().unwrap();
    let mut crc = flate2::Crc::new();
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

/// The UCSC bin of the 0-based half-open interval `[beg, end)`, as BAI and TBI number it.
pub fn reg2bin(beg: i64, end: i64) -> u32 {
    let end = end - 1;
    for (shift, off) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return (off + (beg >> shift)) as u32;
        }
    }
    0
}

/// The per-reference part of a BAI or TBI: every record (ref, beg, end) sits in one BGZF block
/// that starts at `rec_voff`.
pub fn binning_index(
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

/// A BAM of `reads` (ref index, 0-based pos, sequence), sorted, 50M each, with its .bai.
pub fn write_bam(path: &Path, contigs: &[(String, String)], reads: &[(usize, i64, String)]) {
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
pub fn write_vcf(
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
pub fn vcf_index_of(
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
pub fn vcf_text(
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
pub fn sequence(seed: &mut u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            *seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(*seed >> 62) as usize] as char
        })
        .collect()
}

/// The FASTA `fa` of `contigs` (name, sequence), 60 bases a line, with its .fai beside it.
pub fn write_fasta(fa: &Path, contigs: &[(String, String)]) {
    let (mut fasta, mut fai, mut off) = (String::new(), String::new(), 0);
    for (n, s) in contigs {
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
    fs::write(fa, fasta).unwrap();
    fs::write(format!("{}.fai", fa.display()), fai).unwrap();
}
