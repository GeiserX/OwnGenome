//! The three annotation installers og runs: `--annotsv-data`,
//! `--exomiser-data` and `--annotation-scores`. Each does what its bash
//! function in scripts/setup.sh does (install_annotsv_data,
//! install_exomiser_data, install_annotation_scores), with the same
//! downloads (through [`Run::fetch`]), the same files, the same messages
//! and the same exit status; tests/setup/ab.sh compares the trees they
//! leave with bash's.
//!
//! What moved into og's process, and what stays a container:
//!
//! - gnomAD-SV's sites are reduced to the records AnnotSV keeps by
//!   [`gnomad_sv_filter`] (setup.sh's awk program, with the same rows), and
//!   AnnotSV merges them in its own container, as before;
//! - the MANE Select list is read by [`mane_select`] (setup.sh's awk);
//! - Exomiser's zips are unpacked by og's unzip in process (they were
//!   unpacked by the same code inside OG_IMAGE), so its folders are owner
//!   only, as everything og writes (umask 077);
//! - REVEL's table is written by og setup revel in process; bgzip and tabix
//!   stay in GATK_IMAGE, so the files a user keeps are written as before.
//!
//! The AnnotSV bundle is unpacked by the host's `tar`, as setup.sh does.
//!
//! The kept downloads, `mv`, `rm -rf` and `mkdir -p` go through
//! [`super::keep`], as in every other installer og runs.

use super::keep::{self, Check, cat};
use super::{Ported, Run, nonempty, sha256, shell_quote, small};
use crate::components::{ANNOTATION_SCORE_TERMS, ANNOTSV_TERMS, EXOMISER_TERMS};
use crate::disk::{self, Probe};
use crate::engine::{Place, RunIn, cpath};
use crate::fetch::{self, Fetch, Kind, Knobs, OnWrong, Sources};
use crate::images::{self, Engine};
use crate::lock;
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// The flags this module runs. Each makes what it installs (an unpacked
/// bundle with its benign and MANE files, unpacked zips, converted and
/// indexed scores); tests/annotation.rs ties the installed paths to what
/// the installers write.
pub const PORTED: &[Ported] = &[
    Ported::made("annotsv-data", "tests/annotation.rs"),
    Ported::made("exomiser-data", "tests/annotation.rs"),
    Ported::made("annotation-scores", "tests/annotation.rs"),
];

/// AnnotSV's bundle and the two files setup adds to it. setup.sh holds the
/// same URLs while it has its bash installer (tests/annotation.rs compares
/// them), spelled out there for `og dev links`.
pub const ANNOTSV_URL_BASE: &str = "https://www.lbgi.fr/~geoffroy/Annotations";
pub const GNOMAD_SV_URL_BASE: &str =
    "https://storage.googleapis.com/gcp-public-data--gnomad/release";
pub const MANE_URL_BASE: &str = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human";

/// Runs KEY when it is one of [`PORTED`]; its exit status.
pub fn run(key: &str, r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> Option<u8> {
    Some(match key {
        "annotsv-data" => annotsv_data(r, out, err),
        "exomiser-data" => exomiser_opt_in(r, out, err),
        "annotation-scores" => annotation_scores_opt_in(r, out, err),
        _ => return None,
    })
}

fn show(p: &Path) -> String {
    p.to_string_lossy().into_owned()
}

fn p(s: &str) -> PathBuf {
    PathBuf::from(s)
}

fn flush(out: &mut dyn Write, err: &mut dyn Write) {
    let _ = out.flush();
    let _ = err.flush();
}

fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// The lock of an installer, or `None` after `ERROR: ...` on ERR.
fn hold(lock_path: &Path, out: &mut dyn Write, err: &mut dyn Write) -> Option<lock::Lock> {
    match lock::acquire(lock_path, out) {
        Ok(l) => Some(l),
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            None
        }
    }
}

/// `source_of ID [--part P] FIELD` (path, url or value).
fn source_field(
    r: &Run,
    id: &str,
    part: Option<&str>,
    field: &str,
    err: &mut dyn Write,
) -> Option<String> {
    let res = (|| -> Result<String, String> {
        let ctx = r.ctx()?;
        let s = Sources::read(&ctx.root)?;
        let row = s.get(id)?;
        match field {
            "path" => Ok(show(&ctx.path(row, part)?)),
            "url" => ctx.url(row, part),
            "value" => ctx.value(&s, row, part),
            f => Err(format!("ERROR: unknown field {f}")),
        }
    })();
    match res {
        Ok(v) => Some(v),
        Err(m) => {
            let _ = writeln!(err, "{m}");
            None
        }
    }
}

/// `og setup fetch --source ID > /dev/null`: the row's file, downloaded and
/// checked as the table says; errors on ERR.
fn fetch_source(r: &Run, id: &str, err: &mut dyn Write) -> bool {
    let res = (|| -> Result<(PathBuf, String, Kind, String), String> {
        let ctx = r.ctx()?;
        let s = Sources::read(&ctx.root)?;
        let row = s.get(id)?;
        Ok((
            ctx.path(row, None)?,
            ctx.url(row, None)?,
            Kind::parse(&row.check)?,
            ctx.value(&s, row, None)?,
        ))
    })();
    let (dest, url, kind, value) = match res {
        Ok(x) => x,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            return false;
        }
    };
    if url.is_empty() || url == "-" {
        let _ = writeln!(
            err,
            "ERROR: {id} has no URL of its own: its installer builds it"
        );
        return false;
    }
    let knobs = match Knobs::from(&r.vars.lookup()) {
        Ok(k) => k,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            return false;
        }
    };
    let f = Fetch {
        url: &url,
        dest: &dest,
        kind,
        want: &value,
        on_wrong: OnWrong::Refuse,
        source: Some(id),
        prune: Some(id),
    };
    fetch::fetch(&f, &knobs, err).is_ok()
}

fn engine(r: &Run) -> Engine {
    Engine::from_vars(&r.vars)
}

/// `run_in [--rw DIR]... ARGS` with the engine's output on the terminal;
/// the engine's exit status (1 when it could not start, 2 for a folder
/// outside the install folder, as run_in exits).
fn run_in(r: &Run, rw: &[&Path], rest: &[String], err: &mut dyn Write) -> i32 {
    let ri = RunIn {
        rw: rw.iter().map(|d| show(d)).collect(),
        ..RunIn::default()
    };
    let _ = err.flush();
    match ri.run(&engine(r).cmd, &Place::from_vars(&r.vars), rest) {
        Ok(c) => c,
        Err(m) => {
            let _ = writeln!(err, "{m}");
            2
        }
    }
}

/// cpath of a host path, or its message on ERR.
fn c(r: &Run, host: &Path, err: &mut dyn Write) -> Option<String> {
    match cpath(&r.genome, r.vars.nonempty("OG_DOWNLOADS"), &show(host)) {
        Ok(v) => Some(v),
        Err(m) => {
            let _ = writeln!(err, "{m}");
            None
        }
    }
}

/// A staging directory with a kernel-held ownership lock.
pub(super) struct Stage {
    pub(super) dir: PathBuf,
    _owner: fs::File,
}

impl Stage {
    pub(super) fn new(dir: &Path, name: &str, err: &mut dyn Write) -> Option<Stage> {
        const ABC: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
        let mut seed = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos() as u64)
            ^ (u64::from(std::process::id()) << 32);
        for _ in 0..100 {
            let mut s = String::new();
            for _ in 0..6 {
                seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                s.push(ABC[(seed >> 33) as usize % ABC.len()] as char);
            }
            let d = dir.join(format!(".{name}.og-{s}"));
            match lock::create_cleanup_dir(&d) {
                Ok(owner) => {
                    return Some(Stage {
                        dir: d,
                        _owner: owner,
                    });
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => {
                    let _ = writeln!(
                        err,
                        "mktemp: failed to create directory via template '{}/.{name}.og-XXXXXX': {e}",
                        show(dir)
                    );
                    return None;
                }
            }
        }
        None
    }
}

impl Drop for Stage {
    fn drop(&mut self) {
        keep::rm_rf(&[&show(&self.dir)], &mut io::stderr());
        lock::unregister_cleanup(&self.dir);
    }
}

fn is_stage_dir_name(name: &str) -> bool {
    let suffix = name
        .strip_prefix(".revel.og-")
        .or_else(|| name.strip_prefix(".alphamissense.og-"));
    suffix.is_some_and(|s| s.len() == 6 && s.bytes().all(|b| b.is_ascii_alphanumeric()))
}

/// Reclaims only og stages whose owner lock can be acquired. The caller holds
/// the scores guard, which also covers the gap between mkdir and locking a new
/// stage. Older og and Bash used unmarked names with no ownership proof.
fn reclaim_abandoned_stages(dir: &Path) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        if !entry.file_type().is_ok_and(|t| t.is_dir()) {
            continue;
        }
        let name = entry.file_name();
        let path = entry.path();
        if name.to_str().is_some_and(is_stage_dir_name)
            && let Ok(_owner) = lock::try_lock_directory(&path)
        {
            let _ = fs::remove_dir_all(&path);
        }
    }
}

// --- --annotsv-data -------------------------------------------------------------

/// AnnotSV's folder: GENOME/annotsv_annotations.
fn annotsv_dir(r: &Run) -> PathBuf {
    p(&format!("{}/annotsv_annotations", r.genome))
}

/// A sha256 pin that the environment may override (setup.sh's
/// GNOMAD_SV_SHA_OVERRIDE and MANE_SHA_OVERRIDE): the environment's value
/// when it is set and not empty, else versions.env's.
fn pin_with_override(r: &Run, name: &str) -> String {
    match r.vars.nonempty(name) {
        Some(v) => v.to_owned(),
        None => r.version(name),
    }
}

/// install_annotsv_data: the bundle, then gnomAD-SV and the MANE list.
pub fn annotsv_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if annotsv_bundle(r, out, err) != 0 {
        return 1;
    }
    let mut rc = 0;
    if annotsv_gnomad_sv(r, out, err) != 0 {
        rc = 1;
    }
    if annotsv_mane(r, out, err) != 0 {
        rc = 1;
    }
    rc
}

/// install_annotsv_bundle: AnnotSV's annotation bundle, unpacked into a
/// .part folder by the host's tar and moved into place only when it holds
/// Annotations_Human/Genes/GRCh38.
pub fn annotsv_bundle(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = annotsv_dir(r);
    let v = r.version("ANNOTSV_ANNOTATIONS_VERSION");
    let name = format!("Annotations_Human_{v}.tar.gz");
    let url = format!("{ANNOTSV_URL_BASE}/{name}");
    let tarball = p(&format!(
        "{}/{name}",
        r.vars.nonempty("OG_DOWNLOADS").unwrap_or("")
    ));
    if dir.join("Annotations_Human/Genes/GRCh38").is_dir() {
        let _ = writeln!(out, "[OK] AnnotSV annotation data already present.");
        return 0;
    }
    let _ = writeln!(out, "  {ANNOTSV_TERMS} See docs/05-annotsv.md.");
    let _ = writeln!(out, "Downloading AnnotSV {v} annotation data (~5.3 GB)...");
    let _ = writeln!(
        out,
        "  The AnnotSV server is slow (about 0.8 MB/s measured from a GitHub runner), so this can take"
    );
    let _ = writeln!(
        out,
        "  1-2 hours. An interrupted download resumes when setup.sh runs again."
    );
    keep::adopt(
        r,
        &show(&p(&format!("{}/{name}", r.genome))),
        &show(&tarball),
        Some(&Check {
            url: &url,
            sum: None,
        }),
        out,
        err,
    );
    flush(out, err);
    if !r.fetch(&url, &tarball, "", "", err) {
        let _ = writeln!(
            out,
            "[WARN] AnnotSV annotation download failed. Step 5 (AnnotSV) will be skipped until it is in place."
        );
        let _ = writeln!(out, "  Re-run setup.sh, or download it by hand:");
        let _ = writeln!(out, "    curl -fL -C - -o {} {url}", show(&tarball));
        let _ = writeln!(
            out,
            "    mkdir -p {} && tar -xzf {} -C {}",
            show(&dir),
            show(&tarball),
            show(&dir)
        );
        return 1;
    }
    let _ = writeln!(out, "  Extracting...");
    let part = p(&format!("{}.part", show(&dir)));
    keep::rm_rf(&[&show(&part)], err);
    if !keep::mkdir_p(&show(&part), err) {
        return 1;
    }
    flush(out, err);
    let untarred = crate::child::status(
        Command::new("tar")
            .arg("-xzf")
            .arg(&tarball)
            .arg("-C")
            .arg(&part)
            .stdin(Stdio::null()),
    )
    .is_ok_and(|s| s.success());
    if !untarred {
        keep::rm_rf(&[&show(&part)], err);
        let _ = writeln!(
            out,
            "[WARN] Could not extract {}. Step 5 (AnnotSV) will be skipped until it is in place.",
            show(&tarball)
        );
        return 1;
    }
    if !part.join("Annotations_Human/Genes/GRCh38").is_dir() {
        keep::rm_rf(&[&show(&part)], err);
        // Not kept: it holds no AnnotSV bundle, so the next run downloads it again.
        keep::rm_rf(&[&show(&tarball)], err);
        let _ = writeln!(
            out,
            "[WARN] {} holds no Annotations_Human/Genes/GRCh38; removed it. Step 5 (AnnotSV) will be skipped until it is in place.",
            show(&tarball)
        );
        return 1;
    }
    // Not kept: the older bundle, replaced.
    keep::rm_rf(&[&show(&dir)], err);
    if !keep::mv(&show(&part), &show(&dir), err) {
        return 1;
    }
    keep::done_with(r, &[&show(&tarball)], out, err);
    let size = du_sh(&dir);
    let _ = writeln!(
        out,
        "[OK] AnnotSV annotation data: {}/ ({size})",
        show(&dir)
    );
    0
}

/// `du -sh DIR | cut -f1`.
fn du_sh(dir: &Path) -> String {
    crate::child::output(
        Command::new("du")
            .arg("-sh")
            .arg(dir)
            .stdin(Stdio::null())
            .stderr(Stdio::null()),
    )
    .ok()
    .map(|o| {
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .next()
            .unwrap_or("")
            .split('\t')
            .next()
            .unwrap_or("")
            .to_owned()
    })
    .unwrap_or_default()
}

/// The records of gnomAD-SV's sites that AnnotSV keeps for its benign set:
/// FILTER PASS, SVTYPE DEL, DUP, INS or INV, END, AN, AF and N_HOMALT all
/// given, AN >= `an`, AF >= `af` and N_HOMALT >= `homalt`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Benign {
    pub an: f64,
    pub af: f64,
    pub homalt: f64,
}

/// setup.sh's thresholds (AnnotSV then applies its -benignAF, 1%).
pub const BENIGN: Benign = Benign {
    an: 1000.0,
    af: 0.001,
    homalt: 5.0,
};

/// awk's `$x + 0` of a field, shared with the other installers.
pub use super::keep::awk_number;

/// One line of the sites file, split on tabs as awk -F'\t' splits it.
fn fields(line: &[u8]) -> Vec<&[u8]> {
    line.split(|&b| b == b'\t').collect()
}

/// setup.sh's gnomAD-SV adapter: the records of IN AnnotSV keeps
/// (`th`), written to OUT as the VCF AnnotSV 3.5 reads for a gnomAD-SV v4
/// source, the AN, AF and N_HOMALT of all genomes under the
/// controls_and_biobanks_* keys. VER is the gnomAD-SV release. The number
/// of records written.
pub fn gnomad_sv_filter(
    input: impl BufRead,
    out: &mut dyn Write,
    ver: &str,
    th: &Benign,
) -> io::Result<u64> {
    writeln!(out, "##fileformat=VCFv4.2")?;
    writeln!(
        out,
        "##source=gnomAD-SV v{ver} sites, all genomes: AN, AF and N_HOMALT under the controls_and_biobanks_* keys AnnotSV 3.5 reads"
    )?;
    writeln!(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    let mut n = 0;
    for line in input.split(b'\n') {
        let line = line?;
        if line.first() == Some(&b'#') {
            continue;
        }
        let f = fields(&line);
        let get = |i: usize| f.get(i).copied().unwrap_or(b"");
        if get(6) != b"PASS" {
            continue;
        }
        let empty: &[u8] = b"";
        let (mut end, mut t, mut an, mut af, mut hom) = (empty, empty, empty, empty, empty);
        let info = get(7);
        if !info.is_empty() {
            for kv in info.split(|&b| b == b';') {
                let Some(eq) = kv.iter().position(|&b| b == b'=') else {
                    continue;
                };
                let (k, v) = (&kv[..eq], &kv[eq + 1..]);
                match k {
                    b"END" => end = v,
                    b"SVTYPE" => t = v,
                    b"AN" => an = v,
                    b"AF" => af = v,
                    b"N_HOMALT" => hom = v,
                    _ => {}
                }
            }
        }
        if !matches!(t, b"DEL" | b"DUP" | b"INS" | b"INV") {
            continue;
        }
        if end.is_empty() || an.is_empty() || af.is_empty() || hom.is_empty() {
            continue;
        }
        if awk_number(an) < th.an || awk_number(af) < th.af || awk_number(hom) < th.homalt {
            continue;
        }
        let mut row = Vec::with_capacity(line.len() / 4);
        for (i, part) in [get(0), get(1), get(2)].iter().enumerate() {
            if i > 0 {
                row.push(b'\t');
            }
            row.extend_from_slice(part);
        }
        row.extend_from_slice(b"\tN\t<");
        row.extend_from_slice(t);
        row.extend_from_slice(b">\t.\tPASS\tEND=");
        row.extend_from_slice(end);
        row.extend_from_slice(b";SVTYPE=");
        row.extend_from_slice(t);
        row.extend_from_slice(b";controls_and_biobanks_AN=");
        row.extend_from_slice(an);
        row.extend_from_slice(b";controls_and_biobanks_AF=");
        row.extend_from_slice(af);
        row.extend_from_slice(b";controls_and_biobanks_N_HOMALT=");
        row.extend_from_slice(hom);
        row.push(b'\n');
        out.write_all(&row)?;
        n += 1;
    }
    Ok(n)
}

/// setup.sh's MANE reader: the RefSeq_nuc of every row of IN whose
/// MANE_status is "MANE Select" and whose RefSeq_nuc starts with NM_, one
/// per line, columns found by name in the first line. The number written.
pub fn mane_select(input: impl BufRead, out: &mut dyn Write) -> io::Result<u64> {
    let mut col: std::collections::HashMap<Vec<u8>, usize> = std::collections::HashMap::new();
    let mut n = 0;
    let mut first = true;
    for line in input.split(b'\n') {
        let line = line?;
        if first {
            first = false;
            if !line.is_empty() {
                for (i, name) in fields(&line).iter().enumerate() {
                    col.insert(name.to_vec(), i + 1);
                }
            }
            continue;
        }
        let f = fields(&line);
        // awk's $col["X"] of a column that is not there is $0.
        let at = |name: &[u8]| -> &[u8] {
            match col.get(name) {
                None => &line,
                Some(&i) => f.get(i - 1).copied().unwrap_or(b""),
            }
        };
        let nuc = at(b"RefSeq_nuc");
        if at(b"MANE_status") == b"MANE Select" && nuc.starts_with(b"NM_") {
            out.write_all(nuc)?;
            out.write_all(b"\n")?;
            n += 1;
        }
    }
    Ok(n)
}

/// `gzip -dc SRC | PROGRAM > DEST.part`: Err when SRC cannot be read whole
/// or DEST written.
fn through_gzip(
    src: &Path,
    dest: &Path,
    gz_out: bool,
    program: &dyn Fn(&mut dyn BufRead, &mut dyn Write) -> io::Result<u64>,
) -> io::Result<u64> {
    let f = fs::File::open(src)?;
    let mut input = BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(f));
    let o = fs::File::create(dest)?;
    if gz_out {
        let mut gz = flate2::write::GzEncoder::new(
            io::BufWriter::with_capacity(1 << 20, o),
            flate2::Compression::default(),
        );
        let n = program(&mut input, &mut gz)?;
        let mut w = gz.finish()?;
        w.flush()?;
        Ok(n)
    } else {
        let mut w = io::BufWriter::with_capacity(1 << 20, o);
        let n = program(&mut input, &mut w)?;
        w.flush()?;
        Ok(n)
    }
}

/// The SV types of AnnotSV's benign files, `benign_<type>_SV_GRCh38.sorted.bed`.
const BENIGN_TYPES: [&str; 4] = ["Loss", "Gain", "Ins", "Inv"];

fn benign_bed(dir: &Path, t: &str) -> PathBuf {
    dir.join(format!("benign_{t}_SV_GRCh38.sorted.bed"))
}

/// The different rows of a benign file on each chromosome, without `chr`;
/// none when the file is not there. AnnotSV's checkBed keeps the
/// chromosomes 1 to 22, X, Y and M and writes a repeated row once, so a
/// merge never leaves fewer.
pub fn benign_rows(bed: &Path) -> io::Result<BTreeMap<String, usize>> {
    let f = match fs::File::open(bed) {
        Ok(f) => f,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(BTreeMap::new()),
        Err(e) => return Err(e),
    };
    let mut rows: BTreeMap<String, HashSet<u64>> = BTreeMap::new();
    for line in BufReader::with_capacity(1 << 20, f).split(b'\n') {
        let line = line?;
        let row = line.trim_ascii();
        let row = row.strip_prefix(b"chr").unwrap_or(row);
        let chrom = String::from_utf8_lossy(row.split(|b| *b == b'\t').next().unwrap_or(b""));
        if !matches!(&*chrom, "X" | "Y" | "M" | "MT")
            && !chrom.parse::<u8>().is_ok_and(|n| (1..=22).contains(&n))
        {
            continue;
        }
        let mut h = DefaultHasher::new();
        row.hash(&mut h);
        rows.entry(chrom.into_owned())
            .or_default()
            .insert(h.finish());
    }
    Ok(rows.into_iter().map(|(c, r)| (c, r.len())).collect())
}

/// The first chromosome on which AFTER has fewer rows than BEFORE.
fn cut_at(before: &Path, after: &Path) -> io::Result<Option<String>> {
    let after = benign_rows(after)?;
    Ok(benign_rows(before)?
        .into_iter()
        .find(|(c, n)| after.get(c).is_none_or(|m| m < n))
        .map(|(c, _)| c))
}

/// The copy of the benign files as they were before the merge run. It is
/// there only while a merge is not finished.
fn benign_copy(dir: &Path) -> PathBuf {
    dir.join(".benign-before-merge")
}

/// The file in the copy that names the merge it was made for, in the words
/// of that merge's stamp.
const MERGE_OF: &str = "merge";

/// The start of the name of the adapter, the file a merge gives AnnotSV.
const ADAPTER: &str = "gnomad.v4.0.sv.chrAll.from-v";

/// Removes the adapters a stopped merge left: AnnotSV merges any it finds,
/// also in a sample's run.
fn remove_adapters(benign: &Path) -> io::Result<()> {
    for f in fs::read_dir(benign)? {
        let f = f?;
        if f.file_name().to_string_lossy().starts_with(ADAPTER) {
            remove_if_there(&f.path())?;
        }
    }
    Ok(())
}

/// Copies FROM to TO: written beside it, then renamed into place.
fn copy_whole(from: &Path, to: &Path) -> io::Result<()> {
    let part = p(&format!("{}.part", show(to)));
    fs::copy(from, &part)?;
    fs::File::open(&part)?.sync_all()?;
    fs::rename(&part, to)
}

/// Removes the copy, renamed first so that a half-removed one is never read.
fn drop_benign_copy(copy: &Path) -> io::Result<()> {
    let part = p(&format!("{}.part", show(copy)));
    fs::rename(copy, &part)?;
    fs::remove_dir_all(&part)
}

/// Puts the benign files back as they were before a merge that did not
/// finish. AnnotSV's own leftovers go first: it takes a
/// benign_*.tmp.formatted.bed it finds as complete, also one cut short.
fn restore_benign(benign: &Path, copy: &Path) -> io::Result<()> {
    for t in BENIGN_TYPES {
        for tmp in ["tmp.bed", "tmp.formatted.bed"] {
            remove_if_there(&benign.join(format!("benign_{t}_SV_GRCh38.{tmp}")))?;
        }
        let (kept, bed) = (benign_bed(copy, t), benign_bed(benign, t));
        if kept.exists() {
            copy_whole(&kept, &bed)?;
        } else {
            remove_if_there(&bed)?;
        }
    }
    drop_benign_copy(copy)
}

fn remove_if_there(f: &Path) -> io::Result<()> {
    match fs::remove_file(f) {
        Err(e) if e.kind() != io::ErrorKind::NotFound => Err(e),
        _ => Ok(()),
    }
}

/// Copies the benign files aside for [`restore_benign`], with the name of the
/// merge that is about to run ([`MERGE_OF`]). A merge stopped
/// under an older setup left no copy: when AnnotSV was sorting, its
/// formatted file holds every row and the sorted one is cut, so the
/// formatted one takes its place; when it was still writing the formatted
/// file, that one is cut and goes.
fn save_benign(benign: &Path, copy: &Path, merge: &str) -> io::Result<()> {
    let part = p(&format!("{}.part", show(copy)));
    match fs::remove_dir_all(&part) {
        Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
        _ => fs::create_dir(&part)?,
    }
    for t in BENIGN_TYPES {
        let bed = benign_bed(benign, t);
        let formatted = benign.join(format!("benign_{t}_SV_GRCh38.tmp.formatted.bed"));
        if formatted.exists() {
            if cut_at(&bed, &formatted)?.is_none() {
                fs::rename(&formatted, &bed)?;
            } else {
                fs::remove_file(&formatted)?;
            }
        }
        if bed.exists() {
            copy_whole(&bed, &benign_bed(&part, t))?;
        }
    }
    fs::write(part.join(MERGE_OF), format!("{merge}\n"))?;
    fs::rename(&part, copy)
}

/// install_annotsv_gnomad_sv: gnomAD-SV's sites, reduced to the records
/// AnnotSV keeps for its benign set ([`gnomad_sv_filter`]), merged into its
/// benign files by one AnnotSV run ([`annotsv_merge_benign`]). Only when no
/// benign file lost a row does gnomad-sv.installed record what was added;
/// a merge that failed or was stopped is undone from a copy.
pub fn annotsv_gnomad_sv(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = annotsv_dir(r);
    let benign = dir.join("Annotations_Human/SVincludedInFt/BenignSV/GRCh38");
    let stamp = benign.join("gnomad-sv.installed");
    let ver = r.version("GNOMAD_SV_VERSION");
    let sha = pin_with_override(r, "GNOMAD_SV_SHA256");
    let want = format!("gnomAD-SV {ver} sha256 {sha}");
    let url = format!("{GNOMAD_SV_URL_BASE}/{ver}/genome_sv/gnomad.v{ver}.sv.sites.vcf.gz");
    let dl = r.vars.nonempty("OG_DOWNLOADS").unwrap_or("").to_owned();
    let src = p(&format!("{dl}/gnomad.v{ver}.sv.sites.vcf.gz"));
    let adapter = benign.join(format!("{ADAPTER}{ver}-sites.vcf.gz"));
    let copy = benign_copy(&dir);
    if !keep::mkdir_p(&show(&benign), err) {
        return 1;
    }
    let put_back = |out: &mut dyn Write, err: &mut dyn Write| match restore_benign(&benign, &copy) {
        Ok(()) => true,
        Err(e) => {
            let _ = writeln!(err, "og setup install: {}: {e}", show(&benign));
            let _ = writeln!(
                out,
                "[WARN] Could not put AnnotSV's benign files back as they were; the copy stays in {}. Free some disk if it is full, and run setup.sh again.",
                show(&copy)
            );
            false
        }
    };
    if let Err(e) = remove_adapters(&benign) {
        let _ = writeln!(err, "og setup install: {}: {e}", show(&benign));
        return 1;
    }
    if copy.is_dir() {
        let merge = cat(&copy.join(MERGE_OF));
        if !merge.is_empty() && merge == cat(&stamp) {
            // The merge wrote its stamp, so it is complete: only its copy is left.
            let _ = drop_benign_copy(&copy);
        } else {
            // The files of a copy that names no merge can be older than the
            // stamp, so the stamp goes first and the merge is done again.
            if merge.is_empty()
                && let Err(e) = remove_if_there(&stamp)
            {
                let _ = writeln!(err, "og setup install: {}: {e}", show(&stamp));
                return 1;
            }
            let _ = writeln!(
                out,
                "  An earlier merge of gnomAD-SV did not finish; putting AnnotSV's benign files back as they were before it."
            );
            if !put_back(out, err) {
                return 1;
            }
        }
    }
    if cat(&stamp) == want {
        let _ = writeln!(
            out,
            "[OK] gnomAD-SV {ver} frequencies for AnnotSV already present."
        );
        return 0;
    }
    if nonempty(&stamp) {
        let _ = writeln!(
            out,
            "  {} records '{}'; adding {want}.",
            show(&stamp),
            cat(&stamp)
        );
        let _ = writeln!(
            out,
            "  The rows of the earlier release stay in AnnotSV's benign files; reinstall the bundle to drop them."
        );
    }
    keep::adopt(
        r,
        &show(&dir.join(file_name(&src))),
        &show(&src),
        Some(&Check {
            url: &url,
            sum: Some(("sha256", &sha)),
        }),
        out,
        err,
    );
    if !nonempty(&src) {
        let _ = writeln!(out, "Downloading gnomAD-SV {ver} sites (~1.7 GB)...");
    }
    flush(out, err);
    if !r.fetch(&url, &src, "sha256", &sha, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not download gnomAD-SV {ver}. Step 5 stops until it is in place; run setup.sh again."
        );
        return 1;
    }
    let _ = writeln!(
        out,
        "  Keeping the records AnnotSV uses for its benign set..."
    );
    let part = p(&format!("{}.part", show(&adapter)));
    let filtered = through_gzip(&src, &part, true, &|i, o| {
        gnomad_sv_filter(i, o, &ver, &BENIGN)
    });
    let n = match filtered {
        Ok(n) => n,
        Err(e) => {
            keep::rm_rf(&[&show(&part)], err);
            let _ = writeln!(err, "og setup install: {}: {e}", show(&src));
            let _ = writeln!(
                out,
                "[WARN] Could not read {}; removed nothing. Run setup.sh again.",
                show(&src)
            );
            return 1;
        }
    };
    if n == 0 {
        keep::rm_rf(&[&show(&part)], err);
        // The file matched its pinned sha256, so the conversion failed, not
        // the download: it stays for the next run.
        let _ = writeln!(
            out,
            "[WARN] Converting {} gave no record AnnotSV can use, though it matches its pinned sha256; it is kept. Free some disk if it is full, and run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if !keep::mv(&show(&part), &show(&adapter), err) {
        return 1;
    }
    if let Err(e) = save_benign(&benign, &copy, &want) {
        keep::rm_rf(&[&show(&adapter)], err);
        let _ = writeln!(err, "og setup install: {}: {e}", show(&copy));
        let _ = writeln!(
            out,
            "[WARN] Could not copy AnnotSV's benign files before the merge; kept {}. Free some disk if it is full, and run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if !annotsv_merge_benign(r, &adapter, out, err) || !merged_whole(&benign, &copy, out, err) {
        keep::rm_rf(&[&show(&adapter)], err);
        put_back(out, err);
        let _ = writeln!(
            out,
            "[WARN] AnnotSV did not merge gnomAD-SV {ver} into its benign set; kept {}. Run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if let Err(e) = fs::write(&stamp, format!("{want}\n")) {
        let _ = writeln!(err, "og setup install: cannot write {}: {e}", show(&stamp));
        return 1;
    }
    if let Err(e) = drop_benign_copy(&copy) {
        let _ = writeln!(err, "og setup install: cannot remove {}: {e}", show(&copy));
    }
    keep::done_with(r, &[&show(&src)], out, err);
    let _ = writeln!(
        out,
        "[OK] gnomAD-SV {ver}: {n} common SVs merged into AnnotSV's benign set ({})",
        show(&benign)
    );
    0
}

/// True when each benign file has at least the rows of its copy on every
/// chromosome. AnnotSV exits 0 after a write to these files fails, so its
/// exit code does not show a cut.
fn merged_whole(benign: &Path, copy: &Path, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    for t in BENIGN_TYPES {
        let bed = benign_bed(benign, t);
        match cut_at(&benign_bed(copy, t), &bed) {
            Ok(None) => {}
            Ok(Some(c)) => {
                let _ = writeln!(
                    out,
                    "[WARN] AnnotSV's merge run left fewer rows on chr{c} in {} than there were before it. Free some disk if it is full.",
                    file_name(&bed)
                );
                return false;
            }
            Err(e) => {
                let _ = writeln!(err, "og setup install: {}: {e}", show(&bed));
                return false;
            }
        }
    }
    true
}

/// The one-deletion VCF AnnotSV's merge run annotates.
pub const PROBE_VCF: &str = concat!(
    "##fileformat=VCFv4.2\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
    "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n",
    "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprobe\n",
    "chr20\t1000001\tsetup_probe\tN\t<DEL>\t100\tPASS\tEND=1001000;SVTYPE=DEL;SVLEN=-1000\tGT\t0/1\n",
);

/// `tail -n N FILE`.
fn tail(file: &Path, n: usize) -> Vec<u8> {
    let Ok(b) = fs::read(file) else {
        return Vec::new();
    };
    let body = b.strip_suffix(b"\n").unwrap_or(&b);
    let mut seen = 0;
    let mut start = 0;
    for (i, &ch) in body.iter().enumerate().rev() {
        if ch == b'\n' {
            seen += 1;
            if seen == n {
                start = i + 1;
                break;
            }
        }
    }
    b[start..].to_vec()
}

/// annotsv_merge_benign ADAPTER: AnnotSV merges a gnomad.v4.0.sv.chr*.vcf.gz
/// it finds in BenignSV/GRCh38 into its shared benign files at the start of
/// a run, then deletes it. One AnnotSV run on a one-deletion VCF does that
/// merge at setup, so sample runs find nothing to merge. True when AnnotSV
/// exits 0, ADAPTER is gone and the benign loss file is there.
pub fn annotsv_merge_benign(
    r: &Run,
    adapter: &Path,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> bool {
    let dir = annotsv_dir(r);
    let probe = dir.join(".setup-merge");
    let log = p(&format!("{}.log", show(&probe)));
    let loss = dir
        .join("Annotations_Human/SVincludedInFt/BenignSV/GRCh38/benign_Loss_SV_GRCh38.sorted.bed");
    let image = r.version("ANNOTSV_IMAGE");
    keep::rm_rf(&[&show(&probe)], err);
    if !keep::mkdir_p(&show(&probe.join("out")), err) {
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    if fs::write(probe.join("probe.vcf"), PROBE_VCF).is_err() {
        let _ = writeln!(err, "og setup install: cannot write {}", show(&probe));
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    let e = engine(r);
    flush(out, err);
    // The image first, with pull_image's retries: left to `docker run`, one
    // broken pull failed the merge in two seconds with exit 125.
    if !e.has(&image) && !images::pull_image(&e, &image, &r.vars, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not pull {image} for AnnotSV's merge run; Docker's message is above."
        );
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    let _ = writeln!(
        out,
        "  AnnotSV merges the records into its benign set (one run, a few minutes)..."
    );
    let (Some(vcf), Some(tsv), Some(od), Some(ad)) = (
        c(r, &probe.join("probe.vcf"), err),
        c(r, &probe.join("out/probe.tsv"), err),
        c(r, &probe.join("out"), err),
        c(r, &dir, err),
    ) else {
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    };
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let name = format!("og-annotsv-merge-{}-{nonce}", std::process::id());
    let rest: Vec<String> = [
        "--name",
        &name,
        "--cpus",
        "2",
        "--memory",
        "8g",
        &image,
        "AnnotSV",
        "-SVinputFile",
        &vcf,
        "-outputFile",
        &tsv,
        "-outputDir",
        &od,
        "-genomeBuild",
        "GRCh38",
        "-annotationsDir",
        &ad,
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    // The annotations folder is writable: AnnotSV rewrites its benign files there.
    let ri = RunIn {
        rw: vec![show(&dir)],
        ..RunIn::default()
    };
    let rc = match (
        ri.argv(&Place::from_vars(&r.vars), &rest),
        fs::File::create(&log),
    ) {
        (Ok(argv), Ok(f)) => {
            flush(out, err);
            let f2 = f.try_clone();
            let mut cmd = Command::new(&e.cmd);
            cmd.args(&argv).stdin(Stdio::null()).stdout(f);
            if let Ok(f2) = f2 {
                cmd.stderr(f2);
            }
            match crate::child::container_status(&mut cmd, name) {
                Ok(s) => exit_code(s),
                Err(_) => 127,
            }
        }
        (Err(m), _) => {
            let _ = writeln!(err, "{m}");
            2
        }
        (_, Err(x)) => {
            let _ = writeln!(err, "og setup install: cannot write {}: {x}", show(&log));
            1
        }
    };
    let left = adapter.exists();
    if rc != 0 || left || !nonempty(&loss) {
        let _ = writeln!(
            out,
            "[WARN] AnnotSV's merge run: exit {rc}, {} {}. Its log: {}",
            file_name(adapter),
            if left { "still there" } else { "consumed" },
            show(&log)
        );
        flush(out, err);
        let _ = err.write_all(&tail(&log, 20));
        keep::rm_rf(&[&show(&probe)], err);
        return false;
    }
    keep::rm_rf(&[&show(&probe)], err);
    keep::rm_rf(&[&show(&log)], err);
    true
}

/// The shell's `$?` of a finished command.
fn exit_code(s: std::process::ExitStatus) -> i32 {
    use std::os::unix::process::ExitStatusExt;
    s.code()
        .or_else(|| s.signal().map(|n| 128 + n))
        .unwrap_or(1)
}

/// install_annotsv_mane: the MANE Select RefSeq transcripts of MANE
/// MANE_RELEASE, one per line ([`mane_select`]), which step 05 passes as
/// -txFile; mane_select_refseq.release records the release and checksum.
pub fn annotsv_mane(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let dir = annotsv_dir(r);
    let list = dir.join("mane_select_refseq.txt");
    let stamp = dir.join("mane_select_refseq.release");
    let rel = r.version("MANE_RELEASE");
    let sha = pin_with_override(r, "MANE_SUMMARY_SHA256");
    let want = format!("MANE {rel} sha256 {sha}");
    let url = format!("{MANE_URL_BASE}/release_{rel}/MANE.GRCh38.v{rel}.summary.txt.gz");
    let dl = r.vars.nonempty("OG_DOWNLOADS").unwrap_or("").to_owned();
    let src = p(&format!("{dl}/MANE.GRCh38.v{rel}.summary.txt.gz"));
    if nonempty(&list) && cat(&stamp) == want {
        let _ = writeln!(
            out,
            "[OK] MANE {rel} Select transcripts for AnnotSV already present."
        );
        return 0;
    }
    keep::adopt(
        r,
        &show(&dir.join(file_name(&src))),
        &show(&src),
        Some(&Check {
            url: &url,
            sum: Some(("sha256", &sha)),
        }),
        out,
        err,
    );
    flush(out, err);
    if !r.fetch(&url, &src, "sha256", &sha, err) {
        let _ = writeln!(
            out,
            "[WARN] Could not download the MANE {rel} summary. Step 5 stops until it is in place; run setup.sh again."
        );
        return 1;
    }
    let part = p(&format!("{}.part", show(&list)));
    let n = match through_gzip(&src, &part, false, &|i, o| mane_select(i, o)) {
        Ok(n) => n,
        Err(e) => {
            keep::rm_rf(&[&show(&part)], err);
            let _ = writeln!(err, "og setup install: {}: {e}", show(&src));
            let _ = writeln!(
                out,
                "[WARN] Could not read {}. Run setup.sh again.",
                show(&src)
            );
            return 1;
        }
    };
    if n == 0 {
        keep::rm_rf(&[&show(&part)], err);
        let _ = writeln!(
            out,
            "[WARN] Reading {} gave no MANE Select RefSeq transcript, though it matches its pinned sha256; it is kept. Free some disk if it is full, and run setup.sh again.",
            show(&src)
        );
        return 1;
    }
    if !keep::mv(&show(&part), &show(&list), err) {
        return 1;
    }
    if let Err(e) = fs::write(&stamp, format!("{want}\n")) {
        let _ = writeln!(err, "og setup install: cannot write {}: {e}", show(&stamp));
        return 1;
    }
    keep::done_with(r, &[&show(&src)], out, err);
    let _ = writeln!(
        out,
        "[OK] MANE {rel}: {n} MANE Select transcripts for AnnotSV ({})",
        show(&list)
    );
    0
}

// --- --exomiser-data ------------------------------------------------------------

/// `--exomiser-data`: the data, then Exomiser's image.
pub fn exomiser_opt_in(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if exomiser_data(r, out, err) != 0 {
        return 1;
    }
    let img = r.version("EXOMISER_IMAGE");
    u8::from(!images::ensure_image(
        &engine(r),
        &img,
        "48",
        &r.vars,
        out,
        err,
    ))
}

/// install_exomiser_data: Exomiser's hg38 and phenotype data of release
/// EXOMISER_DATA_VERSION (step 48) into `reference/exomiser-<release>/`. Each
/// zip is checked against its sha256, unpacked by og into unpack.part, and
/// kept in the downloads folder; a folder is moved into place only whole.
pub fn exomiser_data(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let v = r.version("EXOMISER_DATA_VERSION");
    let dest = p(&format!("{}/reference/exomiser-{v}", r.genome));
    let has = |part: &str| dest.join(format!("{v}_{part}")).is_dir();
    if has("hg38") && has("phenotype") {
        let _ = writeln!(
            out,
            "[OK] Exomiser {v} data (step 48) already present: {}",
            show(&dest)
        );
        return 0;
    }
    let _ = writeln!(out, "  {EXOMISER_TERMS} See docs/48-exomiser.md.");
    if !keep::mkdir_p(&show(&dest), err) {
        return 1;
    }
    for (part, pin) in [
        ("hg38", r.version("EXOMISER_HG38_SHA256")),
        ("phenotype", r.version("EXOMISER_PHENOTYPE_SHA256")),
    ] {
        if has(part) {
            continue;
        }
        let Some(url) = source_field(r, "exomiser_data", Some(part), "url", err) else {
            return 1;
        };
        let Some(zip) = source_field(r, "exomiser_data", Some(part), "path", err) else {
            return 1;
        };
        let zip = p(&zip);
        keep::adopt(
            r,
            &show(&dest.join(file_name(&zip))),
            &show(&zip),
            Some(&Check {
                url: &url,
                sum: Some(("sha256", &pin)),
            }),
            out,
            err,
        );
        // A zip kept by an unpack that failed is used again once its sha256
        // still matches.
        if zip.is_file() && sha256(&zip) == pin {
            let _ = writeln!(
                out,
                "Using the checked {} kept from the last run.",
                file_name(&zip)
            );
        } else {
            let _ = writeln!(
                out,
                "Downloading Exomiser's {v}_{part}.zip (resumes when run again)..."
            );
            flush(out, err);
            if !r.fetch(&url, &zip, "sha256", &pin, err) {
                let _ = writeln!(
                    out,
                    "[WARN] Could not download Exomiser's {part} data. Step 48 needs it; run: {} --exomiser-data {}",
                    r.script, r.genome
                );
                return 1;
            }
        }
        let unpack = dest.join("unpack.part");
        keep::rm_rf(&[&show(&unpack)], err);
        flush(out, err);
        let unzipped = crate::unzip::cli(&[show(&zip), show(&unpack)]) == 0;
        let got = unpack.join(format!("{v}_{part}"));
        if !unzipped || !got.is_dir() {
            keep::rm_rf(&[&show(&unpack)], err);
            let _ = writeln!(
                out,
                "[WARN] Could not unpack {}; it is kept: run this command again.",
                show(&zip)
            );
            return 1;
        }
        if !keep::mv(&show(&got), &show(&dest.join(format!("{v}_{part}"))), err) {
            return 1;
        }
        keep::rm_rf(&[&show(&unpack)], err);
        keep::done_with(r, &[&show(&zip)], out, err);
    }
    let _ = writeln!(
        out,
        "[OK] Exomiser {v} hg38 and phenotype data (step 48): {}",
        show(&dest)
    );
    0
}

// --- --annotation-scores --------------------------------------------------------

/// `--annotation-scores`: the licence notices (not in an --everything
/// row), then the scores.
pub fn annotation_scores_opt_in(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if r.vars.get("SETUP_EVERYTHING_SCOPE") != Some("row") {
        for t in ANNOTATION_SCORE_TERMS {
            let _ = writeln!(out, "  {t}");
        }
    }
    annotation_scores(r, out, err)
}

/// `${file/.masked./.raw.}`: the first `.masked.` of FILE made `.raw.`.
pub fn raw_name(file: &str) -> String {
    file.replacen(".masked.", ".raw.", 1)
}

/// install_annotation_scores: CADD, SpliceAI (the masked scores, or the
/// raw ones when both of a kind are there), REVEL and AlphaMissense under
/// annotations/, under its lock, after the byte-exact disk check of what
/// CADD and SpliceAI still need.
pub fn annotation_scores(r: &Run, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    annotation_scores_with(r, &disk::Shell, out, err)
}

/// [`annotation_scores`], with PROBE reading the disk.
pub fn annotation_scores_with(
    r: &Run,
    probe: &dyn Probe,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    let dir = p(&format!("{}/annotations", r.genome));
    if !keep::mkdir_p(&show(&dir), err) {
        return 1;
    }
    let _guard = match lock::scores_guard(&dir, out) {
        Ok(guard) => guard,
        Err(e) => {
            let _ = writeln!(
                err,
                "ERROR: cannot lock annotation scores in {}: {e}",
                dir.display()
            );
            return 1;
        }
    };
    let Some(_held) = hold(&dir.join(".setup-scores.lock"), out, err) else {
        return 1;
    };
    reclaim_abandoned_stages(&dir);
    let keys: Vec<String> = r
        .version("SPLICEAI_MASKED_FILES")
        .split_whitespace()
        .map(str::to_owned)
        .collect();
    let mut masked = String::new();
    for pair in keys.chunks(2) {
        let key = &pair[0];
        let file = r
            .version(key)
            .split_whitespace()
            .next()
            .unwrap_or("")
            .to_owned();
        let raw = p(&format!("{}/{}", show(&dir), raw_name(&file)));
        let raw_tbi = p(&format!("{}.tbi", show(&raw)));
        if nonempty(&raw) && nonempty(&raw_tbi) {
            let _ = writeln!(
                out,
                "[OK] SpliceAI raw scores already present: {} and {}",
                show(&raw),
                show(&raw_tbi)
            );
        } else {
            masked.push_str(&format!(
                " {key} {}",
                pair.get(1).map(String::as_str).unwrap_or("")
            ));
        }
    }
    let cadd = r.version("CADD_FILES");
    let mut checked = small::Checked::default();
    let keys = format!("{cadd} {masked}");
    if !annotation_score_disk_ok(r, probe, &dir, &keys, &mut checked, err) {
        return 1;
    }
    let mut rc = 0;
    if small::indexed_downloads(
        r,
        &dir,
        &r.version("CADD_BASE_URL"),
        &cadd,
        &checked,
        out,
        err,
    ) != 0
    {
        rc = 1;
    }
    if !masked.is_empty()
        && small::indexed_downloads(
            r,
            &dir,
            &r.version("SPLICEAI_MASKED_BASE_URL"),
            &masked,
            &checked,
            out,
            err,
        ) != 0
    {
        rc = 1;
    }
    if !revel(r, &dir, out, err) {
        let _ = writeln!(err, "[WARN] Could not install REVEL.");
        rc = 1;
    }
    if !alphamissense(r, &dir, out, err) {
        let _ = writeln!(err, "[WARN] Could not install AlphaMissense.");
        rc = 1;
    }
    rc
}

/// Whether removing `path` is known to free the space of its size: a
/// regular file with one link. Never on macOS: an APFS clone (`cp -c`, a
/// Finder copy) shares its blocks with the file it was copied from and
/// looks like any other file, one link included. Linux has no such copy on
/// ext4; on Btrfs and XFS a `cp --reflink` copy is not told apart, and the
/// check can then count space that a removal does not free.
fn removal_frees_its_size(path: &Path) -> bool {
    #[cfg(target_os = "macos")]
    {
        let _ = path;
        false
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        use std::os::unix::fs::MetadataExt;
        fs::symlink_metadata(path).is_ok_and(|m| m.file_type().is_file() && m.nlink() == 1)
    }
    #[cfg(not(unix))]
    {
        fs::symlink_metadata(path).is_ok_and(|m| m.file_type().is_file())
    }
}

/// annotation_score_disk_ok DIR KEYS: the data files of KEYS (data and
/// index pins, two by two) that are not there whole still need their full
/// size, less what an interrupted .part holds; that sum plus 5 GiB must be
/// free on DIR's filesystem. CADD's sizes are CADD_SNV_BYTES and
/// CADD_INDEL_BYTES; a SpliceAI pin starts with its size. A size that is
/// not a whole number fails the check with an error (bash's arithmetic
/// stopped there too, less plainly). A file whose checksum was read is kept
/// in `checked`, for the download that follows.
pub fn annotation_score_disk_ok(
    r: &Run,
    probe: &dyn Probe,
    dir: &Path,
    keys: &str,
    checked: &mut small::Checked,
    err: &mut dyn Write,
) -> bool {
    let rows = small::pin_rows(r, keys);
    let mut wants = Vec::new();
    for pair in rows.chunks_exact(2) {
        let (file, kind, pin) = small::three(&pair[0]);
        let (index, _, _) = small::three(&pair[1]);
        let dest = p(&format!("{}/{file}", show(dir)));
        if nonempty(&dest) && nonempty(&p(&format!("{}/{index}", show(dir)))) {
            continue;
        }
        let bytes = match file.as_str() {
            "whole_genome_SNVs.tsv.gz" => r.version("CADD_SNV_BYTES"),
            "gnomad.genomes.r4.0.indel.tsv.gz" => r.version("CADD_INDEL_BYTES"),
            _ => pin.split(':').next().unwrap_or("").to_owned(),
        };
        // Credit an existing data file on an index retry by size alone only when
        // removing it is known to free its space: fetch::OnWrong::Replace
        // then does so before downloading the replacement, and ~185 GB of
        // CADD/SpliceAI files are not read here. Otherwise (a symlink, a
        // hard link, any file on macOS) credit it only when the pinned
        // checksum also verifies.
        if nonempty(&dest)
            && fs::metadata(&dest).is_ok_and(|m| m.len().to_string() == bytes)
            && (removal_frees_its_size(&dest) || checked.check(&kind, &pin, &dest, &file))
        {
            continue;
        }
        let Ok(n) = bytes.parse::<u64>() else {
            let _ = writeln!(
                err,
                "ERROR: the size of {file} for the disk check is not a whole number of bytes: '{bytes}'"
            );
            return false;
        };
        let part = p(&format!("{}.part", show(&dest)));
        let have = if nonempty(&part) {
            fs::metadata(&part).map_or(0, |m| m.len())
        } else {
            0
        };
        wants.push(disk::Want {
            bytes: n,
            have_whole: false,
            part: have,
        });
    }
    let remaining = disk::remaining(&wants);
    let retry = format!(
        "{} --annotation-scores {}",
        shell_quote(&r.script),
        shell_quote(&r.genome)
    );
    let free = if remaining > 0 {
        probe.free_kib(dir)
    } else {
        None
    };
    disk::annotation_scores_fit(remaining, free, &retry, err)
}

/// install_revel: REVEL's zip (row revel of assets/data-sources.tsv)
/// projected onto GRCh38 by og setup revel, compressed and indexed by bgzip
/// and tabix in GATK_IMAGE, and moved into place as a pair.
pub fn revel(r: &Run, dir: &Path, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let dest = dir.join("revel_grch38.tsv.gz");
    let tbi = dir.join("revel_grch38.tsv.gz.tbi");
    if nonempty(&dest) && nonempty(&tbi) {
        return true;
    }
    let gatk = r.version("GATK_IMAGE");
    if !images::ensure_image(&engine(r), &gatk, "30", &r.vars, out, err) {
        return false;
    }
    let Some(zip) = source_field(r, "revel", None, "path", err) else {
        return false;
    };
    flush(out, err);
    if !fetch_source(r, "revel", err) {
        return false;
    }
    let Some(stage) = Stage::new(dir, "revel", err) else {
        return false;
    };
    let tsv_host = stage.dir.join("revel_grch38.tsv");
    let Some(tsv) = c(r, &tsv_host, err) else {
        return false;
    };
    let bgz = format!("{tsv}.gz");
    flush(out, err);
    if crate::revel::cli(&[zip.clone(), show(&tsv_host)], &mut io::sink(), err) != 0 {
        return false;
    }
    let st: &[&Path] = &[&stage.dir];
    if run_in(
        r,
        st,
        &[gatk.clone(), "bgzip".into(), "-f".into(), tsv],
        err,
    ) != 0
    {
        return false;
    }
    let tabix = [
        gatk,
        "tabix".into(),
        "-s".into(),
        "1".into(),
        "-b".into(),
        "2".into(),
        "-e".into(),
        "2".into(),
        bgz,
    ];
    if run_in(r, st, &tabix, err) != 0 {
        return false;
    }
    let s_gz = stage.dir.join("revel_grch38.tsv.gz");
    let s_tbi = stage.dir.join("revel_grch38.tsv.gz.tbi");
    if !(nonempty(&s_gz) && nonempty(&s_tbi)) {
        return false;
    }
    if !keep::rm_rf(&[&show(&tbi)], err) {
        return false;
    }
    if !(keep::mv(&show(&s_gz), &show(&dest), err) && keep::mv(&show(&s_tbi), &show(&tbi), err)) {
        return false;
    }
    keep::done_with(r, &[&zip], out, err);
    true
}

/// install_alphamissense: AlphaMissense's scores (row alphamissense), kept
/// as published (BGZF) and indexed by tabix in GATK_IMAGE through a hard
/// link in a staging folder, so no second copy is written.
pub fn alphamissense(r: &Run, dir: &Path, out: &mut dyn Write, err: &mut dyn Write) -> bool {
    let name = "AlphaMissense_hg38.tsv.gz";
    let dest = dir.join(name);
    let tbi = dir.join(format!("{name}.tbi"));
    if nonempty(&dest) && nonempty(&tbi) {
        return true;
    }
    let gatk = r.version("GATK_IMAGE");
    if !images::ensure_image(&engine(r), &gatk, "30", &r.vars, out, err) {
        return false;
    }
    let (Some(url), Some(sha)) = (
        source_field(r, "alphamissense", None, "url", err),
        source_field(r, "alphamissense", None, "value", err),
    ) else {
        return false;
    };
    if !nonempty(&dest) || sha256(&dest) != sha {
        if !keep::rm_rf(&[&show(&tbi)], err) {
            return false;
        }
        flush(out, err);
        if !r.fetch(&url, &dest, "sha256", &sha, err) {
            return false;
        }
    }
    let Some(stage) = Stage::new(dir, "alphamissense", err) else {
        return false;
    };
    let linked = stage.dir.join(name);
    if let Err(e) = lock::with_stage_write(|| fs::hard_link(&dest, &linked)) {
        let _ = writeln!(
            err,
            "ln: failed to create hard link '{}' => '{}': {e}",
            show(&linked),
            show(&dest)
        );
        let copied = fs::File::open(&dest).and_then(|mut src| stage_copy_from(&linked, &mut src));
        if copied.is_err() {
            return false;
        }
    }
    let Some(cl) = c(r, &linked, err) else {
        return false;
    };
    let tabix = [
        gatk,
        "tabix".into(),
        "-s".into(),
        "1".into(),
        "-b".into(),
        "2".into(),
        "-e".into(),
        "2".into(),
        cl,
    ];
    if run_in(r, &[&stage.dir], &tabix, err) != 0 {
        return false;
    }
    let s_tbi = stage.dir.join(format!("{name}.tbi"));
    nonempty(&s_tbi) && keep::mv(&show(&s_tbi), &show(&tbi), err)
}

fn stage_copy_from(linked: &Path, src: &mut dyn io::Read) -> io::Result<u64> {
    let mut dst = lock::with_stage_write(|| fs::File::create(linked))?;
    io::copy(src, &mut dst)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The disk check of a symlinked data file reads its checksum; the
    /// download that follows does not read it a second time, unless the
    /// file changed in between.
    #[cfg(unix)]
    #[test]
    fn a_data_file_the_disk_check_read_is_not_read_again() {
        struct Full;
        impl Probe for Full {
            fn free_kib(&self, _: &Path) -> Option<String> {
                Some("0".into())
            }
            fn used_kib(&self, _: &Path) -> Option<String> {
                None
            }
        }
        const FILE: &str = "whole_genome_SNVs.tsv.gz";
        let d = og_io::scratch::ScratchDir::new("og-checked-once");
        let (root, genome, serve) = (d.join("root"), d.join("genome"), d.join("serve"));
        let dir = genome.join("annotations");
        for made in [&root, &dir, &serve] {
            fs::create_dir_all(made).unwrap();
        }
        fs::write(serve.join(FILE), "pinned").unwrap();
        fs::write(serve.join("index"), "index").unwrap();
        let md5 = |name: &str| fetch::digest(Kind::Md5, &serve.join(name)).unwrap();
        fs::write(
            root.join("versions.env"),
            format!(
                "CADD_SNV_BYTES=\"6\"\nDATA=\"{FILE} md5 {}\"\nINDEX=\"index md5 {}\"\n",
                md5(FILE),
                md5("index")
            ),
        )
        .unwrap();
        let r = Run::new(
            &root,
            crate::install::Vars::from_map(BTreeMap::new()),
            "scripts/setup.sh",
            &genome.to_string_lossy(),
            false,
            &mut io::sink(),
        )
        .unwrap();
        let (kept, dest) = (d.join("kept"), dir.join(FILE));
        fs::write(&kept, "pinned").unwrap();
        std::os::unix::fs::symlink(&kept, &dest).unwrap();
        let base = format!("file://{}", serve.display());
        // The checks of one install: the disk check, then the download step.
        // The index is downloaded each time, which is one check of its own.
        let install = |between: &dyn Fn()| {
            let _ = fs::remove_file(dir.join("index"));
            let (mut checked, mut err) = (small::Checked::default(), Vec::new());
            fetch::CHECKS.set(0);
            let fits =
                annotation_score_disk_ok(&r, &Full, &dir, "DATA INDEX", &mut checked, &mut err);
            assert!(fits, "{}", String::from_utf8_lossy(&err));
            assert_eq!(fetch::CHECKS.get(), 1, "the disk check reads the file");
            between();
            let rc = small::indexed_downloads(
                &r,
                &dir,
                &base,
                "DATA INDEX",
                &checked,
                &mut io::sink(),
                &mut err,
            );
            let err = String::from_utf8(err).unwrap();
            assert_eq!(rc, 0, "{err}");
            assert_eq!(fs::read_to_string(&dest).unwrap(), "pinned", "{err}");
            (fetch::CHECKS.get(), err)
        };
        let (checks, err) = install(&|| {});
        assert_eq!(checks, 2, "one for the file and one for its index: {err}");
        assert!(err.contains("already here and matches its md5"), "{err}");
        // A file of the same size written over it since is read, and replaced.
        let (_, err) = install(&|| fs::write(&kept, "broken").unwrap());
        assert!(err.contains("is not the pinned file"), "{err}");
    }
    use std::sync::mpsc;
    use std::time::Duration;

    struct ProbingReader {
        data: &'static [u8],
        pos: usize,
        probed: bool,
        lock_available_during_copy: bool,
    }

    impl io::Read for ProbingReader {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if !self.probed {
                self.probed = true;
                let (tx, rx) = mpsc::channel();
                let handle = std::thread::spawn(move || {
                    lock::with_stage_write(|| {
                        let _ = tx.send(());
                    });
                });
                self.lock_available_during_copy =
                    rx.recv_timeout(Duration::from_millis(500)).is_ok();
                if self.lock_available_during_copy {
                    let _ = handle.join();
                }
            }
            let remaining = &self.data[self.pos..];
            let n = remaining.len().min(buf.len());
            buf[..n].copy_from_slice(&remaining[..n]);
            self.pos += n;
            Ok(n)
        }
    }

    #[test]
    fn fallback_copy_does_not_hold_stage_registry_lock_while_copying() {
        let dir = std::env::temp_dir().join(format!("og-stage-copy-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let linked = dir.join("AlphaMissense_hg38.tsv.gz");
        let mut reader = ProbingReader {
            data: b"payload",
            pos: 0,
            probed: false,
            lock_available_during_copy: false,
        };
        let n = stage_copy_from(&linked, &mut reader).unwrap();
        let body = fs::read(&linked).unwrap();
        let _ = fs::remove_dir_all(&dir);
        assert_eq!(n, 7);
        assert_eq!(body, b"payload");
        assert!(
            reader.lock_available_during_copy,
            "stage registry lock was held during fallback copy"
        );
    }
}
