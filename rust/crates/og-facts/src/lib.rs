//! `og facts`: the `ownhealth.genome-facts/v1` file of a finished run, the
//! one file OwnHealth imports (docs/ownhealth.md). OwnHealth owns the format;
//! `assets/ownhealth/genome-facts.v1.json` is its schema, copied unchanged.
//!
//! ```text
//! og facts --sample S --sample-dir DIR --reference FASTA [--assets DIR] [--out FILE]
//!          [--samplesheet FILE] [--host-dir DIR]
//! ```
//!
//! Reads the sample folder's stable outputs ([`build`]) and writes
//! `DIR/facts/S_genome_facts.json` (or `--out`). The reference is the
//! uncompressed GRCh38 FASTA the run used, with its `.fai`: the VRS
//! identifiers are worked out on it. `--samplesheet` is the run's samplesheet
//! (default `DIR/nextflow/samplesheet.csv`, when it is there), which names the
//! files the run started from. In a container, `--host-dir` is the sample
//! folder's absolute path on the host. What is left out, and why, goes to
//! stderr. Exit 0 written, 1 a missing or unreadable input, 2 bad arguments.

pub mod build;
pub mod panels;
pub mod rules;
pub mod vrs;

use std::io::Write;
use std::path::{Path, PathBuf};

use og_intervals::fasta::Indexed;
use pycompat::json::{self, Dump};

const USAGE: &str = "usage: og facts --sample S --sample-dir DIR --reference FASTA [--assets DIR] [--out FILE]\n                [--samplesheet FILE] [--host-dir DIR]\n";

/// The uncompressed reference FASTA, read through its `.fai`.
pub struct Fasta(pub Indexed);

impl build::Genome for Fasta {
    fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        self.0
            .fetch(chrom, beg, end)
            .map_err(|e| e.to_string())?
            .ok_or_else(|| format!("{chrom} is not in the reference"))
    }
}

/// The reference must name at least one of GRCh38's chromosomes (`chr1` to
/// `chrM`), and each it has must have GRCh38's length, or every VRS
/// identifier would name the wrong sequence. A slice of GRCh38 (the CI
/// fixture's) passes: a finding on a chromosome it lacks is left out, and
/// its gene is marked partial with that reason.
pub fn check_build(fasta: &Indexed, p: &panels::Panels) -> Result<(), String> {
    let mut found = 0;
    for (chrom, (_, len)) in &p.refget {
        if let Some(e) = fasta.entry(chrom) {
            if e.len != *len {
                return Err(format!(
                    "the reference's {chrom} has {} bases, GRCh38's has {len}: not a GRCh38 reference",
                    e.len
                ));
            }
            found += 1;
        }
    }
    if found == 0 {
        return Err(
            "the reference names none of GRCh38's chromosomes (chr1 to chr22, chrX, chrY, chrM): not a GRCh38 reference"
                .to_owned(),
        );
    }
    Ok(())
}

/// The `assets/` folder of the checkout the binary sits in, as `og summary
/// collect` finds it.
fn default_assets() -> PathBuf {
    og_io::assets::beside_exe("ownhealth/genome-facts.v1.json")
        .unwrap_or_else(|| PathBuf::from("assets"))
}

struct Args {
    sample: String,
    dir: PathBuf,
    reference: PathBuf,
    assets: PathBuf,
    out: Option<PathBuf>,
    source: build::Source,
}

fn parse(args: &[String]) -> Result<Args, String> {
    let (mut sample, mut dir, mut reference, mut assets, mut out) = (None, None, None, None, None);
    let (mut samplesheet, mut host_dir) = (None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let slot = match a.as_str() {
            "--sample" => &mut sample,
            "--sample-dir" => &mut dir,
            "--reference" => &mut reference,
            "--assets" => &mut assets,
            "--out" => &mut out,
            "--samplesheet" => &mut samplesheet,
            "--host-dir" => &mut host_dir,
            other => return Err(format!("unrecognized argument: {other}")),
        };
        *slot = Some(
            it.next()
                .ok_or_else(|| format!("{a} needs a value"))?
                .clone(),
        );
    }
    let need = |v: Option<String>, k: &str| v.ok_or_else(|| format!("{k} is required"));
    let sample = need(sample, "--sample")?;
    let dir = PathBuf::from(need(dir, "--sample-dir")?);
    let host_dir = match host_dir.map(PathBuf::from) {
        Some(d) if d.is_absolute() => d,
        Some(d) => return Err(format!("--host-dir {}: not an absolute path", d.display())),
        None => std::path::absolute(&dir).map_err(|e| format!("{}: {e}", dir.display()))?,
    };
    Ok(Args {
        sample,
        dir,
        reference: need(reference, "--reference")?.into(),
        assets: assets.map_or_else(default_assets, PathBuf::from),
        out: out.map(PathBuf::from),
        source: build::Source {
            host_dir,
            samplesheet: samplesheet.map(PathBuf::from),
        },
    })
}

fn run(a: &Args, out: &mut dyn Write, err: &mut dyn Write) -> Result<PathBuf, String> {
    let p = panels::Panels::load(&a.assets)?;
    let fasta =
        Indexed::open(&a.reference).map_err(|e| format!("{}: {e}", a.reference.display()))?;
    check_build(&fasta, &p)?;
    let built = build::build_from(&a.sample, &a.dir, &a.source, &p, &mut Fasta(fasta))?;
    for w in &built.warnings {
        let _ = writeln!(err, "og facts: {w}");
    }
    let target = a.out.clone().unwrap_or_else(|| {
        a.dir
            .join("facts")
            .join(format!("{}_genome_facts.json", a.sample))
    });
    let body = json::dumps(
        &built.doc,
        &Dump {
            indent: Some(1),
            ensure_ascii: false,
            ..Dump::default()
        },
    )
    .map_err(|e| format!("{e:?}"))?
        + "\n";
    write_atomic(&target, body.as_bytes())?;
    let n = match &built.doc {
        json::Value::Object(m) => ["facts", "structural_facts"]
            .iter()
            .map(|key| match m.get(*key) {
                Some(json::Value::Array(a)) => a.len(),
                _ => 0,
            })
            .sum(),
        _ => 0,
    };
    let _ = writeln!(
        out,
        "Genome facts for OwnHealth written: {} ({n} facts)",
        target.display()
    );
    Ok(target)
}

/// Writes `path` through [`og_io::write_atomic`], after it makes the
/// folder. The temporary file beside it is new for each write, so a reader
/// never sees half a file, two writers never share one, and a name a killed
/// run left behind is skipped. On Unix the file is the owner's only from the
/// moment it exists (mode 0600 less the umask, or the stricter mode of the
/// file it replaces): it holds a person's genome findings. When og runs as
/// root, `NXF_OWNER` names its owner as the shared writer documents.
fn write_atomic(path: &Path, body: &[u8]) -> Result<(), String> {
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    og_io::write_atomic(path, body).map_err(|e| format!("{}: {e}", path.display()))
}

/// Runs `og facts ARGS`; returns the exit code.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let a = match parse(args) {
        Ok(a) => a,
        Err(e) => {
            let _ = write!(err, "{USAGE}");
            let _ = writeln!(err, "og facts: error: {e}");
            return 2;
        }
    };
    match run(&a, out, err) {
        Ok(_) => 0,
        Err(e) => {
            let _ = writeln!(err, "og facts: ERROR: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn the_file_is_the_owners_only() {
        use std::os::unix::fs::PermissionsExt;
        let dir = std::env::temp_dir().join(format!("og-facts-mode-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let path = dir.join("facts").join("S_genome_facts.json");
        // Temporary files a killed run left under this process id, in the
        // shared writer's name format (a restarted container is pid 1
        // again), block no write and are not removed.
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        let stale: Vec<PathBuf> = (0..8)
            .map(|n| {
                path.with_file_name(format!(
                    ".S_genome_facts.json.tmp-{}-{n}",
                    std::process::id()
                ))
            })
            .collect();
        for s in &stale {
            std::fs::write(s, b"half").unwrap();
        }
        write_atomic(&path, b"{}\n").unwrap();
        // A second write of the same path in this process uses its own
        // temporary file and replaces the first.
        write_atomic(&path, b"{\"a\":1}\n").unwrap();
        let mode = std::fs::metadata(&path).unwrap().permissions().mode();
        let left: Vec<_> = std::fs::read_dir(path.parent().unwrap())
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .collect();
        let body = std::fs::read_to_string(&path).unwrap();
        let kept = stale.iter().all(|s| s.is_file());
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(mode & 0o777, 0o600, "{mode:o}");
        assert_eq!(body, "{\"a\":1}\n");
        assert!(kept, "the stale temporary files stay");
        assert_eq!(
            left.len(),
            1 + stale.len(),
            "the file and the stale ones: {left:?}"
        );
    }

    #[cfg(unix)]
    #[test]
    fn a_rewrite_keeps_the_stricter_mode_of_the_file_it_replaces() {
        use std::os::unix::fs::PermissionsExt;
        let dir = std::env::temp_dir().join(format!("og-facts-keep-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("S_genome_facts.json");
        std::fs::write(&path, b"{}\n").unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o400)).unwrap();
        write_atomic(&path, b"{\"a\":1}\n").unwrap();
        let mode = std::fs::metadata(&path).unwrap().permissions().mode();
        let body = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(body, "{\"a\":1}\n");
        assert_eq!(mode & 0o777, 0o400, "{mode:o}");
    }
}
