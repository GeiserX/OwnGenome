//! `inputs[]`: where the files the run started from are, as absolute paths
//! on the machine that ran OwnGenome. Pointers only: a size when the file can
//! be read, never a hash or any content.
//!
//! The source is the samplesheet of the run (`run-all.sh` writes
//! `nextflow/samplesheet.csv`), so the list names what the run read, never a
//! file that only lies in the folder. A chip run also names the raw vendor
//! file `chip-to-vcf.sh` made its VCF from.

use std::path::{Path, PathBuf};

use pycompat::json::Value;

use super::{obj, put, s};

/// OwnHealth's schema: at most 64 inputs, each path at most 1024 characters.
const MAX: usize = 64;
const PATH_MAX: usize = 1024;

/// The samplesheet's columns that name an input, in the order of the list.
const COLUMNS: [(&str, &str); 6] = [
    ("fastq_1", "fastq"),
    ("fastq_2", "fastq"),
    ("bam", "bam"),
    ("cram", "cram"),
    ("vcf", "vcf"),
    ("gvcf", "gvcf"),
];

/// Where the run's inputs are looked up.
pub struct Source {
    /// The sample folder's absolute path on the machine that ran OwnGenome.
    /// It differs from the folder `og facts` reads when og runs in a
    /// container.
    pub host_dir: PathBuf,
    /// The samplesheet; `None` is the sample folder's own, when it has one.
    pub samplesheet: Option<PathBuf>,
}

/// `path` (on the host) as this process sees it, or `None` when it cannot:
/// a container mounts only the folder that holds the sample folders.
fn here(path: &Path, dir: &Path, host_dir: &Path) -> Option<PathBuf> {
    if std::path::absolute(dir).is_ok_and(|d| d == host_dir) {
        return Some(path.to_owned());
    }
    if let Ok(rest) = path.strip_prefix(host_dir) {
        return Some(dir.join(rest));
    }
    let rest = path.strip_prefix(host_dir.parent()?).ok()?;
    Some(dir.parent()?.join(rest))
}

/// The `(kind, path)` of each input column of `sample`'s rows. The columns
/// are read by name and split on commas alone, as `main.nf` reads them.
fn rows(sheet: &str, sample: &str) -> Vec<(&'static str, String)> {
    let mut lines = sheet.trim_start_matches('\u{feff}').lines();
    let header: Vec<&str> = lines
        .next()
        .unwrap_or_default()
        .split(',')
        .map(str::trim)
        .collect();
    let column = |name: &str| header.iter().position(|h| *h == name);
    let Some(id) = column("sample") else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for line in lines {
        let cells: Vec<&str> = line.split(',').map(str::trim).collect();
        if cells.get(id) != Some(&sample) {
            continue;
        }
        for (name, kind) in COLUMNS {
            if let Some(path) = column(name).and_then(|i| cells.get(i))
                && !path.is_empty()
            {
                out.push((kind, (*path).to_owned()));
            }
        }
    }
    out
}

/// The vendor's raw file in the sample folder that `chip-to-vcf.sh` recorded
/// in the VCF (`converted`), or why none is named. Only the two names the
/// script reads are taken: the header of a VCF is not trusted with a path. The
/// record has no folder, so a file that is not in this one is not named: the
/// VCF can come from another folder.
fn chip_raw(sample: &str, dir: &Path, converted: Option<&str>) -> Result<String, String> {
    let Some(record) = converted else {
        return Err(
            "inputs: the chip VCF does not say which raw file it was made from, so none is named; chip-to-vcf.sh records it in a new conversion"
                .to_owned(),
        );
    };
    let raw = record.split_once(' ').map_or("", |(_, raw)| raw);
    if raw != "raw/MyHeritage_raw_dna_data.csv" && raw != format!("raw/{sample}_raw.txt") {
        Err(format!(
            "inputs: the chip VCF was made from {raw:?}, which is not a raw file of {sample}; it is not named"
        ))
    } else if !dir.join(raw).is_file() {
        Err(format!(
            "inputs: the chip VCF was made from {raw}, which is not in this sample folder; it is not named"
        ))
    } else {
        Ok(raw.to_owned())
    }
}

/// The run's inputs, and a line for each one the list cannot name.
pub(super) fn inputs(
    sample: &str,
    dir: &Path,
    source: &Source,
    chip: bool,
    converted: Option<&str>,
) -> Result<(Vec<Value>, Vec<String>), String> {
    let (own, given) = (dir.join("nextflow/samplesheet.csv"), &source.samplesheet);
    let sheet = given.as_ref().unwrap_or(&own);
    let mut warnings = Vec::new();
    let mut named = Vec::new();
    if given.is_some() || sheet.is_file() {
        match std::fs::read_to_string(sheet) {
            Ok(text) => {
                named = rows(&text, sample);
                if named.is_empty() {
                    warnings.push(format!(
                        "inputs: {} names no input of {sample}",
                        sheet.display()
                    ));
                }
            }
            Err(e) if given.is_some() => return Err(format!("{}: {e}", sheet.display())),
            // The list is optional: the folder's own sheet, unreadable or not
            // UTF-8, must not cost the person the findings.
            Err(e) => warnings.push(format!("inputs: {}: {e}", sheet.display())),
        }
    }
    if chip {
        match chip_raw(sample, dir, converted) {
            Ok(rel) => match source.host_dir.join(rel).into_os_string().into_string() {
                Ok(path) => named.push(("chip_raw", path)),
                Err(_) => warnings.push("inputs: the chip file's path is not UTF-8".to_owned()),
            },
            Err(w) => warnings.push(w),
        }
    }
    let mut out: Vec<Value> = Vec::new();
    let mut seen: Vec<(&str, String)> = Vec::new();
    for (kind, path) in named {
        let why = if !Path::new(&path).is_absolute() {
            "not an absolute path"
        } else if path.chars().count() > PATH_MAX {
            "longer than OwnHealth's 1024 characters"
        } else if path.chars().any(char::is_control) {
            "it holds a control character"
        } else if out.len() == MAX {
            "OwnHealth holds at most 64 inputs"
        } else {
            if seen.contains(&(kind, path.clone())) {
                continue;
            }
            let mut input = obj([("kind", s(kind)), ("path", s(&path))]);
            // A file moved or deleted since the run, or one the container
            // does not see, is still named: only its size is left out.
            if let Some(m) = here(Path::new(&path), dir, &source.host_dir)
                .and_then(|p| std::fs::metadata(p).ok())
                .filter(std::fs::Metadata::is_file)
            {
                put(&mut input, "bytes", Value::Int(i128::from(m.len())));
            }
            out.push(input);
            seen.push((kind, path));
            continue;
        };
        warnings.push(format!("inputs: {kind} {path:?} left out, {why}"));
    }
    Ok((out, warnings))
}
