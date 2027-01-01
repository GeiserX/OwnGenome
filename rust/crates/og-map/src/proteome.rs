//! Prepare local AlphaFold DB reference traces from the extracted human bulk
//! archive. Match the full sequence of each versioned Ensembl peptide. A gene
//! name, a canonical flag or a match at just one residue cannot establish this.
mod secondary;

use std::collections::{HashMap, HashSet};
use std::fmt::Write;
use std::fs;
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

fn invalid(reason: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

fn protein_id(id: &str) -> bool {
    id.strip_prefix("ENSP")
        .and_then(|s| s.split_once('.'))
        .is_some_and(|(n, v)| {
            n.len() == 11
                && !v.is_empty()
                && v.len() <= 5
                && n.bytes().chain(v.bytes()).all(|b| b.is_ascii_digit())
        })
}

struct Peptide {
    id: String,
    transcript: Option<String>,
}

fn peptides(path: &Path) -> io::Result<HashMap<String, Vec<Peptide>>> {
    let mut lookup: HashMap<String, Vec<Peptide>> = HashMap::new();
    let mut seen = HashSet::new();
    let mut current = String::new();
    let mut transcript = None;
    let mut seq = String::new();
    for line in og_io::open(path)?
        .lines()
        .chain(std::iter::once(Ok(">".into())))
    {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            if protein_id(&current) && !seq.is_empty() {
                if !seen.insert(current.clone()) {
                    return Err(invalid("duplicate versioned protein in peptide FASTA"));
                }
                lookup
                    .entry(std::mem::take(&mut seq))
                    .or_default()
                    .push(Peptide {
                        id: current,
                        transcript: transcript.take(),
                    });
            }
            current = header.split_whitespace().next().unwrap_or("").to_owned();
            let mut names = header
                .split_whitespace()
                .filter_map(|v| v.strip_prefix("transcript:"));
            transcript = names
                .next()
                .filter(|value| {
                    names.next().is_none()
                        && value
                            .strip_prefix("ENST")
                            .is_some_and(|id| protein_id(&format!("ENSP{id}")))
                })
                .map(str::to_owned);
            seq.clear();
        } else {
            seq.push_str(line.trim());
        }
    }
    if lookup.is_empty() {
        return Err(invalid(
            "expected an Ensembl peptide FASTA with versioned ENSP identifiers",
        ));
    }
    Ok(lookup)
}

fn amino(name: &str) -> Option<char> {
    Some(match name {
        "ALA" => 'A',
        "CYS" => 'C',
        "ASP" => 'D',
        "GLU" => 'E',
        "PHE" => 'F',
        "GLY" => 'G',
        "HIS" => 'H',
        "ILE" => 'I',
        "LYS" => 'K',
        "LEU" => 'L',
        "MET" => 'M',
        "ASN" => 'N',
        "PRO" => 'P',
        "GLN" => 'Q',
        "ARG" => 'R',
        "SER" => 'S',
        "THR" => 'T',
        "VAL" => 'V',
        "TRP" => 'W',
        "TYR" => 'Y',
        _ => return None,
    })
}

struct Trace {
    sequence: String,
    points: String,
    coords: Vec<[f64; 3]>,
}

// PDB fixed columns. Refuse chain changes, insertions, alternate locations,
// numbering gaps and invalid confidence. Missing geometry must not shift a site.
fn trace(path: &Path, coordinates: bool) -> io::Result<Option<Trace>> {
    read_trace(path, coordinates)
        .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))
}

fn read_trace(path: &Path, coordinates: bool) -> io::Result<Option<Trace>> {
    let mut sequence = String::new();
    let mut points = String::new();
    let mut coords = Vec::new();
    for line in og_io::open(path)?.lines() {
        let line = line?;
        if !line.starts_with("ATOM  ") {
            continue;
        }
        if !line.is_ascii() || line.len() < 66 {
            return Ok(None);
        }
        if line[12..16].trim() != "CA" {
            continue;
        }
        if &line[16..17] != " "
            || &line[21..22] != "A"
            || &line[26..27] != " "
            || line[22..26].trim().parse::<usize>().ok() != Some(sequence.len() + 1)
        {
            return Ok(None);
        }
        let Some(aa) = amino(&line[17..20]) else {
            return Ok(None);
        };
        let [Some(x), Some(y), Some(z), Some(confidence)] =
            [30..38, 38..46, 46..54, 60..66].map(|range| {
                line[range]
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite())
            })
        else {
            return Ok(None);
        };
        if !(0.0..=100.0).contains(&confidence) || [x, y, z].iter().any(|v| v.abs() > 10000.) {
            return Ok(None);
        }
        sequence.push(aa);
        if !coordinates {
            continue;
        }
        coords.push([x, y, z]);
        if !points.is_empty() {
            points.push(',');
        }
        write!(points, "[{x},{y},{z},{confidence}]").expect("String write");
    }
    Ok((!sequence.is_empty()).then_some(Trace {
        sequence,
        points,
        coords,
    }))
}

struct Model {
    accession: String,
    path: PathBuf,
}

/// Write only complete, unique matches into a fresh directory. Install the
/// directory as a unit after success. An error never updates a previous cache.
pub fn prepare(models: &Path, fasta: &Path, output: &Path) -> io::Result<usize> {
    if output.try_exists()? {
        return Err(invalid("choose a new output directory"));
    }
    let mut wanted = peptides(fasta)?;
    let mut unique: HashMap<String, Option<Model>> = HashMap::new();
    let mut fragments = HashSet::new();
    for entry in fs::read_dir(models)? {
        let entry = entry?;
        if !entry.file_type()?.is_file() {
            continue;
        }
        let name = entry.file_name();
        let Some(name) = name.to_str() else { continue };
        let pdb = name.strip_suffix(".gz").unwrap_or(name);
        let Some((accession, fragment)) = pdb
            .strip_prefix("AF-")
            .and_then(|s| s.strip_suffix("-model_v6.pdb"))
            .and_then(|s| s.split_once("-F"))
        else {
            continue;
        };
        if !matches!(accession.len(), 6 | 10)
            || !accession
                .bytes()
                .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit())
        {
            continue;
        }
        if fragment != "1" {
            fragments.insert(accession.to_owned());
            continue;
        }
        let Some(model) = trace(&entry.path(), false)? else {
            continue;
        };
        if !wanted.contains_key(&model.sequence) {
            continue;
        }
        unique
            .entry(model.sequence)
            .and_modify(|v| {
                if v.as_ref().is_some_and(|prev| prev.accession != accession) {
                    *v = None;
                }
            })
            .or_insert_with(|| {
                Some(Model {
                    accession: accession.to_owned(),
                    path: entry.path(),
                })
            });
    }
    let tmp = output.with_file_name(format!(".proteome-{}.tmp", std::process::id()));
    fs::create_dir(&tmp)?;
    let publish = || -> io::Result<usize> {
        let mut count = 0;
        for (sequence, model) in unique {
            let Some(model) = model.filter(|m| !fragments.contains(&m.accession)) else {
                continue;
            };
            let trace = trace(&model.path, true)?
                .filter(|t| t.sequence == sequence)
                .ok_or_else(|| invalid("reference changed while preparing traces"))?;
            let secondary = secondary::read(&model.path, &model.accession, &trace)
                .map(|s| format!(r#","secondary":"{s}""#))
                .unwrap_or_default();
            for Peptide {
                id: protein,
                transcript,
            } in wanted.remove(&sequence).unwrap_or_default()
            {
                let transcript = transcript
                    .map(|t| format!(r#","transcript":"{t}""#))
                    .unwrap_or_default();
                // Every interpolated identifier has an ASCII allowlist. Points
                // contain only finite numbers and the sequence only amino acids.
                let doc = format!(
                    r#"{{"v":1,"source":"AlphaFold DB","license":"CC BY 4.0","release":6,"accession":"{}","protein":"{protein}","sequence":"{sequence}","points":[{}]{transcript}{secondary}}}"#,
                    model.accession, trace.points
                );
                og_io::write_atomic(tmp.join(format!("{protein}.json")), doc.as_bytes())?;
                count += 1;
            }
        }
        if count == 0 {
            return Err(invalid("no unique full-length matches in the v6 models"));
        }
        if output.try_exists()? {
            return Err(invalid("destination already exists"));
        }
        fs::rename(&tmp, output)?;
        Ok(count)
    };
    let result = publish();
    if result.is_err() {
        let _ = fs::remove_dir_all(&tmp);
    }
    result
}
