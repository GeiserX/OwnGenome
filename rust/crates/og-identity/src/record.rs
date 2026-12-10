//! Each sample's private record:
//! `GENOME_DIR/.owngenome-identity/<sample>/binding.json`, with the somalier
//! sketches next to it. The record holds labels, roles, sizes and header
//! digests, never a genotype. The folder is created mode 0700 and sits
//! outside every sample folder, so no report, og-live, facts or export
//! reads it.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};

use crate::IdentityError;
use crate::label::Others;

/// The private folder under a genome folder.
pub const PRIVATE_DIR: &str = ".owngenome-identity";
const SCHEMA: &str = "owngenome-identity-v1";

/// A label this sample's inputs used.
#[derive(Debug, Clone, PartialEq)]
pub struct Alias {
    pub label: String,
    pub role: String,
    /// Another sample carries the same label; genotypes showed two people.
    pub shared: bool,
    pub run: String,
}

/// One bound primary input.
#[derive(Debug, Clone, PartialEq)]
pub struct Input {
    pub role: String,
    /// What its sketch knows of hom-ref sites (`genotype::Kind`).
    pub kind: String,
    pub path: String,
    pub size: u64,
    pub header_sha256: String,
    pub label: Option<String>,
    /// `anchor`, `anchor-unchecked` (no sketch: no sites file), `same`,
    /// `known` (the label alone settled it), `not-checked` (no comparison
    /// could run: no sites file) or `unverified-override`.
    pub verdict: String,
    /// The sketch's file name in the record's folder, when one was made.
    pub sketch: Option<String>,
    pub run: String,
}

/// The record of one declared sample.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Binding {
    pub declared: String,
    pub aliases: Vec<Alias>,
    /// The index in `inputs` of the input that first established the person.
    pub anchor: Option<usize>,
    pub inputs: Vec<Input>,
}

/// A file's stamp: its size and the sha256 of its header text. A step that
/// reads a bound input again compares these and binds a changed file again.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Stamp {
    pub size: u64,
    pub header_sha256: String,
}

impl Stamp {
    pub fn of(path: &Path, header: &[u8]) -> Result<Stamp, IdentityError> {
        let size = fs::metadata(path)
            .map_err(|e| IdentityError::Io(format!("cannot read {}: {e}", path.display())))?
            .len();
        Ok(Stamp {
            size,
            header_sha256: sha256_hex(header),
        })
    }
}

pub fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// The record folder of `sample`.
pub fn dir(genome_dir: &Path, sample: &str) -> PathBuf {
    genome_dir.join(PRIVATE_DIR).join(sample)
}

impl Binding {
    pub fn new(declared: &str) -> Binding {
        Binding {
            declared: declared.to_owned(),
            ..Binding::default()
        }
    }

    /// The record of `sample`, or a new empty one.
    pub fn load(genome_dir: &Path, sample: &str) -> Result<Binding, IdentityError> {
        let path = dir(genome_dir, sample).join("binding.json");
        match fs::read_to_string(&path) {
            Ok(text) => Binding::from_json(&text, sample)
                .map_err(|e| IdentityError::Io(format!("{}: {e}", path.display()))),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Binding::new(sample)),
            Err(e) => Err(IdentityError::Io(format!(
                "cannot read {}: {e}",
                path.display()
            ))),
        }
    }

    /// Writes the record atomically, creating its private folder.
    pub fn save(&self, genome_dir: &Path) -> Result<(), IdentityError> {
        let d = dir(genome_dir, &self.declared);
        make_private_dir(&genome_dir.join(PRIVATE_DIR))?;
        make_private_dir(&d)?;
        let mut body = serde_json::to_string_pretty(&self.to_json())
            .map_err(|e| IdentityError::Io(e.to_string()))?;
        body.push('\n');
        og_io::write_atomic(d.join("binding.json"), body.as_bytes())
            .map_err(|e| IdentityError::Io(format!("cannot write the identity record: {e}")))
    }

    /// Every label of this sample's own inputs.
    pub fn alias_labels(&self) -> BTreeSet<String> {
        self.aliases.iter().map(|a| a.label.clone()).collect()
    }

    /// The input already bound with this stamp and role, if any.
    pub fn bound(&self, role: &str, stamp: &Stamp) -> Option<usize> {
        self.inputs.iter().position(|i| {
            i.role == role && i.size == stamp.size && i.header_sha256 == stamp.header_sha256
        })
    }

    pub fn anchor_input(&self) -> Option<&Input> {
        self.anchor.and_then(|i| self.inputs.get(i))
    }

    pub fn add_alias(&mut self, label: &str, role: &str, shared: bool, run: &str) {
        if let Some(a) = self.aliases.iter_mut().find(|a| a.label == label) {
            a.shared |= shared;
            return;
        }
        self.aliases.push(Alias {
            label: label.to_owned(),
            role: role.to_owned(),
            shared,
            run: run.to_owned(),
        });
    }

    pub fn to_json(&self) -> Value {
        json!({
            "schema": SCHEMA,
            "declared": self.declared,
            "aliases": self.aliases.iter().map(|a| json!({
                "label": a.label, "role": a.role, "shared": a.shared, "run": a.run,
            })).collect::<Vec<_>>(),
            "anchor": self.anchor,
            "inputs": self.inputs.iter().map(|i| json!({
                "role": i.role, "kind": i.kind, "path": i.path, "size": i.size,
                "header_sha256": i.header_sha256, "label": i.label,
                "verdict": i.verdict, "sketch": i.sketch, "run": i.run,
            })).collect::<Vec<_>>(),
        })
    }

    pub fn from_json(text: &str, sample: &str) -> Result<Binding, String> {
        let v: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
        let o = v.as_object().ok_or("not a JSON object")?;
        if o.get("schema").and_then(Value::as_str) != Some(SCHEMA) {
            return Err(format!("not an {SCHEMA} record"));
        }
        let declared = text_of(o, "declared")?;
        if declared != sample {
            return Err(format!("the record is for '{declared}', not '{sample}'"));
        }
        let list = |k: &str| -> Result<Vec<Map<String, Value>>, String> {
            o.get(k)
                .and_then(Value::as_array)
                .ok_or(format!("no '{k}' list"))?
                .iter()
                .map(|x| {
                    x.as_object()
                        .cloned()
                        .ok_or(format!("a '{k}' entry is not an object"))
                })
                .collect()
        };
        let aliases = list("aliases")?
            .iter()
            .map(|a| {
                Ok(Alias {
                    label: text_of(a, "label")?,
                    role: text_of(a, "role")?,
                    shared: a.get("shared").and_then(Value::as_bool).unwrap_or(false),
                    run: text_of(a, "run").unwrap_or_default(),
                })
            })
            .collect::<Result<_, String>>()?;
        let inputs: Vec<Input> = list("inputs")?
            .iter()
            .map(|i| {
                Ok(Input {
                    role: text_of(i, "role")?,
                    kind: text_of(i, "kind")?,
                    path: text_of(i, "path")?,
                    size: i
                        .get("size")
                        .and_then(Value::as_u64)
                        .ok_or("an input has no size")?,
                    header_sha256: text_of(i, "header_sha256")?,
                    label: i.get("label").and_then(Value::as_str).map(str::to_owned),
                    verdict: text_of(i, "verdict")?,
                    sketch: i.get("sketch").and_then(Value::as_str).map(str::to_owned),
                    run: text_of(i, "run").unwrap_or_default(),
                })
            })
            .collect::<Result<_, String>>()?;
        let anchor = match o.get("anchor") {
            None | Some(Value::Null) => None,
            Some(a) => {
                let i = a.as_u64().ok_or("the anchor is not an index")? as usize;
                if i >= inputs.len() {
                    return Err("the anchor names no input".into());
                }
                Some(i)
            }
        };
        Ok(Binding {
            declared,
            aliases,
            anchor,
            inputs,
        })
    }
}

fn text_of(o: &Map<String, Value>, k: &str) -> Result<String, String> {
    o.get(k)
        .and_then(Value::as_str)
        .map(str::to_owned)
        .ok_or(format!("no '{k}'"))
}

fn make_private_dir(d: &Path) -> Result<(), IdentityError> {
    if d.is_dir() {
        return Ok(());
    }
    let mut b = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        b.mode(0o700);
    }
    match b.create(d) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => Ok(()),
        Err(e) => Err(IdentityError::Io(format!(
            "cannot create {}: {e}",
            d.display()
        ))),
    }
}

/// Every other sample a label could belong to:
/// - the records under the private folder, with their aliases;
/// - the sample folders of the genome folder (a folder with `vcf/` or
///   `aligned/`);
/// - the roster of this run: one sample per line, first column, `#` lines
///   and a `sample` header skipped. Only these are refused outright on a
///   label collision; the others go to the genotype rule.
pub fn others(
    genome_dir: &Path,
    sample: &str,
    roster: Option<&str>,
) -> Result<Others, IdentityError> {
    let mut out = Others::default();
    let private = genome_dir.join(PRIVATE_DIR);
    if let Ok(rd) = fs::read_dir(&private) {
        for e in rd.flatten() {
            let name = e.file_name().to_string_lossy().into_owned();
            if name == sample || name.starts_with('.') || !e.path().join("binding.json").is_file() {
                continue;
            }
            let b = Binding::load(genome_dir, &name)?;
            out.add_declared(&b.declared);
            for a in &b.aliases {
                out.add_alias(&b.declared, &a.label);
            }
        }
    }
    if let Ok(rd) = fs::read_dir(genome_dir) {
        for e in rd.flatten() {
            let name = e.file_name().to_string_lossy().into_owned();
            let p = e.path();
            if name == sample || name.starts_with('.') || !p.is_dir() {
                continue;
            }
            if p.join("vcf").is_dir() || p.join("aligned").is_dir() {
                out.add_declared(&name);
            }
        }
    }
    for line in roster.unwrap_or_default().lines() {
        let first = line.split('\t').next().unwrap_or("").trim();
        if first.is_empty() || first.starts_with('#') || first == "sample" || first == sample {
            continue;
        }
        out.add_roster(first);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(tag: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("og-identity-record-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn a_record_round_trips_and_its_folder_is_private() {
        let g = tmp("round");
        let mut b = Binding::new("B");
        b.add_alias("KIT1", "vcf", false, "r1");
        b.inputs.push(Input {
            role: "vcf".into(),
            kind: "wgs-vcf".into(),
            path: "/x/b.vcf.gz".into(),
            size: 42,
            header_sha256: sha256_hex(b"#CHROM"),
            label: Some("KIT1".into()),
            verdict: "anchor".into(),
            sketch: None,
            run: "r1".into(),
        });
        b.anchor = Some(0);
        b.save(&g).unwrap();
        assert_eq!(Binding::load(&g, "B").unwrap(), b);
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let mode = fs::metadata(g.join(PRIVATE_DIR))
                .unwrap()
                .permissions()
                .mode();
            assert_eq!(
                mode & 0o077,
                0,
                "the private folder is open to others: {mode:o}"
            );
        }
        // The record holds no genotype: only these keys.
        let text = fs::read_to_string(dir(&g, "B").join("binding.json")).unwrap();
        assert!(!text.contains("GT") && !text.contains("0/1"), "{text}");
        assert!(Binding::load(&g, "A").unwrap().inputs.is_empty());
        let _ = fs::remove_dir_all(&g);
    }

    #[test]
    fn a_record_for_another_sample_is_refused() {
        let g = tmp("other");
        Binding::new("A").save(&g).unwrap();
        fs::rename(dir(&g, "A"), dir(&g, "B")).unwrap();
        assert!(Binding::load(&g, "B").is_err());
        let _ = fs::remove_dir_all(&g);
    }

    #[test]
    fn others_come_from_records_folders_and_the_roster() {
        let g = tmp("others");
        let mut a = Binding::new("A");
        a.add_alias("sample1", "vcf", false, "r1");
        a.save(&g).unwrap();
        fs::create_dir_all(g.join("C/vcf")).unwrap();
        fs::create_dir_all(g.join("reference")).unwrap();
        fs::create_dir_all(g.join("B/aligned")).unwrap();
        let o = others(
            &g,
            "B",
            Some("sample\tvcf\nD\t/x/d.vcf.gz\nB\t/x/b.vcf.gz\n"),
        )
        .unwrap();
        let names: Vec<&str> = o.samples.keys().map(String::as_str).collect();
        assert_eq!(names, ["A", "C", "D"]);
        assert!(o.samples["A"].contains("sample1"));
        assert_eq!(
            o.roster.iter().map(String::as_str).collect::<Vec<_>>(),
            ["D"]
        );
        let _ = fs::remove_dir_all(&g);
    }
}
