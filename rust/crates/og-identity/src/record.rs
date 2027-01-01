//! Each sample's private record:
//! `GENOME_DIR/.owngenome-identity/<sample>/binding.json`, with the somalier
//! sketches next to it. The record holds labels, roles, sizes, header and
//! content digests and the sites panel each sketch was made on, never a
//! genotype. The folder is created mode 0700 and sits
//! outside every sample folder, so no report, og-live, facts or export
//! reads it.

use std::collections::BTreeSet;
use std::fs;
use std::io::{BufRead, Read};
use std::path::{Path, PathBuf};

use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};

use crate::evidence::{self, Labels};
use crate::label::Others;
use crate::pair::Caveat;
use crate::{At, IdentityError, Refusal};

/// The private folder under a genome folder.
pub const PRIVATE_DIR: &str = ".owngenome-identity";
const SCHEMA: &str = "owngenome-identity-v1";

/// A label this sample's inputs used.
#[derive(Debug, Clone, PartialEq)]
pub struct Alias {
    pub label: String,
    pub role: String,
    pub run: String,
}

/// How a pairing with another sample that holds one of this sample's labels
/// was settled. Only a decision that needs no rerun is kept (two people by a
/// comparison that ran, or two chips); a pairing kept without sites or under
/// the override settles nothing. It stands only while its key
/// ([`evidence::key`]) is the current one: the same input of this sample,
/// the same anchor of the other, the same sites panel and method.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Settled {
    /// The other sample.
    pub with: String,
    /// `different` or `chips`.
    pub how: String,
    /// The digest of the sites panel it was settled on; `None` for chips.
    pub panel: Option<String>,
    pub key: String,
}

/// The inputs one attempt (one `identity_row`, one Nextflow task) bound or
/// reused: their content sha256. [`evidence::current`] reads it.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Attempt {
    pub id: String,
    pub inputs: BTreeSet<String>,
}

/// A pairing a bind kept as not checked ([`crate::pair::Caveat`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unchecked {
    /// The other sample; `None` for the sample's own first input.
    pub with: Option<String>,
    pub caveat: Caveat,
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
    /// The sha256 of the whole file: the genotypes are in its records, not
    /// its header.
    pub content_sha256: String,
    pub label: Option<String>,
    /// `anchor`, `anchor-unchecked` (no sketch: no sites file), `same`,
    /// `not-checked` (a comparison could not run: no sites file, or an
    /// anchor with no sketch) or `unverified-override`. A label alone never
    /// settles an input.
    pub verdict: String,
    /// The sketch's file name in the record's folder, when one was made.
    pub sketch: Option<String>,
    /// The digest of the sites panel ([`panel_digest`]) the run that bound
    /// it had, if any.
    pub panel: Option<String>,
    /// Its [`evidence::fingerprint`] when it was bound.
    pub evidence: Option<String>,
    /// The [`evidence::key`] its verdict was decided on. A verdict is
    /// reused only while the key is the current one.
    pub key: Option<String>,
    /// The pairings it was kept with unchecked, so a reuse of the verdict
    /// says so again.
    pub unchecked: Vec<Unchecked>,
    pub run: String,
}

/// The record of one declared sample.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Binding {
    pub declared: String,
    pub aliases: Vec<Alias>,
    /// Each pairing with another sample that was settled.
    pub settled: Vec<Settled>,
    /// The index in `inputs` of the input that first established the person.
    pub anchor: Option<usize>,
    pub inputs: Vec<Input>,
    /// The latest attempt, if the caller names its attempts.
    pub attempt: Option<Attempt>,
}

/// A file's stamp: its size, the sha256 of its header text and the sha256
/// of the whole file. A bound input is reused only when all three match: a
/// file with the same header and size but other genotypes is bound again.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Stamp {
    pub size: u64,
    pub header_sha256: String,
    pub content_sha256: String,
}

impl Stamp {
    pub fn of(path: &Path, header: &[u8]) -> Result<Stamp, IdentityError> {
        let fail = |e: std::io::Error| {
            IdentityError::Failed(Refusal::new("cannot read the file").cause(&e))
        };
        let mut f = fs::File::open(path).map_err(fail)?;
        let mut h = Sha256::new();
        let mut buf = vec![0u8; 1 << 20];
        let mut size = 0u64;
        loop {
            let n = f.read(&mut buf).map_err(fail)?;
            if n == 0 {
                break;
            }
            size += n as u64;
            h.update(&buf[..n]);
        }
        Ok(Stamp {
            size,
            header_sha256: sha256_hex(header),
            content_sha256: hex(&h.finalize()),
        })
    }
}

/// The sha256 of a file's bytes, read in pieces (a reference FASTA is
/// gigabytes).
pub fn file_sha256(path: &Path) -> Result<String, IdentityError> {
    Ok(Stamp::of(path, b"")?.content_sha256)
}

/// The name a somalier sketch stores: somalier 0.3.7 writes a version
/// byte, the name's length as one byte, then the name (`common.nim`
/// `write_counts`). `relate` writes it into the pairs table's `sample_a`
/// and `sample_b`.
pub fn sketch_id(path: &Path) -> Result<String, IdentityError> {
    let bad = || IdentityError::Failed(Refusal::new("a somalier sketch could not be read"));
    let mut f = fs::File::open(path).map_err(|_| bad())?;
    let mut head = [0u8; 2];
    f.read_exact(&mut head).map_err(|_| bad())?;
    let mut name = vec![0u8; usize::from(head[1])];
    f.read_exact(&mut name).map_err(|_| bad())?;
    String::from_utf8(name).map_err(|_| bad())
}

pub fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

pub(crate) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// The sites of a somalier sites file in the order somalier keeps them:
/// `readSites` (`common.nim`, v0.3.7) sorts them by contig name exactly as
/// written, then by position, and a stable sort keeps file order among
/// equal loci. Each is `(CHROM, POS, REF, ALT)`. With `strip`, a leading
/// `chr` is dropped after the sort, so the order stays somalier's: a file
/// naming `chr1` and `2` keeps `2` first, as somalier does.
fn sites(path: &Path, strip: bool) -> Result<Vec<(String, u64, String, String)>, IdentityError> {
    // The sites file is named by what it is: its path may sit in a
    // sample's folder.
    let fail = |e: std::io::Error| {
        IdentityError::Failed(Refusal::new("cannot read the somalier sites file").cause(&e))
    };
    let short = || {
        IdentityError::Failed(Refusal::new(
            "the somalier sites file has a short or malformed line",
        ))
    };
    let r = og_io::open(path).map_err(fail)?;
    let mut out = Vec::new();
    for line in r.lines() {
        let line = line.map_err(fail)?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.trim().split('\t').collect();
        let (Some(chrom), Some(pos), Some(re), Some(alt)) =
            (f.first(), f.get(1), f.get(3), f.get(4))
        else {
            return Err(short());
        };
        let pos: u64 = pos.parse().map_err(|_| short())?;
        out.push((
            (*chrom).to_owned(),
            pos,
            (*re).to_owned(),
            (*alt).to_owned(),
        ));
    }
    out.sort_by(|a, b| (&a.0, a.1).cmp(&(&b.0, b.1)));
    if strip {
        for s in &mut out {
            if let Some(rest) = s.0.strip_prefix("chr") {
                s.0 = rest.to_owned();
            }
        }
    }
    Ok(out)
}

/// The sites of a sites file in the order somalier keeps them, each
/// contig named as written: the order of a sketch's counts
/// ([`crate::exact`]).
pub fn sites_in_order(path: &Path) -> Result<Vec<(String, u64, String, String)>, IdentityError> {
    sites(path, false)
}

fn digest_sites(tag: &str, sites: &[(String, u64, String, String)]) -> String {
    let mut h = Sha256::new();
    h.update(format!("{tag}\n").as_bytes());
    for (chrom, pos, re, alt) in sites {
        h.update(format!("{chrom}\t{pos}\t{re}\t{alt}\n").as_bytes());
    }
    hex(&h.finalize())
}

/// The layout of a somalier sites panel: the sha256 of its sites in the
/// order somalier keeps them (`sites`, sorted on the names as written),
/// each as `CHROM POS REF ALT` with a leading `chr` then dropped. A sketch
/// holds one count per site in this order, so two sketches compare only
/// when their layouts match. Recompressing the file, its header lines, the
/// order of its lines, or naming every contig `1` rather than `chr1` do not
/// change it. Renaming some contigs only can move a site in somalier's
/// order, and then the layout changes too. It decides whether sketches
/// compare; what extraction reads is [`query_digest`].
pub fn panel_digest(path: &Path) -> Result<String, IdentityError> {
    Ok(digest_sites("og-identity-panel-v3", &sites(path, true)?))
}

/// What `somalier extract` queries with a sites file: the sha256 of its
/// sites in somalier's order, each with its contig name exactly as written.
/// somalier asks the input for `CHROM:POS` with the sites file's own name
/// (`get_variant`, `hileup`), so `chr1` and `1` read other records: two
/// files with one [`panel_digest`] can still read other genotypes. The
/// evidence fingerprint holds this, never the layout.
pub fn query_digest(path: &Path) -> Result<String, IdentityError> {
    Ok(ordered_query(&sites_in_order(path)?))
}

pub(crate) fn ordered_query(sites: &[(String, u64, String, String)]) -> String {
    digest_sites("og-identity-query-v1", sites)
}

/// Why `sample` is no sample name, if so. A record's folder is named after
/// its sample, so a name must be one visible path component: the characters
/// the samplesheet allows (`assets/schema_input.json`), with no leading `.`.
/// Every record is loaded and saved through this rule.
pub fn bad_name(sample: &str) -> Option<Refusal> {
    let why = if sample.is_empty() {
        "the sample name is empty; give the row a name"
    } else if sample.starts_with('.') {
        // The scans that find a sample's earlier record, other holders and
        // outputs skip a hidden folder, so a retry would lose its anchor.
        "the sample name starts with '.', which would hide the sample's identity record from the next run; start it with a letter or digit"
    } else if !sample
        .bytes()
        .all(|c| c.is_ascii_alphanumeric() || b"._-".contains(&c))
    {
        "the sample name has a character other than letters, digits, '.', '_' and '-', so it cannot name the sample's identity record; rename the sample"
    } else {
        return None;
    };
    Some(Refusal::new(why))
}

/// Refuses a name [`bad_name`] refuses, naming no row.
pub fn check_name(sample: &str) -> Result<(), IdentityError> {
    bad_name(sample).map_or(Ok(()), |r| Err(IdentityError::Failed(r)))
}

/// Refuses a roster row whose name [`bad_name`] refuses, naming the row.
pub fn check_roster(roster: &str) -> Result<(), IdentityError> {
    for name in evidence::roster(roster) {
        if let Some(r) = bad_name(&name) {
            let at = At::new(Some(roster), &name, None);
            return Err(IdentityError::Failed(r.at(&at)));
        }
    }
    Ok(())
}

/// The record folder of `sample`, whose name [`check_name`] accepted.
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
        check_name(sample)?;
        let path = dir(genome_dir, sample).join("binding.json");
        match fs::read_to_string(&path) {
            // The record's path carries the sample's name: never printed.
            Ok(text) => Binding::from_json(&text, sample)
                .map_err(|_| IdentityError::Failed(Refusal::new("an unreadable identity record"))),
            // Absent, unless a link to it lost its target.
            Err(e)
                if e.kind() == std::io::ErrorKind::NotFound
                    && matches!(lookup(&path), Ok(None)) =>
            {
                Ok(Binding::new(sample))
            }
            Err(e) => Err(IdentityError::Failed(
                Refusal::new("cannot read an identity record").cause(&e),
            )),
        }
    }

    /// Writes the record atomically, creating its private folder.
    pub fn save(&self, genome_dir: &Path) -> Result<(), IdentityError> {
        let d = make_dir(genome_dir, &self.declared)?;
        let mut body = serde_json::to_string_pretty(&self.to_json()).map_err(|_| {
            IdentityError::Failed(Refusal::new("cannot encode the identity record"))
        })?;
        body.push('\n');
        og_io::write_atomic(d.join("binding.json"), body.as_bytes()).map_err(|e| {
            IdentityError::Failed(Refusal::new("cannot write the identity record").cause(&e))
        })
    }

    /// Starts attempt `id`, unless it is the latest already: the inputs it
    /// binds or reuses become the sample's current ones. `None` (a caller
    /// that names no attempts): every input is current.
    pub fn begin(&mut self, id: Option<&str>) {
        match id {
            Some(id) if self.attempt.as_ref().is_some_and(|a| a.id == id) => {}
            Some(id) => {
                self.attempt = Some(Attempt {
                    id: id.to_owned(),
                    inputs: BTreeSet::new(),
                });
            }
            None => self.attempt = None,
        }
    }

    /// The input whose content sha256 is `content` was bound or reused in
    /// the latest attempt.
    pub fn in_attempt(&mut self, content: &str) {
        if let Some(a) = &mut self.attempt {
            a.inputs.insert(content.to_owned());
        }
    }

    /// The input already bound with this stamp and role, if any.
    pub fn bound(&self, role: &str, stamp: &Stamp) -> Option<usize> {
        self.inputs.iter().position(|i| {
            i.role == role
                && i.size == stamp.size
                && i.header_sha256 == stamp.header_sha256
                && i.content_sha256 == stamp.content_sha256
        })
    }

    /// Drops input `i`, whose decision is to be made again. Returns the
    /// file name of the sketch it kept, if it was the anchor.
    pub fn forget(&mut self, i: usize) -> Option<String> {
        let gone = self.inputs.remove(i);
        let was_anchor = self.anchor == Some(i);
        self.anchor = match self.anchor {
            Some(a) if a == i => None,
            Some(a) if a > i => Some(a - 1),
            a => a,
        };
        if was_anchor { gone.sketch } else { None }
    }

    pub fn anchor_input(&self) -> Option<&Input> {
        self.anchor.and_then(|i| self.inputs.get(i))
    }

    pub fn add_alias(&mut self, label: &str, role: &str, run: &str) {
        if self.aliases.iter().any(|a| a.label == label) {
            return;
        }
        self.aliases.push(Alias {
            label: label.to_owned(),
            role: role.to_owned(),
            run: run.to_owned(),
        });
    }

    /// Keeps how the pairing with `s.with` was settled, in place of an
    /// earlier settlement with that sample under the same key.
    pub fn settle(&mut self, s: Settled) {
        self.settled
            .retain(|x| !(x.with == s.with && x.key == s.key));
        self.settled.push(s);
    }

    /// The pairing with `holder` was settled under `key`: the current one.
    pub fn settled_with(&self, holder: &str, key: &str) -> bool {
        self.settled
            .iter()
            .any(|s| s.with == holder && s.key == key)
    }

    pub fn to_json(&self) -> Value {
        // An alias is current while a current input carries it. The inputs
        // say so; the flag is for a reader of the record.
        let held = evidence::labels(self).observed;
        json!({
            "schema": SCHEMA,
            "declared": self.declared,
            "aliases": self.aliases.iter().map(|a| json!({
                "label": a.label, "role": a.role, "run": a.run,
                "current": held.contains(&a.label),
            })).collect::<Vec<_>>(),
            "settled": self.settled.iter().map(|s| json!({
                "with": s.with, "how": s.how, "panel": s.panel, "key": s.key,
            })).collect::<Vec<_>>(),
            "anchor": self.anchor,
            "inputs": self.inputs.iter().map(|i| json!({
                "role": i.role, "kind": i.kind, "path": i.path, "size": i.size,
                "header_sha256": i.header_sha256, "content_sha256": i.content_sha256,
                "label": i.label, "verdict": i.verdict, "sketch": i.sketch,
                "panel": i.panel, "evidence": i.evidence, "key": i.key, "run": i.run,
                "unchecked": i.unchecked.iter().map(|u| json!({
                    "with": u.with,
                    "sites": match u.caveat {
                        Caveat::NoSites => None,
                        Caveat::Thin(n) => Some(n as i64),
                    },
                })).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "attempt": self.attempt.as_ref().map(|a| json!({
                "id": a.id, "inputs": a.inputs,
            })),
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
            return Err("the record is another sample's".to_owned());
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
                    run: text_of(a, "run").unwrap_or_default(),
                })
            })
            .collect::<Result<_, String>>()?;
        // A record from before keys were kept has no settlements to reuse.
        let settled = match o.get("settled") {
            None | Some(Value::Null) => Vec::new(),
            Some(_) => list("settled")?
                .iter()
                .map(|x| {
                    Ok(Settled {
                        with: text_of(x, "with")?,
                        how: text_of(x, "how")?,
                        panel: x.get("panel").and_then(Value::as_str).map(str::to_owned),
                        key: text_of(x, "key")?,
                    })
                })
                .collect::<Result<_, String>>()?,
        };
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
                    content_sha256: text_of(i, "content_sha256")?,
                    label: i.get("label").and_then(Value::as_str).map(str::to_owned),
                    verdict: text_of(i, "verdict")?,
                    sketch: i.get("sketch").and_then(Value::as_str).map(str::to_owned),
                    panel: i.get("panel").and_then(Value::as_str).map(str::to_owned),
                    evidence: i.get("evidence").and_then(Value::as_str).map(str::to_owned),
                    key: i.get("key").and_then(Value::as_str).map(str::to_owned),
                    unchecked: i
                        .get("unchecked")
                        .and_then(Value::as_array)
                        .into_iter()
                        .flatten()
                        .map(|u| Unchecked {
                            with: u.get("with").and_then(Value::as_str).map(str::to_owned),
                            caveat: u
                                .get("sites")
                                .and_then(Value::as_i64)
                                .map_or(Caveat::NoSites, |n| Caveat::Thin(n.into())),
                        })
                        .collect(),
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
        let attempt = match o.get("attempt") {
            None | Some(Value::Null) => None,
            Some(a) => {
                let a = a.as_object().ok_or("the attempt is not an object")?;
                Some(Attempt {
                    id: text_of(a, "id")?,
                    inputs: a
                        .get("inputs")
                        .and_then(Value::as_array)
                        .ok_or("the attempt has no inputs list")?
                        .iter()
                        .map(|v| {
                            v.as_str()
                                .map(str::to_owned)
                                .ok_or("an attempt input is not text")
                        })
                        .collect::<Result<_, _>>()?,
                })
            }
        };
        Ok(Binding {
            declared,
            aliases,
            settled,
            anchor,
            inputs,
            attempt,
        })
    }
}

fn text_of(o: &Map<String, Value>, k: &str) -> Result<String, String> {
    o.get(k)
        .and_then(Value::as_str)
        .map(str::to_owned)
        .ok_or(format!("no '{k}'"))
}

/// The record folder of `sample`, created private when it is missing.
pub(crate) fn make_dir(genome_dir: &Path, sample: &str) -> Result<PathBuf, IdentityError> {
    check_name(sample)?;
    let d = dir(genome_dir, sample);
    make_private_dir(&genome_dir.join(PRIVATE_DIR))?;
    make_private_dir(&d)?;
    Ok(d)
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
        // The folder's path carries the sample's name: never printed.
        Err(e) => Err(IdentityError::Failed(
            Refusal::new("cannot create the identity record's folder").cause(&e),
        )),
    }
}

/// What `path` is, links followed; `None` when it is not there: nothing has
/// the name, or a parent is no folder. A link, at `path` or above it, whose
/// target is gone is an error, as any other failure is: something has the
/// name, and og cannot read it.
fn lookup(path: &Path) -> std::io::Result<Option<fs::Metadata>> {
    use std::io::ErrorKind::{NotADirectory, NotFound};
    let gone = |e: &std::io::Error| matches!(e.kind(), NotFound | NotADirectory);
    let missing = match fs::metadata(path) {
        Ok(m) => return Ok(Some(m)),
        Err(e) if gone(&e) => e,
        Err(e) => return Err(e),
    };
    // Up to the first parent that is there.
    for p in path.ancestors().filter(|p| !p.as_os_str().is_empty()) {
        match fs::symlink_metadata(p) {
            Ok(m) if m.is_symlink() && fs::metadata(p).is_err() => return Err(missing),
            Ok(_) => break,
            Err(e) if gone(&e) => {}
            Err(e) => return Err(e),
        }
    }
    Ok(None)
}

/// A folder of the other samples that cannot be read: a holder og cannot
/// read is not a holder that is absent. Its path carries a sample's name:
/// never printed.
fn unread(e: std::io::Error) -> IdentityError {
    IdentityError::Failed(
        Refusal::new(
            "cannot read the folders of the other samples, so og cannot tell whose the file is",
        )
        .cause(&e),
    )
}

/// The entries of `dir` with their names, hidden ones left out; none when
/// `dir` is not there.
fn entries(dir: &Path) -> Result<Vec<(String, PathBuf)>, IdentityError> {
    let mut out = Vec::new();
    if lookup(dir).map_err(unread)?.is_none() {
        return Ok(out);
    }
    for e in fs::read_dir(dir).map_err(unread)? {
        let e = e.map_err(unread)?;
        let name = e.file_name().to_string_lossy().into_owned();
        if !name.starts_with('.') {
            out.push((name, e.path()));
        }
    }
    Ok(out)
}

/// Every other sample a label could belong to:
/// - the records under the private folder, with the labels they hold now
///   and those they have retired ([`evidence::labels`]);
/// - the sample folders of the genome folder (a folder with `vcf/` or
///   `aligned/`);
/// - the roster of this run ([`evidence::roster`]). Only these are refused
///   outright on a label collision; the others go to the genotype rule.
///
/// A folder that is not there holds no one. One that cannot be read, or a
/// link whose target is gone, is refused: a holder left out would pass a label as free.
pub fn others(
    genome_dir: &Path,
    sample: &str,
    roster: Option<&str>,
) -> Result<Others, IdentityError> {
    let mut out = Others::default();
    for (name, path) in entries(&genome_dir.join(PRIVATE_DIR))? {
        if name != sample
            && lookup(&path.join("binding.json"))
                .map_err(unread)?
                .is_some()
        {
            out.add(evidence::labels(&Binding::load(genome_dir, &name)?));
        }
    }
    for (name, path) in entries(genome_dir)? {
        // A folder no sample can be named after (`lost+found`) is no
        // sample's.
        if name == sample || bad_name(&name).is_some() {
            continue;
        }
        for sub in ["vcf", "aligned"] {
            if lookup(&path.join(sub))
                .map_err(unread)?
                .is_some_and(|m| m.is_dir())
            {
                out.add(Labels::declared_only(&name));
            }
        }
    }
    let roster = roster.unwrap_or_default();
    check_roster(roster)?;
    for name in evidence::roster(roster) {
        if name != sample {
            out.add_roster(&name);
        }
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
        b.add_alias("KIT1", "vcf", "r1");
        b.inputs.push(Input {
            role: "vcf".into(),
            kind: "wgs-vcf".into(),
            path: "/x/b.vcf.gz".into(),
            size: 42,
            header_sha256: sha256_hex(b"#CHROM"),
            content_sha256: sha256_hex(b"#CHROM\n"),
            label: Some("KIT1".into()),
            verdict: "anchor".into(),
            sketch: None,
            panel: Some("p".into()),
            evidence: Some("e".into()),
            key: Some("k".into()),
            unchecked: vec![
                Unchecked {
                    with: None,
                    caveat: Caveat::NoSites,
                },
                Unchecked {
                    with: Some("A".into()),
                    caveat: Caveat::Thin(412),
                },
            ],
            run: "r1".into(),
        });
        b.anchor = Some(0);
        b.settle(Settled {
            with: "A".into(),
            how: "different".into(),
            panel: Some("p".into()),
            key: "k1".into(),
        });
        assert!(b.settled_with("A", "k1") && !b.settled_with("A", "k2"));
        b.begin(Some("attempt-1"));
        b.in_attempt(&sha256_hex(b"#CHROM\n"));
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
    fn the_stamp_reads_the_genotypes_and_the_panel_its_sites() {
        let g = tmp("stamp");
        let head =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let a = g.join("a.vcf");
        let b = g.join("b.vcf");
        // Same header, same size, other genotypes.
        fs::write(
            &a,
            format!("{head}chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
        )
        .unwrap();
        fs::write(
            &b,
            format!("{head}chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n"),
        )
        .unwrap();
        let (sa, sb) = (
            Stamp::of(&a, head.as_bytes()).unwrap(),
            Stamp::of(&b, head.as_bytes()).unwrap(),
        );
        assert_eq!((sa.size, &sa.header_sha256), (sb.size, &sb.header_sha256));
        assert_ne!(sa, sb);
        let mut rec = Binding::new("S");
        rec.inputs.push(Input {
            role: "vcf".into(),
            kind: "wgs-vcf".into(),
            path: "a.vcf".into(),
            size: sa.size,
            header_sha256: sa.header_sha256.clone(),
            content_sha256: sa.content_sha256.clone(),
            label: None,
            verdict: "anchor".into(),
            sketch: Some("k.somalier".into()),
            panel: None,
            evidence: None,
            key: None,
            unchecked: Vec::new(),
            run: "r".into(),
        });
        rec.anchor = Some(0);
        assert_eq!(rec.bound("vcf", &sa), Some(0));
        assert_eq!(rec.bound("vcf", &sb), None);
        assert_eq!(rec.forget(0).as_deref(), Some("k.somalier"));
        assert_eq!(rec.anchor, None);
        // The layout: sites in somalier's order; chr, header lines, line
        // order and compression aside. The query keeps the contig names.
        let site = |c: &str, p: u32| format!("{c}\t{p}\t.\tA\tG\t.\t.\t.\n");
        let p1 = g.join("p1.vcf");
        let p2 = g.join("p2.vcf.gz");
        let p3 = g.join("p3.vcf");
        fs::write(&p1, format!("##x\n{}{}", site("chr1", 5), site("chr2", 7))).unwrap();
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(
            &mut e,
            format!("{}{}", site("1", 5), site("2", 7)).as_bytes(),
        )
        .unwrap();
        fs::write(&p2, e.finish().unwrap()).unwrap();
        fs::write(&p3, format!("{}{}", site("chr2", 7), site("chr1", 5))).unwrap();
        let p4 = g.join("p4.vcf");
        fs::write(&p4, format!("{}{}", site("chr1", 6), site("chr2", 7))).unwrap();
        let d1 = panel_digest(&p1).unwrap();
        assert_eq!(d1, panel_digest(&p2).unwrap());
        // somalier sorts the sites (readSites): line order is no layout.
        assert_eq!(d1, panel_digest(&p3).unwrap());
        assert_ne!(
            d1,
            panel_digest(&p4).unwrap(),
            "a moved site is another panel"
        );
        let q1 = query_digest(&p1).unwrap();
        assert_eq!(q1, query_digest(&p3).unwrap());
        assert_ne!(
            q1,
            query_digest(&p2).unwrap(),
            "chr1 and 1 query other records"
        );
        let _ = fs::remove_dir_all(&g);
    }

    /// somalier sorts the sites on the contig names as written, so renaming
    /// some contigs can move a site: a sketch then holds its counts in
    /// another order, and the layout must change with it. A uniform rename
    /// keeps the order, and the layout.
    #[test]
    fn a_partial_prefix_rename_that_moves_a_site_is_another_layout() {
        let g = tmp("prefix");
        let site = |c: &str, p: u32| format!("{c}\t{p}\t.\tA\tG\t.\t.\t.\n");
        let write = |name: &str, a: &str, b: &str| {
            let p = g.join(name);
            fs::write(&p, format!("{}{}", site(a, 5), site(b, 7))).unwrap();
            p
        };
        let chr = write("chr.vcf", "chr1", "chr2");
        let uniform = write("uniform.vcf", "1", "2");
        // `2` sorts before `chr1`: the site on 2 now comes first.
        let moved = write("moved.vcf", "chr1", "2");
        // `1` sorts before `chr2`: the order, and the layout, stay.
        let kept = write("kept.vcf", "1", "chr2");
        let d = panel_digest(&chr).unwrap();
        assert_eq!(d, panel_digest(&uniform).unwrap(), "a uniform rename");
        assert_ne!(
            d,
            panel_digest(&moved).unwrap(),
            "a rename that moves a site"
        );
        assert_eq!(d, panel_digest(&kept).unwrap(), "a rename that moves none");
        assert_eq!(
            sites(&moved, true).unwrap()[0].0,
            "2",
            "somalier's order, on the names as written"
        );
        // The query keeps every name: each rename reads other records.
        let q = query_digest(&chr).unwrap();
        for other in [&uniform, &moved, &kept] {
            assert_ne!(q, query_digest(other).unwrap());
        }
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
        a.add_alias("sample1", "vcf", "r1");
        a.add_alias("old1", "vcf", "r0");
        a.inputs.push(Input {
            role: "vcf".into(),
            kind: "wgs-vcf".into(),
            path: "a.vcf".into(),
            size: 1,
            header_sha256: "0".repeat(64),
            content_sha256: "0".repeat(64),
            label: Some("sample1".into()),
            verdict: "anchor".into(),
            sketch: None,
            panel: None,
            evidence: None,
            key: None,
            unchecked: Vec::new(),
            run: "r1".into(),
        });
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
        assert!(o.samples["A"].observed.contains("sample1"));
        // An alias no current input carries is held by nobody.
        assert!(!o.samples["A"].observed.contains("old1"));
        assert_eq!(
            o.roster.iter().map(String::as_str).collect::<Vec<_>>(),
            ["D"]
        );
        let _ = fs::remove_dir_all(&g);
    }
}
