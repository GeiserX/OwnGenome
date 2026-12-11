//! A step run as the cache sees it: what it reads, by role, and what it
//! writes. [`Action::hit`] says whether the outputs on disk are the ones
//! these inputs make; [`Action::seal`] records that they are.

use crate::digest::{FileDigest, Memo, digest};
use crate::receipt::{Receipt, compute_key, receipt_path, recipe_hash, sorted_images};
use std::collections::BTreeMap;
use std::fmt;
use std::path::{Path, PathBuf};

/// How an input counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// The person's own data, or another step's output: compared within its
    /// group (one person) only.
    Input,
    /// A resource (reference, ClinVar, a panel): shared by every person, so
    /// compared across the whole step.
    Resource,
    /// Another step's output that must carry a receipt.
    Require,
}

#[derive(Clone, Debug)]
struct In {
    role: String,
    group: Option<String>,
    kind: Kind,
    path: Option<PathBuf>,
    optional: bool,
}

/// A refusal: the step must not run, and the message says what to do.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Refused(pub String);

impl fmt::Display for Refused {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// What [`Action::hit`] found.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Hit {
    /// Every output is the one these inputs make.
    Hit,
    /// The step must run; the reason, for the log.
    Miss(String),
}

/// What [`Action::seal`] did.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Sealed {
    Sealed,
    /// Adoption only: an output already has a receipt (or is missing), so
    /// nothing was adopted and the step must run.
    NotAdopted(String),
}

/// A step run: build it, then ask [`Action::hit`] or [`Action::seal`].
#[derive(Clone, Debug, Default)]
pub struct Action {
    step: String,
    recipe: String,
    images: Vec<String>,
    og: Option<String>,
    params: BTreeMap<String, String>,
    inputs: Vec<In>,
    hints: BTreeMap<String, String>,
    /// A required input's producer and its current `CACHE_RECIPE`.
    producers: BTreeMap<String, u64>,
    outputs: Vec<(String, PathBuf)>,
    memo: Option<Memo>,
    genome: Option<PathBuf>,
}

/// Where the upgrade snapshot of a sample folder lives: one file per source
/// role, holding the digest that source had when og first saw it. It is not
/// in `.owngenome-cache`, which may be cleared to free space: a snapshot
/// taken again after that would vouch for whatever the sources are then.
pub const SNAPSHOT: &str = ".owngenome-upgrade";

/// A role as a file name: bytes outside `[A-Za-z0-9_-]` as `%XX`.
fn role_file(role: &str) -> String {
    role.bytes()
        .map(|b| match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'_' | b'-' => (b as char).to_string(),
            _ => format!("%{b:02X}"),
        })
        .collect()
}

fn role_of(file: &str) -> Option<String> {
    let mut out = Vec::new();
    let b = file.as_bytes();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' {
            out.push(u8::from_str_radix(file.get(i + 1..i + 3)?, 16).ok()?);
            i += 3;
        } else {
            out.push(b[i]);
            i += 1;
        }
    }
    String::from_utf8(out).ok()
}

/// A recorded snapshot entry: `sha256:` and a digest, alone on its line.
fn snapshot_entry(p: &Path) -> Option<String> {
    let text = std::fs::read_to_string(p).ok()?;
    let v = text.strip_suffix('\n')?;
    (v.len() == 71 && v.starts_with("sha256:")).then(|| v.to_owned())
}

/// The upgrade snapshot of sample folder `d`: role → `sha256:` digest;
/// empty when none.
pub fn read_snapshot(d: &Path) -> BTreeMap<String, String> {
    let Ok(rd) = std::fs::read_dir(d.join(SNAPSHOT)) else {
        return BTreeMap::new();
    };
    rd.flatten()
        .filter_map(|e| {
            let name = e.file_name().into_string().ok()?;
            if name.starts_with('.') {
                return None;
            }
            Some((role_of(&name)?, snapshot_entry(&e.path())?))
        })
        .collect()
}

/// Records `id` for `role` unless a record is there, and returns the one
/// that holds: a record is written once, by linking a finished file into
/// place, so two runs that start together cannot undo each other's. One
/// that cannot be written (a read-only folder) is kept for this call only,
/// which vouches for what is there now, as today's code does.
fn record_snapshot(d: &Path, role: &str, id: &str) -> String {
    use std::sync::atomic::{AtomicU64, Ordering};
    static N: AtomicU64 = AtomicU64::new(0);
    let dir = d.join(SNAPSHOT);
    let dest = dir.join(role_file(role));
    if let Some(had) = snapshot_entry(&dest) {
        return had;
    }
    if std::fs::create_dir_all(&dir).is_err() {
        return id.to_owned();
    }
    let tmp = dir.join(format!(
        ".tmp-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let written = std::fs::write(&tmp, format!("{id}\n"))
        .and_then(|()| std::fs::File::open(&tmp)?.sync_all());
    let linked = written.and_then(|()| std::fs::hard_link(&tmp, &dest));
    let _ = std::fs::remove_file(&tmp);
    match linked {
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
            snapshot_entry(&dest).unwrap_or_else(|| id.to_owned())
        }
        _ => id.to_owned(),
    }
}

/// An input as found on disk: its path, id, receipt and `sha256:` digest.
type Found = (PathBuf, String, Option<Receipt>, String);

/// The inputs as found on disk: the key's inputs and the lineage.
struct Resolved {
    key: String,
    number: u64,
    recipe: String,
    inputs: BTreeMap<String, Option<String>>,
    lineage: BTreeMap<String, String>,
}

/// Where a lineage entry came from, for the message of a conflict.
#[derive(Clone)]
struct Origin {
    path: PathBuf,
    role: String,
    direct: bool,
}

/// A path as the user knows it: relative to GENOME_DIR when under it.
pub fn shown(p: &Path) -> String {
    if let Some(g) = std::env::var_os("GENOME_DIR").filter(|g| !g.is_empty())
        && let Ok(rest) = p.strip_prefix(Path::new(&g))
    {
        return rest.display().to_string();
    }
    p.display().to_string()
}

/// The id of a file: its receipt's output id when a receipt beside it
/// records these bytes, else `sha256:` and its digest. The receipt comes too.
pub fn identify(path: &Path, memo: Option<&Memo>) -> std::io::Result<(String, Option<Receipt>)> {
    identify_digest(path, memo).map(|(id, r, _)| (id, r))
}

/// [`identify`], and `sha256:` with the file's digest whatever its receipt.
fn identify_digest(
    path: &Path,
    memo: Option<&Memo>,
) -> std::io::Result<(String, Option<Receipt>, String)> {
    let d = digest(path, memo)?;
    let content = format!("sha256:{}", d.sha256);
    if let Some(r) = Receipt::read(path)?
        && r.outputs.get(&r.this) == Some(&d)
    {
        return Ok((r.output_id(), Some(r), content));
    }
    Ok((content.clone(), None, content))
}

impl Action {
    /// A run of `step` whose `CACHE_RECIPE` is `recipe`.
    pub fn new(step: &str, recipe: &str) -> Self {
        Action {
            step: step.to_owned(),
            recipe: recipe.to_owned(),
            ..Action::default()
        }
    }

    pub fn memo(mut self, memo: Option<Memo>) -> Self {
        self.memo = memo;
        self
    }

    /// GENOME_DIR, whose first-level folders are the sample folders the
    /// upgrade snapshot is kept in.
    pub fn genome_dir(mut self, dir: Option<&Path>) -> Self {
        self.genome = dir.map(Path::to_path_buf);
        self
    }

    /// The sample folder of a file in it: GENOME_DIR's first-level folder.
    fn sample_dir(&self, p: &Path) -> Option<PathBuf> {
        let g = self.genome.as_ref()?;
        let rest = p.strip_prefix(g).ok()?;
        let mut c = rest.components();
        let first = c.next()?;
        c.next()?;
        Some(g.join(first))
    }

    /// A pinned image the step runs (`tag@sha256:…`).
    pub fn image(mut self, image: &str) -> Self {
        self.images.push(image.to_owned());
        self
    }

    /// og's identity, for a step whose output og computes.
    pub fn og(mut self, id: &str) -> Self {
        self.og = Some(id.to_owned());
        self
    }

    pub fn param(mut self, key: &str, value: &str) -> Self {
        self.params.insert(key.to_owned(), value.to_owned());
        self
    }

    /// An input, `optional` when it may be absent; `group` names the person
    /// it belongs to in a step that reads several people's files.
    pub fn input(
        mut self,
        kind: Kind,
        role: &str,
        group: Option<&str>,
        path: Option<&Path>,
        optional: bool,
    ) -> Self {
        self.inputs.push(In {
            role: role.to_owned(),
            group: group.map(str::to_owned),
            kind,
            path: path.map(Path::to_path_buf),
            optional,
        });
        self
    }

    /// The current `CACHE_RECIPE` of the step that writes the required input
    /// `role`: a receipt with another number is older code's output, and so
    /// is a file with no receipt once the number is above 1.
    pub fn producer_recipe(mut self, role: &str, number: u64) -> Self {
        self.producers.insert(role.to_owned(), number);
        self
    }

    /// The command that makes the required input `role` again, for its message.
    pub fn hint(mut self, role: &str, text: &str) -> Self {
        self.hints.insert(role.to_owned(), text.to_owned());
        self
    }

    pub fn output(mut self, role: &str, path: &Path) -> Self {
        self.outputs.push((role.to_owned(), path.to_path_buf()));
        self
    }

    fn qualified(i: &In) -> String {
        match (&i.kind, &i.group) {
            (Kind::Resource, _) => format!("res/{}", i.role),
            (_, Some(g)) => format!("{g}/{}", i.role),
            (_, None) => i.role.clone(),
        }
    }

    fn redo(&self, role: &str) -> String {
        match self.hints.get(role) {
            Some(h) => format!("\n  Run {h} again, then this step."),
            None => "\n  Run the step that writes it again, then this step.".to_owned(),
        }
    }

    fn resolve(&self) -> Result<Resolved, Refused> {
        let number: u64 = self.recipe.parse().map_err(|_| {
            Refused(format!(
                "ERROR: step {}: CACHE_RECIPE must be a number, not {:?}.",
                self.step, self.recipe
            ))
        })?;
        let memo = self.memo.as_ref();
        // What each input is on disk: None for an absent optional one.
        let mut found: Vec<Option<Found>> = Vec::new();
        for i in &self.inputs {
            let path = match &i.path {
                Some(p) if p.exists() => p,
                Some(p) if !i.optional => {
                    return Err(Refused(format!(
                        "ERROR: {} ({}) does not exist.{}",
                        shown(p),
                        i.role,
                        self.redo(&i.role)
                    )));
                }
                _ => {
                    found.push(None);
                    continue;
                }
            };
            let (id, receipt, content) = identify_digest(path, memo).map_err(|e| {
                Refused(format!(
                    "ERROR: cannot read {} ({}): {e}",
                    shown(path),
                    i.role
                ))
            })?;
            found.push(Some((path.clone(), id, receipt, content)));
        }
        // The upgrade snapshot: per sample folder, the first digest seen of
        // each of the person's inputs that no run has made since the
        // upgrade: one with no receipt, or one only adopted, which is still
        // the file from before the upgrade.
        let mut snaps: BTreeMap<PathBuf, BTreeMap<String, String>> = BTreeMap::new();
        for (i, f) in self.inputs.iter().zip(&found) {
            if let (Kind::Input, Some((p, _, r, content))) = (i.kind, f)
                && r.as_ref().is_none_or(|r| r.adopted)
                && let Some(d) = self.sample_dir(p)
            {
                let m = snaps.entry(d.clone()).or_insert_with(|| read_snapshot(&d));
                if !m.contains_key(&i.role) {
                    let held = record_snapshot(&d, &i.role, content);
                    m.insert(i.role.clone(), held);
                }
            }
        }
        let mut inputs = BTreeMap::new();
        let mut lineage: BTreeMap<String, (String, Origin)> = BTreeMap::new();
        let mut add = |k: String, id: String, o: Origin| -> Result<(), Refused> {
            match lineage.get(&k) {
                Some((had, _)) if *had == id => Ok(()),
                Some((_, first)) => {
                    // Name the step to run again by the input that brought
                    // the older lineage in, not the one the step reads directly.
                    let redo = if o.direct { &first.role } else { &o.role };
                    Err(Refused(format!(
                        "{}{}",
                        conflict(&k, first, &o).0,
                        self.redo(redo)
                    )))
                }
                None => {
                    lineage.insert(k, (id, o));
                    Ok(())
                }
            }
        };
        for (i, f) in self.inputs.iter().zip(&found) {
            let q = Self::qualified(i);
            let Some((path, id, receipt, _)) = f else {
                inputs.insert(q, None);
                continue;
            };
            let origin = |direct| Origin {
                path: path.clone(),
                role: i.role.clone(),
                direct,
            };
            let qualify = |k: &str| match &i.group {
                Some(g) if !k.starts_with("res/") => format!("{g}/{k}"),
                _ => k.to_owned(),
            };
            let refuse = |why: &str| {
                Refused(format!(
                    "ERROR: {} ({}) {why}.{}",
                    shown(path),
                    i.role,
                    self.redo(&i.role)
                ))
            };
            let producer = self.producers.get(&i.role).copied();
            if i.kind == Kind::Require
                && let (Some(r), Some(n)) = (receipt, producer)
                && r.cache_recipe != n
            {
                return Err(refuse(&format!(
                    "was made by an older version of its step (recipe {}, now {n})",
                    r.cache_recipe
                )));
            }
            if i.kind == Kind::Require && receipt.is_none() {
                if receipt_path(path).exists() {
                    return Err(refuse(
                        "was changed after the step that wrote it recorded it",
                    ));
                }
                if producer.unwrap_or(1) != 1 {
                    return Err(refuse(
                        "was made before OwnGenome kept receipts, by an older version of its step",
                    ));
                }
                // Made before receipts existed: it counts as made from its
                // sample's sources as the upgrade snapshot holds them.
                let Some(d) = self.sample_dir(path) else {
                    return Err(refuse("has no record of what it was made from"));
                };
                let mut snap = snaps.get(&d).cloned().unwrap_or_else(|| read_snapshot(&d));
                for (j, g) in self.inputs.iter().zip(&found) {
                    if j.kind != Kind::Input || j.group != i.group {
                        continue;
                    }
                    let Some((jp, jid, _, jcontent)) = g else {
                        continue;
                    };
                    match snap.get_mut(&j.role) {
                        None => {
                            return Err(refuse(&format!(
                                "was made before OwnGenome kept receipts, and {} ({}) has been made again since, so nothing shows which one it was made from",
                                shown(jp),
                                j.role
                            )));
                        }
                        // The same bytes as at the upgrade: the input as
                        // this run knows it, whether adopted or made again
                        // byte for byte. Other bytes conflict below.
                        Some(v) if v == jcontent => *v = jid.clone(),
                        Some(_) => {}
                    }
                }
                for (k, v) in &snap {
                    add(qualify(k), v.clone(), origin(false))?;
                }
            }
            add(q.clone(), id.clone(), origin(true))?;
            if let Some(r) = receipt {
                for (k, v) in &r.lineage {
                    add(qualify(k), v.clone(), origin(false))?;
                }
            }
            inputs.insert(q, Some(id.clone()));
        }
        let recipe = recipe_hash(number, &self.images, self.og.as_deref());
        let key = compute_key(&self.step, &recipe, &self.params, &inputs);
        Ok(Resolved {
            key,
            number,
            recipe,
            inputs,
            lineage: lineage.into_iter().map(|(k, (v, _))| (k, v)).collect(),
        })
    }

    /// Whether every output on disk is the one these inputs make. A refusal
    /// when the inputs disagree with each other or a required input has no
    /// receipt.
    pub fn hit(&self) -> Result<Hit, Refused> {
        let r = self.resolve()?;
        let roles: Vec<&String> = self.outputs.iter().map(|(role, _)| role).collect();
        for (role, path) in &self.outputs {
            if !path.exists() {
                return Ok(Hit::Miss(format!("{} does not exist", shown(path))));
            }
            let Ok(Some(rec)) = Receipt::read(path) else {
                return Ok(Hit::Miss(format!("{} has no receipt", shown(path))));
            };
            if rec.key != r.key {
                return Ok(Hit::Miss(format!(
                    "{} was made from other inputs or settings",
                    shown(path)
                )));
            }
            if rec.this != *role || !rec.outputs.keys().eq(sorted(&roles)) {
                return Ok(Hit::Miss(format!(
                    "{} was recorded as another output",
                    shown(path)
                )));
            }
            match digest(path, self.memo.as_ref()) {
                Ok(d) if Some(&d) == rec.outputs.get(role) => {}
                _ => {
                    return Ok(Hit::Miss(format!(
                        "{} changed after it was made",
                        shown(path)
                    )));
                }
            }
        }
        Ok(Hit::Hit)
    }

    /// Records that the outputs on disk are the ones these inputs make. With
    /// `adopted`, only when no output has a receipt yet: the receipt of an
    /// output made before receipts existed, which the step's old check would
    /// have skipped.
    pub fn seal(&self, adopted: bool) -> Result<Sealed, Refused> {
        let r = self.resolve()?;
        if adopted {
            // A raised number means the output's meaning changed since
            // receipts began: an output from before them is older code's.
            if r.number != 1 {
                return Ok(Sealed::NotAdopted(format!(
                    "CACHE_RECIPE is {}, so an output from before receipts was made by an older version of step {}",
                    r.number, self.step
                )));
            }
            for (_, path) in &self.outputs {
                if !path.exists() {
                    return Ok(Sealed::NotAdopted(format!(
                        "{} does not exist",
                        shown(path)
                    )));
                }
                if receipt_path(path).exists() {
                    return Ok(Sealed::NotAdopted(format!(
                        "{} already has a receipt",
                        shown(path)
                    )));
                }
            }
        }
        let mut outputs = BTreeMap::new();
        for (role, path) in &self.outputs {
            let d: FileDigest = digest(path, self.memo.as_ref()).map_err(|e| {
                Refused(format!(
                    "ERROR: cannot read output {} ({role}): {e}",
                    shown(path)
                ))
            })?;
            outputs.insert(role.clone(), d);
        }
        for (role, path) in &self.outputs {
            let rec = Receipt {
                step: self.step.clone(),
                cache_recipe: r.number,
                images: sorted_images(&self.images),
                og: self.og.clone(),
                recipe: r.recipe.clone(),
                params: self.params.clone(),
                inputs: r.inputs.clone(),
                lineage: r.lineage.clone(),
                outputs: outputs.clone(),
                key: r.key.clone(),
                this: role.clone(),
                adopted,
            };
            rec.write(path).map_err(|e| {
                Refused(format!(
                    "ERROR: cannot write the receipt of {}: {e}",
                    shown(path)
                ))
            })?;
        }
        Ok(Sealed::Sealed)
    }
}

fn sorted<'a>(roles: &[&'a String]) -> impl Iterator<Item = &'a String> {
    let mut v = roles.to_vec();
    v.sort();
    v.dedup();
    v.into_iter()
}

/// The message for two inputs that name different files for one lineage role.
fn conflict(key: &str, a: &Origin, b: &Origin) -> Refused {
    let what = key.rsplit('/').next().unwrap_or(key);
    let (direct, other) = if b.direct && !a.direct {
        (b, a)
    } else {
        (a, b)
    };
    if direct.direct && direct.role == what {
        return Refused(format!(
            "ERROR: {} was made from a different {what} than {}.",
            shown(&other.path),
            shown(&direct.path)
        ));
    }
    Refused(format!(
        "ERROR: {} ({}) and {} ({}) were made from different {what} files.",
        shown(&a.path),
        a.role,
        shown(&b.path),
        b.role
    ))
}
