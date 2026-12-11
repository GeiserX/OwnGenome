//! A step run as the cache sees it: what it reads, by role, and what it
//! writes. [`Action::hit`] says whether the outputs on disk are the ones
//! these inputs make; [`Action::seal`] records that they are.

use crate::digest::{FileDigest, Memo, digest, is_sha256, sha256_hex, writable_dir};
use crate::receipt::{Receipt, compute_key, receipt_path, recipe_hash, sorted_images};
use crate::upgrade::Stamps;
use std::collections::BTreeMap;
use std::fmt;
use std::io;
use std::path::{Path, PathBuf};

/// The lineage value of an optional input that was declared and absent: a
/// step that read no panel differs from one that read a panel, and from one
/// that never said (no entry at all).
pub const ABSENT: &str = "-";

/// The snapshot value of a file og first saw after the upgrade stamps were
/// taken, or with another stamp than they recorded: nothing shows what it
/// was at the upgrade.
pub const UNKNOWN: &str = "?";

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
    /// Adoption only: an output already has a receipt (or is missing), or
    /// an input changed since the upgrade, so nothing was adopted and the
    /// step must run.
    NotAdopted(String),
}

/// The step that writes a required input, as the reader expects it now: its
/// step, the role of the output, and its current recipe (the `CACHE_RECIPE`
/// number and the full recipe hash of its images and og).
#[derive(Clone, Debug)]
struct Producer {
    step: String,
    output: String,
    number: u64,
    recipe: String,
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
    /// The producer of each required input.
    producers: BTreeMap<String, Producer>,
    outputs: Vec<(String, PathBuf)>,
    memo: Option<Memo>,
    genome: Option<PathBuf>,
    downloads: Option<PathBuf>,
    /// The workspace a run resumes (a configured workflow): its receipt,
    /// sealed with the same key, decides with the inputs whether the
    /// outputs are legacy.
    continues: Option<PathBuf>,
}

/// Where the upgrade snapshot lives: in a sample folder, one file per source
/// role, holding the digest that source had when og first saw it, and the
/// recipe of each producer whose output from before receipts was read; in
/// GENOME_DIR, one file per resource. It is not in `.owngenome-cache`, which
/// may be cleared to free space: a snapshot taken again after that would
/// vouch for whatever the sources are then.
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

/// The snapshot key of a producer's recipe, in the sample folder.
fn recipe_role(step: &str, output: &str) -> String {
    format!("recipe/{step}/{output}")
}

/// The snapshot key of a resource, in GENOME_DIR: its role and its path, so
/// two files a step reads in one role (the chip genes, or the genome) keep
/// their own entries. The path is hashed: a snapshot holds no path.
fn resource_role(role: &str, path: &Path) -> String {
    use std::os::unix::ffi::OsStrExt;
    let h = sha256_hex(path.as_os_str().as_bytes());
    format!("res/{role}/{}", &h[..16])
}

/// What a snapshot entry holds: `sha256:` and a digest, or [`UNKNOWN`],
/// alone on its line.
fn snapshot_value(text: &str) -> Option<String> {
    let v = text.strip_suffix('\n')?;
    (v == UNKNOWN || v.strip_prefix("sha256:").is_some_and(is_sha256)).then(|| v.to_owned())
}

/// A recorded snapshot entry, None when there is none. An entry that is
/// there but holds no digest is damaged: an error, never a missing entry,
/// or a snapshot taken again would vouch for the sources as they are now.
fn snapshot_entry(p: &Path) -> Result<Option<String>, String> {
    match std::fs::read_to_string(p) {
        Ok(text) => snapshot_value(&text).map(Some).ok_or_else(|| damaged(p)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) if e.kind() == io::ErrorKind::InvalidData => Err(damaged(p)),
        Err(e) => Err(format!("ERROR: cannot read {}: {e}", shown(p))),
    }
}

fn damaged(p: &Path) -> String {
    format!(
        "ERROR: {} is damaged, so nothing shows what this sample's files were when OwnGenome was upgraded.\n  Run again the steps whose results were made before the upgrade.",
        shown(p)
    )
}

/// The upgrade snapshot in folder `d`: role → `sha256:` digest; empty when
/// none. A damaged entry is an error.
pub fn read_snapshot(d: &Path) -> Result<BTreeMap<String, String>, String> {
    let rd = match std::fs::read_dir(d.join(SNAPSHOT)) {
        Ok(rd) => rd,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(BTreeMap::new()),
        Err(e) => {
            return Err(format!(
                "ERROR: cannot read {}: {e}",
                shown(&d.join(SNAPSHOT))
            ));
        }
    };
    let mut out = BTreeMap::new();
    for e in rd {
        let e = e.map_err(|e| format!("ERROR: cannot read {}: {e}", shown(&d.join(SNAPSHOT))))?;
        let Ok(name) = e.file_name().into_string() else {
            return Err(damaged(&e.path()));
        };
        if name.starts_with('.') {
            continue;
        }
        let role = role_of(&name).ok_or_else(|| damaged(&e.path()))?;
        if let Some(v) = snapshot_entry(&e.path())? {
            out.insert(role, v);
        }
    }
    Ok(out)
}

/// Whether an error says the folder cannot be written at all.
fn read_only(e: &io::Error) -> bool {
    matches!(
        e.kind(),
        io::ErrorKind::ReadOnlyFilesystem | io::ErrorKind::PermissionDenied
    )
}

/// Records `value` for `role` in folder `d` unless a record is there, and
/// returns the one that holds: a record is written once, by linking a
/// finished file into place, and read back, so two runs that start together
/// cannot undo each other's. None when `d` itself cannot be written (a
/// read-only GENOME_DIR): there is no snapshot. Any other failure, also a
/// snapshot folder that cannot be written inside a writable `d`, is an
/// error, never the value as it is now.
fn record_snapshot(d: &Path, role: &str, value: &str) -> Result<Option<String>, String> {
    use std::sync::atomic::{AtomicU64, Ordering};
    static N: AtomicU64 = AtomicU64::new(0);
    let dir = d.join(SNAPSHOT);
    let dest = dir.join(role_file(role));
    if let Some(had) = snapshot_entry(&dest)? {
        return Ok(Some(had));
    }
    let fail = |e: io::Error| format!("ERROR: cannot record {}: {e}", shown(&dest));
    if let Err(e) = std::fs::create_dir_all(&dir) {
        return if read_only(&e) && !writable_dir(d) {
            Ok(None)
        } else {
            Err(fail(e))
        };
    }
    let tmp = dir.join(format!(
        ".tmp-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let written = std::fs::write(&tmp, format!("{value}\n"))
        .and_then(|()| std::fs::File::open(&tmp)?.sync_all());
    if let Err(e) = written {
        let _ = std::fs::remove_file(&tmp);
        return if read_only(&e) && !writable_dir(d) {
            Ok(None)
        } else {
            Err(fail(e))
        };
    }
    let linked = std::fs::hard_link(&tmp, &dest);
    let _ = std::fs::remove_file(&tmp);
    // Already there (another run recorded it first): that record holds.
    if let Err(e) = linked
        && !dest.exists()
    {
        return Err(fail(e));
    }
    match snapshot_entry(&dest)? {
        Some(v) => Ok(Some(v)),
        None => Err(fail(io::Error::other(
            "it is not there after it was written",
        ))),
    }
}

/// An input as found on disk: its path, id (`sha256:` and its digest) and
/// the receipt that records these bytes.
type Found = (PathBuf, String, Option<Receipt>);

/// The files a tool may open beside the data file `p`, or instead of a
/// sibling: each `sidecar_names` entry that is there, with its label in
/// the key (`.fai`, `~.csi`). A key holds them all, so a repaired `.fai` or
/// a `.csi` that appears beside a keyed `.tbi` is a change
/// (docs/design/cache-keys.md, "Operating assumptions", rule 1).
pub fn sidecars(p: &Path) -> Vec<(String, PathBuf)> {
    sidecar_names(p)
        .into_iter()
        .filter(|(_, s)| s.is_file())
        .collect()
}

/// Every name [`sidecars`] looks for beside `p`, there or not, in the
/// tools' own lookup order. htslib (`hts_idx_check_local`) tries
/// `<name>.csi`, then `<stem>.csi` (the name without its last extension),
/// then the format's index the same two ways (`.bai`, `.tbi` or `.crai`);
/// the format comes from the bytes, so every one is a candidate. faidx
/// opens `<name>.fai` and `<name>.gzi`. htsjdk finds a FASTA's dictionary
/// as `<stem>.dict` (for each of its FASTA extensions, `.fa.gz` counting
/// as one), then `<name>.dict`.
/// A label starting with `~` names the stem form.
fn sidecar_names(p: &Path) -> Vec<(String, PathBuf)> {
    let Some(name) = p.file_name().and_then(|n| n.to_str()) else {
        return Vec::new();
    };
    let stem = name.rfind('.').filter(|&i| i > 0).map(|i| &name[..i]);
    let mut out = Vec::new();
    for ext in [".csi", ".bai", ".tbi", ".crai"] {
        out.push((ext.to_owned(), p.with_file_name(format!("{name}{ext}"))));
        if let Some(stem) = stem {
            out.push((format!("~{ext}"), p.with_file_name(format!("{stem}{ext}"))));
        }
    }
    for ext in [".fai", ".gzi"] {
        out.push((ext.to_owned(), p.with_file_name(format!("{name}{ext}"))));
    }
    // htsjdk's FileExtensions.FASTA, compressed names first.
    for data in [
        ".fasta.gz",
        ".fas.gz",
        ".fa.gz",
        ".fna.gz",
        ".txt.gz",
        ".fasta",
        ".fas",
        ".fa",
        ".fna",
        ".txt",
    ] {
        if let Some(stem) = name.strip_suffix(data) {
            out.push((
                "~.dict".to_owned(),
                p.with_file_name(format!("{stem}.dict")),
            ));
            out.push((".dict".to_owned(), p.with_file_name(format!("{name}.dict"))));
            break;
        }
    }
    out
}

/// What happened since the upgrade to an index beside a tracked input, or
/// None when it is the one of the upgrade (or there was none): `held` its
/// snapshot entry, `now` its digest, `had` whether the upgrade stamps saw
/// it. Adoption and a prerequisite from before receipts both decide by it.
fn side_since_upgrade(held: Option<&str>, now: Option<&str>, had: bool) -> Option<&'static str> {
    match (now, held) {
        (Some(_), Some(h)) if h == UNKNOWN => {
            Some("was not there, or was another file, when OwnGenome was upgraded")
        }
        (Some(c), Some(h)) if h != c => Some("changed since the first upgraded run saw it"),
        (None, Some(_)) => Some("was there when the first upgraded run saw it, and is gone"),
        (None, None) if had => Some("was there when OwnGenome was upgraded, and is gone"),
        _ => None,
    }
}

/// The inputs as found on disk: the key's inputs and the lineage.
struct Resolved {
    key: String,
    number: u64,
    recipe: String,
    inputs: BTreeMap<String, Option<String>>,
    lineage: BTreeMap<String, String>,
    /// The first source or resource that differs from the upgrade snapshot,
    /// for adoption's message: nothing shows an old output was made from it.
    changed_since_upgrade: Option<String>,
    /// An input is legacy (adopted, made from a legacy file, or a
    /// prerequisite from before receipts): what is made from it is too.
    legacy: bool,
}

/// Where a lineage entry came from, for the message of a conflict: the
/// input's file, or None for an optional input that was absent.
#[derive(Clone)]
struct Origin {
    path: Option<PathBuf>,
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

/// The id of a file: `sha256:` and the digest of its bytes, for a source and
/// for another step's output alike, so a key names the bytes a step read
/// (docs/design/cache-keys.md, "Receipt"). The receipt beside it comes too
/// when it records these bytes: what the output was made from, its lineage,
/// is kept apart from its id.
pub fn identify(path: &Path, memo: Option<&Memo>) -> std::io::Result<(String, Option<Receipt>)> {
    let d = digest(path, memo)?;
    let id = format!("sha256:{}", d.sha256);
    match Receipt::read(path)? {
        Some(r) if r.outputs.get(&r.this) == Some(&d) => Ok((id, Some(r))),
        _ => Ok((id, None)),
    }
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

    /// `OG_DOWNLOADS`, whose files the upgrade stamps cover too.
    pub fn downloads_dir(mut self, dir: Option<&Path>) -> Self {
        self.downloads = dir.map(Path::to_path_buf);
        self
    }

    /// The run resumes `workspace`, configured by a run of the same key:
    /// [`Action::seal`] seals legacy when the workspace's receipt is.
    pub fn continues(mut self, workspace: Option<&Path>) -> Self {
        self.continues = workspace.map(Path::to_path_buf);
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

    /// The step that writes the required input `role` as this reader expects
    /// it now: `step`, the role of its `output`, its `CACHE_RECIPE` `number`
    /// and its full `recipe` ([`crate::receipt::recipe_hash`] of the number,
    /// its pinned images and og). A receipt from another step or output, or
    /// with another number or recipe, is older code's output; so is a file
    /// with no receipt once the number is above 1, or once the recipe differs
    /// from the one the upgrade snapshot recorded. A required input must name
    /// its producer.
    pub fn producer(
        mut self,
        role: &str,
        step: &str,
        output: &str,
        number: u64,
        recipe: &str,
    ) -> Self {
        self.producers.insert(
            role.to_owned(),
            Producer {
                step: step.to_owned(),
                output: output.to_owned(),
                number,
                recipe: recipe.to_owned(),
            },
        );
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
        for i in self.inputs.iter().filter(|i| i.kind == Kind::Require) {
            if !self.producers.contains_key(&i.role) {
                return Err(Refused(format!(
                    "ERROR: step {}: the required input {} names no producer, so nothing can tell whether its step's current code made it.",
                    self.step, i.role
                )));
            }
        }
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
            let (id, receipt) = identify(path, memo).map_err(|e| {
                Refused(format!(
                    "ERROR: cannot read {} ({}): {e}",
                    shown(path),
                    i.role
                ))
            })?;
            found.push(Some((path.clone(), id, receipt)));
        }
        // The upgrade snapshot: per sample folder, the first digest seen of
        // each of the sample's inputs (the file of the upgrade only while it
        // keeps its stamp); in GENOME_DIR, the first digest seen of each
        // resource. A folder that cannot be written has none.
        let mut snaps: BTreeMap<PathBuf, BTreeMap<String, String>> = BTreeMap::new();
        let mut changed_since_upgrade = None;
        // The upgrade stamps, taken by the first call on this GENOME_DIR.
        let stamps: Option<Stamps> = match &self.genome {
            Some(g) => {
                crate::upgrade::load_or_record(g, self.downloads.as_deref()).map_err(Refused)?
            }
            None => None,
        };
        for (i, f) in self.inputs.iter().zip(&found) {
            let Some((p, content, _)) = f else {
                // An optional file that was there at the upgrade and is gone:
                // an old output may have been made with it.
                if let (Some(p), Some(st)) = (&i.path, &stamps)
                    && i.kind != Kind::Require
                    && st.had(p)
                    && changed_since_upgrade.is_none()
                {
                    changed_since_upgrade = Some(format!(
                        "{} ({}) was there when OwnGenome was upgraded and is gone",
                        shown(p),
                        i.role
                    ));
                }
                continue;
            };
            // An input a run sealed since the upgrade is evidence too: an
            // old output was made from the bytes of the upgrade, not from
            // the ones made since.
            let (dir, role) = match i.kind {
                Kind::Input => (self.sample_dir(p), i.role.clone()),
                Kind::Resource => (self.genome.clone(), resource_role(&i.role, p)),
                _ => continue,
            };
            let Some(d) = dir else { continue };
            if !snaps.contains_key(&d) {
                snaps.insert(d.clone(), read_snapshot(&d).map_err(Refused)?);
            }
            let held = match snaps.get(&d).and_then(|m| m.get(&role)) {
                Some(v) => Some(v.clone()),
                None => {
                    // First seen now: the file of the upgrade only while it
                    // keeps the stamp the upgrade recorded.
                    let value = match &stamps {
                        Some(st) if !st.kept(p) => UNKNOWN.to_owned(),
                        _ => content.clone(),
                    };
                    record_snapshot(&d, &role, &value).map_err(Refused)?
                }
            };
            if let Some(held) = held {
                if held != *content && changed_since_upgrade.is_none() {
                    changed_since_upgrade = Some(if held == UNKNOWN {
                        format!(
                            "{} ({}) was not there, or was another file, when OwnGenome was upgraded",
                            shown(p),
                            i.role
                        )
                    } else {
                        format!(
                            "{} ({}) changed since the first upgraded run saw it",
                            shown(p),
                            i.role
                        )
                    });
                }
                if let Some(m) = snaps.get_mut(&d) {
                    m.insert(role.clone(), held);
                }
            }
            // Each index beside it has the same evidence as the file: the
            // one of the upgrade only while it keeps the stamp the upgrade
            // recorded, and one that appeared, was replaced or is gone since
            // leaves nothing to show what an old output was made with.
            for (label, side) in sidecar_names(p) {
                let srole = format!("{role}#{label}");
                let now = if side.is_file() {
                    let d = digest(&side, memo).map_err(|e| {
                        Refused(format!(
                            "ERROR: cannot read {} (beside {}): {e}",
                            shown(&side),
                            i.role
                        ))
                    })?;
                    Some(format!("sha256:{}", d.sha256))
                } else {
                    None
                };
                let held = match (snaps.get(&d).and_then(|m| m.get(&srole)), &now) {
                    (Some(v), _) => Some(v.clone()),
                    (None, None) => None,
                    (None, Some(c)) => {
                        let value = match &stamps {
                            Some(st) if !st.kept(&side) => UNKNOWN.to_owned(),
                            _ => c.clone(),
                        };
                        record_snapshot(&d, &srole, &value).map_err(Refused)?
                    }
                };
                let why = side_since_upgrade(
                    held.as_deref(),
                    now.as_deref(),
                    stamps.as_ref().is_some_and(|st| st.had(&side)),
                );
                if let Some(why) = why
                    && changed_since_upgrade.is_none()
                {
                    changed_since_upgrade =
                        Some(format!("{} (beside {}) {why}", shown(&side), i.role));
                }
                if let (Some(h), Some(m)) = (held, snaps.get_mut(&d)) {
                    m.insert(srole, h);
                }
            }
        }
        let mut inputs = BTreeMap::new();
        let mut legacy = false;
        let mut lineage: BTreeMap<String, (String, Origin)> = BTreeMap::new();
        let mut add = |k: String, id: String, o: Origin| -> Result<(), Refused> {
            match lineage.get(&k) {
                Some((had, _)) if *had == id => Ok(()),
                Some((had, first)) => {
                    // Name the step to run again by the input that brought
                    // the older lineage in, not the one the step reads directly.
                    let redo = if o.direct { &first.role } else { &o.role };
                    Err(Refused(format!(
                        "{}{}",
                        conflict(&k, first, had, &o, &id).0,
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
            let Some((path, id, receipt)) = f else {
                // Declared and absent: in the key, and in the lineage, so a
                // reader with the file and one without it never agree.
                inputs.insert(q.clone(), None);
                add(
                    q,
                    ABSENT.to_owned(),
                    Origin {
                        path: None,
                        role: i.role.clone(),
                        direct: true,
                    },
                )?;
                continue;
            };
            let origin = |direct| Origin {
                path: Some(path.clone()),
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
            if i.kind == Kind::Require {
                let p = &self.producers[&i.role];
                if let Some(r) = receipt {
                    if r.step != p.step || r.this != p.output {
                        return Err(refuse(&format!(
                            "was recorded by step {} as {}, not by step {} as {}",
                            r.step, r.this, p.step, p.output
                        )));
                    }
                    if r.cache_recipe != p.number {
                        return Err(refuse(&format!(
                            "was made by an older version of its step (recipe {}, now {})",
                            r.cache_recipe, p.number
                        )));
                    }
                    if r.recipe != p.recipe {
                        return Err(refuse(
                            "was made with other images or another og than its step uses now",
                        ));
                    }
                }
            }
            if i.kind == Kind::Require && receipt.is_none() {
                let p = &self.producers[&i.role];
                if receipt_path(path).exists() {
                    return Err(refuse(
                        "was changed after the step that wrote it recorded it",
                    ));
                }
                if p.number != 1 {
                    return Err(refuse(
                        "was made before OwnGenome kept receipts, by an older version of its step",
                    ));
                }
                // Made before receipts existed: it counts as made from its
                // sample's sources as the upgrade snapshot holds them, by
                // the producer recipe the snapshot recorded.
                let Some(d) = self.sample_dir(path) else {
                    return Err(refuse("has no record of what it was made from"));
                };
                if !snaps.contains_key(&d) {
                    snaps.insert(d.clone(), read_snapshot(&d).map_err(Refused)?);
                }
                let recipe_key = recipe_role(&p.step, &p.output);
                let want = format!("sha256:{}", p.recipe);
                let held = match snaps.get(&d).and_then(|m| m.get(&recipe_key)) {
                    Some(v) => Some(v.clone()),
                    None => record_snapshot(&d, &recipe_key, &want).map_err(Refused)?,
                };
                if held.is_some_and(|h| h != want) {
                    return Err(refuse(
                        "was made before OwnGenome kept receipts, and its step has changed since (other images or another og)",
                    ));
                }
                // The indexes beside the sources (`role#.bai`) are evidence,
                // checked with their file below, not lineage.
                let mut snap: BTreeMap<String, String> = snaps
                    .get(&d)
                    .into_iter()
                    .flatten()
                    .filter(|(k, _)| !k.starts_with("recipe/") && !k.contains('#'))
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect();
                let side_snap: BTreeMap<String, String> = snaps
                    .get(&d)
                    .into_iter()
                    .flatten()
                    .filter(|(k, _)| k.contains('#'))
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect();
                let side_now = |jp: &Path, label: &str| -> Option<String> {
                    sidecar_names(jp)
                        .into_iter()
                        .find(|(l, _)| l == label)
                        .filter(|(_, s)| s.is_file())
                        .and_then(|(_, s)| digest(&s, memo).ok())
                        .map(|d| format!("sha256:{}", d.sha256))
                };
                for (j, g) in self.inputs.iter().zip(&found) {
                    let Some((jp, jcontent, _)) = g else {
                        continue;
                    };
                    // The resources the consumer reads now must be the ones
                    // of the upgrade: ClinVar B does not vouch for a result
                    // from before receipts made with ClinVar A.
                    if j.kind == Kind::Resource {
                        let held = self.genome.as_ref().and_then(|g| {
                            snaps
                                .get(g)
                                .and_then(|m| m.get(&resource_role(&j.role, jp)))
                        });
                        if let Some(v) = held
                            && v != jcontent
                        {
                            return Err(refuse(&format!(
                                "was made before OwnGenome kept receipts, and {} ({}) is not the file it was when OwnGenome was upgraded, so it may have been made from the old one",
                                shown(jp),
                                j.role
                            )));
                        }
                        let res = resource_role(&j.role, jp);
                        if let Some(g) = &self.genome
                            && let Some(m) = snaps.get(g)
                        {
                            for (label, side) in sidecar_names(jp) {
                                if side_since_upgrade(
                                    m.get(&format!("{res}#{label}")).map(String::as_str),
                                    side_now(jp, &label).as_deref(),
                                    stamps.as_ref().is_some_and(|st| st.had(&side)),
                                )
                                .is_some()
                                {
                                    return Err(refuse(&format!(
                                        "was made before OwnGenome kept receipts, and {} beside {} ({}) is not the file it was when OwnGenome was upgraded",
                                        shown(&side),
                                        shown(jp),
                                        j.role
                                    )));
                                }
                            }
                        }
                        continue;
                    }
                    if j.kind != Kind::Input || j.group != i.group {
                        continue;
                    }
                    match snap.get_mut(&j.role) {
                        None => {
                            return Err(refuse(&format!(
                                "was made before OwnGenome kept receipts, and {} ({}) has been made again since, so nothing shows which one it was made from",
                                shown(jp),
                                j.role
                            )));
                        }
                        Some(v) if v == UNKNOWN => {
                            return Err(refuse(&format!(
                                "was made before OwnGenome kept receipts, and {} ({}) was not there, or was another file, when OwnGenome was upgraded, so nothing shows which one it was made from",
                                shown(jp),
                                j.role
                            )));
                        }
                        // The same bytes as at the upgrade, whether adopted
                        // or made again byte for byte; other bytes conflict
                        // below.
                        Some(_) => {}
                    }
                    for (label, side) in sidecar_names(jp) {
                        if side_since_upgrade(
                            side_snap
                                .get(&format!("{}#{label}", j.role))
                                .map(String::as_str),
                            side_now(jp, &label).as_deref(),
                            stamps.as_ref().is_some_and(|st| st.had(&side)),
                        )
                        .is_some()
                        {
                            return Err(refuse(&format!(
                                "was made before OwnGenome kept receipts, and {} beside {} ({}) is not the file it was when OwnGenome was upgraded",
                                shown(&side),
                                shown(jp),
                                j.role
                            )));
                        }
                    }
                }
                for (k, v) in &snap {
                    add(qualify(k), v.clone(), origin(false))?;
                }
                legacy = true;
            }
            add(q.clone(), id.clone(), origin(true))?;
            if let Some(r) = receipt {
                legacy |= r.is_legacy();
                for (k, v) in &r.lineage {
                    add(qualify(k), v.clone(), origin(false))?;
                }
            }
            // An index the run writes itself (`bcftools index` of its
            // input) is its output, not its input.
            // An index adopted from before the upgrade is legacy, and so is
            // what is read through it.
            for (label, side) in sidecars(path)
                .into_iter()
                .filter(|(_, s)| !self.outputs.iter().any(|(_, o)| o == s))
            {
                let (sid, sreceipt) = identify(&side, memo).map_err(|e| {
                    Refused(format!(
                        "ERROR: cannot read {} (beside {}): {e}",
                        shown(&side),
                        i.role
                    ))
                })?;
                legacy |= sreceipt.is_some_and(|r| r.is_legacy());
                inputs.insert(format!("{q}#{label}"), Some(sid));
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
            changed_since_upgrade,
            legacy,
        })
    }

    /// The key of the inputs as they are now: take it before the tool runs
    /// and give it to [`Action::seal`] after, so an input replaced while the
    /// tool ran is never recorded as what the output was made from.
    pub fn token(&self) -> Result<String, Refused> {
        Ok(self.resolve()?.key)
    }

    /// Whether every output on disk is the one these inputs make. A refusal
    /// when the inputs disagree with each other or a required input has no
    /// receipt.
    pub fn hit(&self) -> Result<Hit, Refused> {
        self.hit_token().map(|(h, _)| h)
    }

    /// [`Action::hit`], and the [`Action::token`] of the inputs it checked.
    pub fn hit_token(&self) -> Result<(Hit, String), Refused> {
        self.hit_detail().map(|(h, k, _)| (h, k))
    }

    /// [`Action::hit_token`], and on a hit whether the outputs are legacy:
    /// adopted, or made from a legacy input. A legacy output whose inputs
    /// are all verified now misses, so the step runs and its receipt is
    /// verified too.
    pub fn hit_detail(&self) -> Result<(Hit, String, bool), Refused> {
        let r = self.resolve()?;
        let hit = self.outputs_match(&r.key);
        if hit != Hit::Hit {
            return Ok((hit, r.key, false));
        }
        let mut legacy = false;
        for (_, path) in &self.outputs {
            if let Ok(Some(rec)) = Receipt::read(path) {
                if rec.legacy && !rec.adopted && !r.legacy {
                    return Ok((
                        Hit::Miss(format!(
                            "{} was made from a legacy input that has been made again since",
                            shown(path)
                        )),
                        r.key,
                        false,
                    ));
                }
                legacy |= rec.is_legacy();
            }
        }
        Ok((Hit::Hit, r.key, legacy))
    }

    /// Whether the outputs on disk are one set that one seal recorded for
    /// `key`: every receipt names the same outputs with the same digests,
    /// and every output still has its digest. Outputs from two seals of the
    /// same key (a data file from one run, its index from another) miss.
    fn outputs_match(&self, key: &str) -> Hit {
        let roles: Vec<&String> = self.outputs.iter().map(|(role, _)| role).collect();
        let mut set: Option<BTreeMap<String, FileDigest>> = None;
        for (role, path) in &self.outputs {
            if !path.exists() {
                return Hit::Miss(format!("{} does not exist", shown(path)));
            }
            let Ok(Some(rec)) = Receipt::read(path) else {
                return Hit::Miss(format!("{} has no receipt", shown(path)));
            };
            if rec.key != key {
                return Hit::Miss(format!(
                    "{} was made from other inputs or settings",
                    shown(path)
                ));
            }
            if rec.this != *role || !rec.outputs.keys().eq(sorted(&roles)) {
                return Hit::Miss(format!("{} was recorded as another output", shown(path)));
            }
            match &set {
                None => set = Some(rec.outputs.clone()),
                Some(s) if *s == rec.outputs => {}
                Some(_) => {
                    return Hit::Miss(format!(
                        "{} was recorded by another run than the other outputs",
                        shown(path)
                    ));
                }
            }
        }
        let set = set.unwrap_or_default();
        for (role, path) in &self.outputs {
            match digest(path, self.memo.as_ref()) {
                Ok(d) if Some(&d) == set.get(role) => {}
                _ => {
                    return Hit::Miss(format!("{} changed after it was made", shown(path)));
                }
            }
        }
        Hit::Hit
    }

    /// Records that the outputs on disk are the ones these inputs make.
    /// `before` is the [`Action::token`] taken before the tool ran: the
    /// inputs are read again now, and when any changed meanwhile nothing is
    /// recorded. With `adopted`, only when no output has a receipt yet: the
    /// legacy receipt of an output made before receipts existed, which the
    /// step's old check would have skipped, and only while its sources and
    /// resources are the ones the upgrade snapshot holds.
    pub fn seal(&self, before: &str, adopted: bool) -> Result<Sealed, Refused> {
        let r = self.resolve()?;
        if r.key != before {
            return Err(Refused(format!(
                "ERROR: step {}: an input changed while the step ran, so its output may come from the file as it was before.\n  Run the step again.",
                self.step
            )));
        }
        if adopted {
            // A raised number means the output's meaning changed since
            // receipts began: an output from before them is older code's.
            if r.number != 1 {
                return Ok(Sealed::NotAdopted(format!(
                    "CACHE_RECIPE is {}, so an output from before receipts was made by an older version of step {}",
                    r.number, self.step
                )));
            }
            if let Some(why) = &r.changed_since_upgrade {
                return Ok(Sealed::NotAdopted(format!(
                    "{why}, so nothing shows the output was made from it"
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
        // Legacy or verified is the seal's to decide, from the receipts of
        // what the outputs were made from: the inputs, and the workspace a
        // run resumed. No caller can make a result verified. A run of a
        // workspace kept from before the upgrade made its outputs partly
        // before it too: they count as adopted, so they stay legacy hits.
        let mut legacy = r.legacy;
        let mut adopted = adopted;
        if let Some(ws) = &self.continues {
            let (_, rec) = identify(ws, self.memo.as_ref()).map_err(|e| {
                Refused(format!(
                    "ERROR: cannot read the workspace {}: {e}",
                    shown(ws)
                ))
            })?;
            match rec {
                Some(rec) if rec.key == r.key => {
                    legacy |= rec.legacy;
                    adopted |= rec.adopted;
                }
                _ => {
                    return Err(Refused(format!(
                        "ERROR: step {}: the workspace {} has no receipt of these inputs, so nothing shows what it was configured from.\n  Delete it and run the step again.",
                        self.step,
                        shown(ws)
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
                legacy,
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

/// The message for two inputs that name different files for one lineage
/// role, or that disagree on whether there was one (`a_id` and `b_id` are
/// the ids each brought; [`ABSENT`] when an optional input was absent).
fn conflict(key: &str, a: &Origin, a_id: &str, b: &Origin, b_id: &str) -> Refused {
    let what = key.rsplit('/').next().unwrap_or(key);
    let name = |o: &Origin| {
        o.path
            .as_deref()
            .map(shown)
            .unwrap_or_else(|| "this step".into())
    };
    if a_id == ABSENT || b_id == ABSENT {
        let (without, with) = if a_id == ABSENT { (a, b) } else { (b, a) };
        return Refused(match (without.direct, with.direct) {
            (true, _) => format!(
                "ERROR: {} was made with a {what} file, but this step has none.",
                name(with)
            ),
            (_, true) => format!(
                "ERROR: {} was made without a {what} file, but this step has {}.",
                name(without),
                name(with)
            ),
            _ => format!(
                "ERROR: {} ({}) was made without a {what} file, and {} ({}) with one.",
                name(without),
                without.role,
                name(with),
                with.role
            ),
        });
    }
    let (direct, other) = if b.direct && !a.direct {
        (b, a)
    } else {
        (a, b)
    };
    if direct.direct && direct.role == what {
        return Refused(format!(
            "ERROR: {} was made from a different {what} than {}.",
            name(other),
            name(direct)
        ));
    }
    Refused(format!(
        "ERROR: {} ({}) and {} ({}) were made from different {what} files.",
        name(a),
        a.role,
        name(b),
        b.role
    ))
}
