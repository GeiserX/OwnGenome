//! A step run as the cache sees it: what it reads, by role, and what it
//! writes. [`Action::hit`] says whether the outputs on disk are the ones
//! these inputs make; [`Action::seal`] records that they are.

use crate::digest::{FileDigest, Memo, digest, is_sha256, sha256_hex, writable_dir};
use crate::receipt::{Receipt, compute_key, receipt_path, recipe_hash, sorted_images};
use crate::stage;
use crate::upgrade::Stamps;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::io;
use std::path::{Component, Path, PathBuf};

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

/// One declared thing a run reads. How it was declared ([`Kind`]) is
/// settled here, once: the role it has in the key and the lineage, where its
/// upgrade evidence lives, and whether it must come with its producer's
/// receipt. The resolver reads these fields and never the kind.
#[derive(Clone, Debug)]
struct In {
    role: String,
    group: Option<String>,
    /// The role in the key and the lineage: `res/ROLE` for a resource,
    /// `GROUP/ROLE` for a person's file in a step that reads several
    /// people's, else ROLE.
    qualified: String,
    /// Its entry in its sample folder's upgrade snapshot (ROLE, or
    /// `req/ROLE` for a required input); None for a resource, whose entry is
    /// in GENOME_DIR by role and hashed path. A person's file that is not in
    /// a sample folder is kept there too.
    sample_entry: Option<String>,
    /// Another step's output: it must carry its producer's receipt, or be a
    /// prerequisite from before receipts that the upgrade snapshot vouches for.
    required: bool,
    /// The workspace a run resumes (`--continues`): read with the inputs at
    /// the token, its receipt must carry the run's key, and it decides with
    /// them whether the outputs are legacy. Not in the key.
    workspace: bool,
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
    /// Adoption only: nothing the run reads is known to have changed, and
    /// for something nothing says what it was. No receipt was written, so
    /// no hit and no reader ever takes the output for verified; whether it
    /// stays is for the step's own check from before receipts.
    Unknown(String),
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
    /// Each output: its role, its path (where readers find it) and whether
    /// the run may leave it unwritten (`--out-opt`).
    outputs: Vec<(String, PathBuf, bool)>,
    /// The staging folder's name (`--stage`): the tool writes each output
    /// into it, beside the output's own path, and the seal publishes from
    /// there only (docs/design/cache-keys.md, rule 2).
    stage: Option<String>,
    memo: Option<Memo>,
    genome: Option<PathBuf>,
    downloads: Option<PathBuf>,
    assets: Option<PathBuf>,
    /// The workspace a run resumes (a configured workflow): its receipt,
    /// sealed with the same key, decides with the inputs whether the
    /// outputs are legacy.
    continues: Option<PathBuf>,
    /// The input whose recorded mark may answer a skip ([`Action::mark`]).
    mark: Option<String>,
}

/// How a run looks at its inputs.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Look {
    /// Every file whole (or by the memo).
    Whole,
    /// For a skip: the alignment `--mark` names may be known by its mark.
    Quick,
    /// For a receipt: every file whole, and the mark of each alignment.
    Seal,
}

/// A BAM or CRAM by its name: the only files that have a mark.
fn is_alignment(p: &Path) -> bool {
    p.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("bam") || e.eq_ignore_ascii_case("cram"))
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

/// The files a tool may open beside the data file `p`, or instead of a
/// sibling, there or not, in the tools' own lookup order, each with its
/// label in the key (`.fai`, `~.csi`). A run's facts hold them all, so a
/// repaired `.fai` or a `.csi` that appears beside a keyed `.tbi` is a
/// change (docs/design/cache-keys.md, "Operating assumptions", rule 1). htslib (`hts_idx_check_local`) tries
/// `<name>.csi`, then `<stem>.csi` (the name without its last extension),
/// then the format's index the same two ways (`.bai`, `.tbi` or `.crai`);
/// the format comes from the bytes, so every one is a candidate. faidx
/// opens `<name>.fai` and `<name>.gzi`. htsjdk finds a FASTA's dictionary
/// as `<stem>.dict` (for each of its FASTA extensions, `.fa.gz` counting
/// as one), then `<name>.dict`. GRIDSS reads `<name>.dict` and writes it when it
/// is not there, so a second name with the bytes of the first counts as absent
/// (`same_dictionary`).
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
    for data in FASTA {
        if let Some(stem) = name
            .strip_suffix(data)
            .and_then(|stem| stem.strip_suffix('.'))
        {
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

/// `<name>.dict` with the bytes of `<stem>.dict` tells no tool anything that the
/// first does not. Step 04b makes that copy for GRIDSS, and it must not make the
/// other callers run again. The facts of one input start at `from`. Without its path the
/// fact asks nothing of the upgrade record either.
fn same_dictionary(facts: &mut [Fact], from: usize) {
    let id = |facts: &[Fact], label: &str| {
        facts[from..]
            .iter()
            .position(|f| f.beside.is_some() && f.role.ends_with(label))
            .map(|n| (from + n, facts[from + n].id.clone()))
    };
    if let (Some((_, Some(first))), Some((n, Some(second)))) =
        (id(facts, "#~.dict"), id(facts, "#.dict"))
        && first == second
    {
        let f = &mut facts[n];
        f.id = None;
        f.path = None;
        f.receipt = None;
        f.receipt_invalid = false;
    }
}

/// htsjdk's FileExtensions.FASTA, compressed names first.
const FASTA: &[&str] = &[
    "fasta.gz", "fas.gz", "fa.gz", "fna.gz", "txt.gz", "fasta", "fas", "fa", "fna", "txt",
];

/// The data files an index named by the stem form is of, by the index's
/// extension. The name alone does not say it: `S1.bai` is of `S1.bam`, never
/// of `S1.cram`.
const STEM_INDEXES: &[(&str, &[&str])] = &[
    ("csi", &["bam", "bcf", "gz", "bgz"]),
    ("bai", &["bam"]),
    ("tbi", &["gz", "bgz"]),
    ("crai", &["cram"]),
    ("dict", FASTA),
];

const EXTERNAL: &str = "outside the genome and downloads folders has no upgrade record";
const NO_RECORD: &str = "has no record of what it was when OwnGenome was upgraded";
/// A shipped file that is still the one of the releases without receipts.
const SHIPPED: &str =
    "shipped with OwnGenome has no record of what it was when the old output was made";
const OTHER_SHIPPED: &str = "shipped with OwnGenome is not known from a release without receipts";

/// Whether `why` ([`Action::migration`]) says that nothing is known, as
/// against a change that is.
fn unknown(why: &str) -> bool {
    why == SHIPPED || why == NO_RECORD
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

/// One thing a run reads, as its token sees it: a declared file, the
/// absence of an optional one, or an index beside a declared file (there or
/// not). Every kind of input becomes facts the same way, and one decision
/// over the list serves the hit, adoption, a prerequisite from before
/// receipts and the seal.
struct Fact {
    /// The declaration it comes from.
    of: usize,
    /// The role in the key: the qualified role, with `#` and the label for
    /// an index beside the file.
    role: String,
    /// For an index: its label and the file it is beside.
    beside: Option<PathBuf>,
    path: Option<PathBuf>,
    /// `sha256:` and the digest; None when it is not there.
    id: Option<String>,
    /// The receipt that records these bytes.
    receipt: Option<Receipt>,
    /// A receipt is there but does not record these bytes (the file was
    /// changed after its step recorded it, or the receipt is damaged).
    receipt_invalid: bool,
    /// Its entry in the upgrade snapshot: the folder and the entry's name.
    at: Option<(PathBuf, String)>,
    /// What the snapshot holds for it (recorded now when it is first seen).
    held: Option<String>,
    /// What happened to it since the upgrade; None when it is the file of
    /// the upgrade, or was not there then and is not now.
    since: Option<&'static str>,
    /// It was not read: its mark is the one a receipt of the outputs holds,
    /// so `id` is the digest of that receipt.
    quick: bool,
}

impl Fact {
    /// How the token sees where the bytes come from: no receipt, or a
    /// receipt that is adopted, legacy or verified, with its key.
    fn provenance(&self) -> String {
        match &self.receipt {
            None if self.receipt_invalid => "invalid\t-".to_owned(),
            None => "-\t-".to_owned(),
            Some(r) if r.adopted => format!("adopted\t{}", r.key),
            Some(r) if r.legacy => format!("legacy\t{}", r.key),
            Some(r) => format!("verified\t{}", r.key),
        }
    }
}

/// The inputs as found on disk: the key's inputs and the lineage.
struct Resolved {
    key: String,
    /// The key of what the run reads, as it reads it: every fact's role,
    /// bytes and provenance. A seal refuses when it differs from the one
    /// taken before the tool ran.
    token: String,
    number: u64,
    recipe: String,
    inputs: BTreeMap<String, Option<String>>,
    lineage: BTreeMap<String, String>,
    /// The migration decision for an output made before receipts
    /// ([`Action::migration`]): why one of the facts it rests on is not the
    /// file of the upgrade, or None.
    not_of_upgrade: Option<(String, bool)>,
    /// A required file the token found absent: no hit and no seal without it.
    missing: Option<Refused>,
    /// An input is legacy (adopted, made from a legacy file, or a
    /// prerequisite from before receipts): what is made from it is too.
    legacy: bool,
    /// The workspace the run resumes was adopted from before the upgrade:
    /// its outputs were made partly before it, so they count as adopted.
    adopted: bool,
    /// What the token saw of each declared file (by its qualified role) and
    /// of each index beside one (`ROLE#LABEL`): there or not.
    presence: Vec<(String, bool)>,
    empty: Vec<String>,
    /// The inputs known by their mark only, not read.
    quick: Vec<String>,
    /// The marks for the receipt ([`Look::Seal`]).
    marks: BTreeMap<String, String>,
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
    with_receipt(path, &digest(path, memo)?)
}

/// The id of the file at `path`, whose digest is `d`, and its receipt.
fn with_receipt(path: &Path, d: &FileDigest) -> std::io::Result<(String, Option<Receipt>)> {
    let id = format!("sha256:{}", d.sha256);
    match Receipt::read(path)? {
        Some(r) if r.outputs.get(&r.this) == Some(d) => Ok((id, Some(r))),
        _ => Ok((id, None)),
    }
}

impl Action {
    /// Lets a skip know the BAM or CRAM declared as `role` by its mark
    /// ([`crate::digest::mark`]) where og keeps no memo and so would read it
    /// whole each time. `og cache token` and [`Action::skip`] say
    /// when they did; no other call uses it, and no seal takes such a token.
    pub fn mark(mut self, role: Option<&str>) -> Self {
        self.mark = role.map(str::to_owned);
        self
    }

    /// Whether `role` is a plain input of the run, the only kind with a mark.
    pub(crate) fn declares_input(&self, role: &str) -> bool {
        self.inputs
            .iter()
            .any(|i| i.role == role && Self::may_have_mark(i))
    }

    fn may_have_mark(i: &In) -> bool {
        i.sample_entry.is_some() && !i.required && !i.workspace
    }

    /// Whether og reads the alignment `p` whole at each check.
    fn has_mark(&self, i: &In, p: &Path) -> bool {
        Self::may_have_mark(i) && is_alignment(p) && !self.memo.as_ref().is_some_and(|m| m.keeps(p))
    }

    /// The digest an alignment had when the outputs were made, when it still
    /// has the mark it had then. None means that it has to be read. A run
    /// that reads another step's output, or resumes a workspace, always reads
    /// it: what vouches for those rests on the bytes.
    fn known_by_mark(&self, i: &In, p: &Path) -> Option<FileDigest> {
        if self.mark.as_ref() != Some(&i.role)
            || !self.has_mark(i, p)
            || self.continues.is_some()
            || self.inputs.iter().any(|i| i.required)
        {
            return None;
        }
        let rec = self
            .outputs
            .iter()
            .find_map(|(_, o, _)| Receipt::read(o).ok().flatten())?;
        let had = rec.marks.get(&i.qualified)?;
        let sha256 = rec.inputs.get(&i.qualified)?.as_deref()?;
        let sha256 = sha256.strip_prefix("sha256:")?.to_owned();
        let size = had.split(' ').next()?.parse().ok()?;
        (crate::digest::mark(p).ok()?.as_ref() == Some(had)).then_some(FileDigest { sha256, size })
    }

    /// A run of `step` whose `CACHE_RECIPE` is `recipe`.
    pub fn new(step: &str, recipe: &str) -> Self {
        Action {
            step: step.to_owned(),
            recipe: recipe.to_owned(),
            assets: crate::upgrade::shipped_assets(),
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

    /// The checkout's shipped assets. Embedders that supply their own
    /// installation root must set this before the first token.
    pub fn assets_dir(mut self, dir: &Path) -> Self {
        self.assets = Some(dir.to_path_buf());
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
        let qualified = match (kind, group) {
            (Kind::Resource, _) => format!("res/{role}"),
            (_, Some(g)) => format!("{g}/{role}"),
            (_, None) => role.to_owned(),
        };
        self.inputs.push(In {
            role: role.to_owned(),
            group: group.map(str::to_owned),
            qualified,
            sample_entry: match kind {
                Kind::Input => Some(role.to_owned()),
                Kind::Require => Some(format!("req/{role}")),
                Kind::Resource => None,
            },
            required: kind == Kind::Require,
            workspace: false,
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
        self.outputs.push((role.to_owned(), named(path), false));
        self
    }

    /// An output the run may leave unwritten: a run that writes none
    /// withdraws the earlier one, and a hit needs it there exactly when the
    /// seal recorded it.
    pub fn output_opt(mut self, role: &str, path: &Path) -> Self {
        self.outputs.push((role.to_owned(), named(path), true));
        self
    }

    /// The tool writes the outputs into the staging folder `name` beside
    /// each one ([`Action::staged`]). Set this before [`Action::token`] so the
    /// token can create the folders and bind them to the run.
    pub fn stage(mut self, name: Option<&str>) -> Self {
        self.stage = name.map(str::to_owned);
        self
    }

    /// The published and working paths for each output of a staged run.
    pub fn staged_outputs(&self) -> impl Iterator<Item = (&Path, PathBuf)> {
        self.outputs.iter().filter_map(|(_, path, _)| {
            self.stage
                .as_deref()
                .map(|name| (path.as_path(), Self::staged(path, name)))
        })
    }

    fn redo(&self, role: &str) -> String {
        match self.hints.get(role) {
            Some(h) => format!("\n  Run {h} again, then this step."),
            None => "\n  Run the step that writes it again, then this step.".to_owned(),
        }
    }

    /// Where a declared file's upgrade evidence lives: in its sample folder
    /// for a person's file there (a required input under `req/`, apart from
    /// the sources a prerequisite from before receipts counts as made from);
    /// in GENOME_DIR, by role and hashed path, for a resource and for any
    /// other file under GENOME_DIR (a capture BED at its top level). A
    /// workspace has none.
    fn snapshot_at(&self, i: &In, p: &Path) -> Option<(PathBuf, String)> {
        if i.workspace {
            return None;
        }
        if let Some(e) = &i.sample_entry
            && let Some(d) = self.sample_dir(p)
        {
            return Some((d, e.clone()));
        }
        let g = self.genome.clone()?;
        (i.sample_entry.is_none() || p.starts_with(&g)).then(|| (g, resource_role(&i.role, p)))
    }

    /// A fact as the user knows it: its file, and the role it is read in.
    fn fact_shown(&self, f: &Fact) -> String {
        let role = &self.inputs[f.of].role;
        let p = f.path.as_deref().map(shown).unwrap_or_default();
        match &f.beside {
            Some(b) => format!("{p} beside {} ({role})", shown(b)),
            None => format!("{p} ({role})"),
        }
    }

    /// The run's inputs as one observed list, and one decision over it.
    ///
    /// Every declared thing the run reads becomes facts the same way, at
    /// once: each declared file (or the absence of an optional one), each
    /// index a tool may open beside it (there or not), and the workspace a
    /// run resumes. Each fact carries its bytes, the receipt that vouches for
    /// them and its upgrade evidence. Then one pass merges what every fact
    /// says it was made from into the lineage: its own id (or [`ABSENT`]),
    /// its receipt's lineage, or for a required input from before receipts
    /// the upgrade snapshot of its sample. Two facts that disagree refuse.
    /// The token is the hash of every fact and of the merged lineage, so a
    /// seal refuses whatever changed in between, and a hit compares the
    /// lineage each output was sealed with.
    fn resolve(&self, look: Look) -> Result<Resolved, Refused> {
        let number: u64 = self.recipe.parse().map_err(|_| {
            Refused(format!(
                "ERROR: step {}: CACHE_RECIPE must be a number, not {:?}.",
                self.step, self.recipe
            ))
        })?;
        self.outputs_apart()?;
        for i in self.inputs.iter().filter(|i| i.required) {
            if !self.producers.contains_key(&i.role) {
                return Err(Refused(format!(
                    "ERROR: step {}: the required input {} names no producer, so nothing can tell whether its step's current code made it.",
                    self.step, i.role
                )));
            }
        }
        // Take the upgrade baseline before reading even the first declared
        // input.
        let stamps: Option<Stamps> = match &self.genome {
            Some(g) => {
                crate::upgrade::load_or_record(g, self.downloads.as_deref()).map_err(Refused)?
            }
            None => None,
        };
        let memo = self.memo.as_ref();
        // A file's bytes and its receipt evidence, read once here: a
        // receipt that records these bytes, none, or one that does not.
        let evidence = |p: &Path, what: &str, d: std::io::Result<FileDigest>| {
            let (id, r) = d
                .and_then(|d| with_receipt(p, &d))
                .map_err(|e| Refused(format!("ERROR: cannot read {} ({what}): {e}", shown(p))))?;
            let invalid = r.is_none() && receipt_path(p).exists();
            Ok::<_, Refused>((id, r, invalid))
        };
        let read = |p: &Path, what: &str| evidence(p, what, digest(p, memo));
        let mut marks: BTreeMap<String, String> = BTreeMap::new();
        // The declarations: the inputs, and the workspace a run resumes.
        let workspace = self.continues.as_ref().map(|ws| In {
            role: "workspace".to_owned(),
            group: None,
            qualified: "workspace".to_owned(),
            sample_entry: None,
            required: false,
            workspace: true,
            path: Some(ws.clone()),
            optional: false,
        });
        let decls: Vec<&In> = self.inputs.iter().chain(workspace.as_ref()).collect();
        // Every declaration as facts, taken at once: the file (or its
        // absence) and each index a tool may open beside it (there or not).
        // An index the run writes itself (`bcftools index` of its input) is
        // its output, not what it reads. A workflow launcher has no index.
        let mut facts: Vec<Fact> = Vec::new();
        // A required file that is not there: the token still sees it (absent),
        // so the step can say what is missing, but no hit or seal is made
        // without it.
        let mut missing: Option<Refused> = None;
        for (n, i) in decls.iter().enumerate() {
            let by_mark = i
                .path
                .as_deref()
                .filter(|_| look == Look::Quick)
                .and_then(|p| self.known_by_mark(i, p));
            let quick = by_mark.is_some();
            let (id, receipt, receipt_invalid) = match (&i.path, by_mark) {
                (Some(p), Some(d)) => {
                    let (id, r, invalid) = evidence(p, &i.role, Ok(d))?;
                    (Some(id), r, invalid)
                }
                (Some(p), None) if p.exists() && look == Look::Seal && self.has_mark(i, p) => {
                    let whole = crate::digest::digest_and_mark(p, memo).map(|(d, mark)| {
                        marks.extend(mark.map(|m| (i.qualified.clone(), m)));
                        d
                    });
                    let (id, r, invalid) = evidence(p, &i.role, whole)?;
                    (Some(id), r, invalid)
                }
                (Some(p), None) if p.exists() => {
                    let (id, r, invalid) = read(p, &i.role)?;
                    (Some(id), r, invalid)
                }
                (Some(p), None) if i.workspace => {
                    return Err(Refused(format!(
                        "ERROR: step {}: the workspace {} the run resumes does not exist.\n  Run the step again.",
                        self.step,
                        shown(p)
                    )));
                }
                (Some(p), None) if !i.optional => {
                    missing.get_or_insert_with(|| {
                        Refused(format!(
                            "ERROR: {} ({}) does not exist.{}",
                            shown(p),
                            i.role,
                            self.redo(&i.role)
                        ))
                    });
                    (None, None, false)
                }
                _ => (None, None, false),
            };
            let at = i.path.as_deref().and_then(|p| self.snapshot_at(i, p));
            let first = facts.len();
            facts.push(Fact {
                of: n,
                role: i.qualified.clone(),
                beside: None,
                path: i.path.clone(),
                id,
                receipt,
                receipt_invalid,
                at: at.clone(),
                held: None,
                since: None,
                quick,
            });
            let Some(p) = i.path.as_ref().filter(|_| !i.workspace) else {
                continue;
            };
            for (label, side) in sidecar_names(p)
                .into_iter()
                .filter(|(_, s)| !self.is_output(s))
            {
                let (id, receipt, receipt_invalid) = if side.is_file() {
                    let (id, r, invalid) = read(&side, &format!("beside {}", i.role))?;
                    (Some(id), r, invalid)
                } else {
                    (None, None, false)
                };
                facts.push(Fact {
                    of: n,
                    role: format!("{}#{label}", i.qualified),
                    beside: Some(p.clone()),
                    path: Some(side),
                    id,
                    receipt,
                    receipt_invalid,
                    at: at
                        .as_ref()
                        .map(|(d, e)| (d.clone(), format!("{e}#{label}"))),
                    held: None,
                    since: None,
                    quick: false,
                });
            }
            same_dictionary(&mut facts, first);
        }
        // The snapshot keeps the first proven digest for each stamped input.
        let mut snaps: BTreeMap<PathBuf, BTreeMap<String, String>> = BTreeMap::new();
        for f in &mut facts {
            let Some(path) = f.path.as_deref() else {
                continue;
            };
            let input = decls[f.of];
            // The snapshot keeps digests of files that were read. A file known
            // by its mark adds none, and a skip does not ask what it was.
            if input.workspace || f.quick {
                continue;
            }
            // A shipped file came with the checkout, which was replaced
            // before the first look: what it holds now is no record of what
            // it held. Bytes that a release without receipts shipped leave
            // it open; any other bytes, and a file that is gone, do not.
            if let Some(assets) = self.assets.as_deref()
                && let Ok(relative) = path.strip_prefix(assets)
            {
                if let Some(held) = stamps.as_ref().and_then(|st| st.asset(relative)) {
                    f.held = held.map(str::to_owned);
                    f.since = side_since_upgrade(held, f.id.as_deref(), held.is_some());
                    if f.id.is_some() && held.is_none() {
                        f.since = Some("was added after the upgrade");
                    }
                    continue;
                }
                f.since = match &f.id {
                    Some(id) if crate::upgrade::released(assets, relative, id) => Some(SHIPPED),
                    None if f.beside.is_some() => None,
                    _ => Some(OTHER_SHIPPED),
                };
                continue;
            }
            // An unset optional role names no file. A custom path, even
            // when absent today, has no record of what was there before.
            if input.sample_entry.is_none() && (f.id.is_some() || f.beside.is_none()) {
                let in_roots = self.genome.as_ref().is_some_and(|g| {
                    path.starts_with(g)
                        || self.downloads.as_ref().is_some_and(|d| path.starts_with(d))
                });
                if !in_roots {
                    f.since = Some(EXTERNAL);
                    continue;
                }
            }
            let Some((d, entry)) = &f.at else { continue };
            if !snaps.contains_key(d) {
                snaps.insert(d.clone(), read_snapshot(d).map_err(Refused)?);
            }
            let held = match (snaps.get(d).and_then(|m| m.get(entry)), &f.id) {
                (Some(v), _) => Some(v.clone()),
                (None, Some(c)) => {
                    let value = if stamps.as_ref().is_some_and(|st| st.kept(path)) {
                        c
                    } else {
                        UNKNOWN
                    };
                    record_snapshot(d, entry, value).map_err(Refused)?
                }
                _ => None,
            };
            if let (Some(h), Some(m)) = (&held, snaps.get_mut(d)) {
                m.insert(entry.clone(), h.clone());
            }
            let had = stamps.as_ref().is_some_and(|st| st.had(path));
            let unlisted = stamps.as_ref().is_some_and(|st| st.unlisted(path));
            f.since = if f.id.is_none() && held.is_none() && unlisted {
                Some(NO_RECORD)
            } else {
                side_since_upgrade(held.as_deref(), f.id.as_deref(), had)
            };
            f.held = held;
        }
        let not_of_upgrade = self.migration(&facts, false).map(|(g, why)| {
            let what = if why == EXTERNAL {
                "a custom resource"
            } else if g.beside.is_some() {
                "an index"
            } else if decls[g.of].sample_entry.is_none() {
                "a resource"
            } else {
                "an input"
            };
            (format!("{what} {why}."), unknown(why))
        });
        // One decision over the list.
        let mut inputs = BTreeMap::new();
        let mut legacy = false;
        let mut adopted = false;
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
        for f in &facts {
            let i = decls[f.of];
            let Some(id) = &f.id else {
                // Declared and absent, or no index there: in the lineage, so
                // a reader with the file and one without it never agree
                // (an index too: a result made through no `.bai` and a
                // reader that now has one differ). In the key only when
                // declared; an index that appears changes the key anyway.
                if f.beside.is_none() {
                    inputs.insert(f.role.clone(), None);
                }
                add(
                    f.role.clone(),
                    ABSENT.to_owned(),
                    Origin {
                        path: None,
                        role: i.role.clone(),
                        direct: true,
                    },
                )?;
                continue;
            };
            let Some(path) = f.path.as_deref() else {
                continue;
            };
            let origin = |direct| Origin {
                path: Some(path.to_path_buf()),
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
            // The workspace's own bytes are in the token, not the lineage: a
            // later hit reads the outputs without it, and its receipt's
            // lineage (below) is what it was configured from.
            if !i.workspace {
                add(f.role.clone(), id.clone(), origin(true))?;
            }
            // A required input is its producer's, as its step runs now: by
            // its receipt, or, made before receipts, by the upgrade
            // snapshot of its sample.
            if i.required && f.beside.is_none() {
                let p = &self.producers[&i.role];
                match &f.receipt {
                    Some(r) => {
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
                    None => {
                        let migration = self.migration(&facts, true);
                        if let Some((_, EXTERNAL)) = migration {
                            return Err(Refused(format!(
                                "ERROR: a custom resource {EXTERNAL}. Run the prerequisite step again."
                            )));
                        }
                        let d = self.sample_dir(path);
                        if let Some((g, _)) = migration
                            && let Some(root) = &self.assets
                            && g.path.as_ref().is_some_and(|p| p.starts_with(root))
                        {
                            return Err(Refused(
                                "ERROR: shipped assets cannot verify an old prerequisite. Run the prerequisite step again.".into()
                            ));
                        }
                        let snapshot = self.before_receipts(f, d.as_deref(), migration, &mut snaps);
                        for (k, v) in snapshot.map_err(|why| refuse(&why))? {
                            add(qualify(&k), v, origin(false))?;
                        }
                        legacy = true;
                    }
                }
            }
            // What the bytes were made from, by the receipt that vouches for
            // them: a data file, an index beside one, or the workspace.
            if let Some(r) = &f.receipt {
                legacy |= r.is_legacy();
                adopted |= i.workspace && r.adopted;
                for (k, v) in &r.lineage {
                    add(qualify(k), v.clone(), origin(false))?;
                }
            }
            if !i.workspace {
                inputs.insert(f.role.clone(), Some(id.clone()));
            }
        }
        let recipe = recipe_hash(number, &self.images, self.og.as_deref());
        let key = compute_key(&self.step, &recipe, &self.params, &inputs);
        // A resumed workspace counts only with a receipt of this run's key:
        // configured from these inputs, images and settings.
        if let Some(f) = facts.iter().find(|f| decls[f.of].workspace)
            && f.receipt.as_ref().is_none_or(|r| r.key != key)
        {
            return Err(Refused(format!(
                "ERROR: step {}: the workspace {} has no receipt of these inputs, so nothing shows what it was configured from.\n  Delete it and run the step again.",
                self.step,
                f.path.as_deref().map(shown).unwrap_or_default()
            )));
        }
        let lineage: BTreeMap<String, String> =
            lineage.into_iter().map(|(k, (v, _))| (k, v)).collect();
        // The token: every fact's role, bytes and provenance, and the
        // lineage they bring, in one order.
        let mut lines: Vec<String> = facts
            .iter()
            .filter(|f| f.id.is_some() || f.beside.is_none())
            .map(|f| {
                format!(
                    "{}\t{}\t{}\n",
                    f.role,
                    f.id.as_deref().unwrap_or(ABSENT),
                    f.provenance()
                )
            })
            .chain(lineage.iter().map(|(k, v)| format!("lineage\t{k}\t{v}\n")))
            // A look that did not read a file has a token of its own, which
            // no whole look gives: a seal refuses it.
            .chain(
                facts
                    .iter()
                    .filter(|f| f.quick)
                    .map(|f| format!("marked\t{}\n", f.role)),
            )
            .collect();
        lines.sort();
        let token = sha256_hex(lines.concat().as_bytes());
        // Use the digest already observed for the token. A second stat
        // could describe a replacement that the token never saw.
        let empty_id = format!("sha256:{}", sha256_hex(b""));
        let empty = facts
            .iter()
            .filter(|f| !decls[f.of].workspace && f.id.as_ref() == Some(&empty_id))
            .map(|f| f.role.clone())
            .collect();
        let presence = facts
            .iter()
            .filter(|f| !decls[f.of].workspace)
            .map(|f| (f.role.clone(), f.id.is_some()))
            .collect();
        Ok(Resolved {
            key,
            token,
            number,
            recipe,
            inputs,
            lineage,
            not_of_upgrade,
            missing,
            legacy,
            adopted,
            presence,
            empty,
            quick: facts
                .iter()
                .filter(|f| f.quick)
                .map(|f| f.role.clone())
                .collect(),
            marks,
        })
    }

    /// The one migration decision, over the facts as the token recorded
    /// them: the first fact that cannot show it is the file of the upgrade,
    /// and why. A fact breaks it when its receipt does not record its bytes,
    /// when it changed, came or went since the upgrade, or when it is there
    /// and its snapshot holds nothing. An output made before receipts rests
    /// on every fact of its run. A prerequisite made before receipts rests on
    /// every fact too, except another step's output whose receipt records
    /// its bytes (`answered`): that one brings its own lineage, and the
    /// lineage merge refuses any disagreement with the snapshot's sources.
    /// A source counts even with a receipt: the prerequisite was made from
    /// the file of the upgrade, not from whatever was sealed there since.
    fn migration<'a>(&self, facts: &'a [Fact], answered: bool) -> Option<(&'a Fact, &'static str)> {
        let whys = facts.iter().filter_map(|g| {
            let why = if g.receipt_invalid {
                "was changed after the step that wrote it recorded it"
            } else if answered
                && g.receipt.is_some()
                && self.inputs.get(g.of).is_some_and(|i| i.required)
            {
                return None;
            } else if let Some(why) = g.since {
                why
            } else if g.at.is_some() && g.id.is_some() && g.held.is_none() {
                NO_RECORD
            } else {
                return None;
            };
            Some((g, why))
        });
        // A known change decides over whatever is only unknown.
        let (open, known): (Vec<_>, Vec<_>) = whys.partition(|(_, why)| unknown(why));
        known.into_iter().chain(open).next()
    }

    /// The lineage of the required input `f`, made before receipts existed:
    /// it counts as made from its sample's sources as the upgrade snapshot
    /// holds them, with the resources of the upgrade, by the producer recipe
    /// the snapshot recorded. Its own receipt file must be absent, its
    /// producer still at recipe 1, and the migration decision
    /// ([`Action::migration`]) must find every fact it rests on the file of
    /// the upgrade. The reason to refuse when not.
    fn before_receipts(
        &self,
        f: &Fact,
        d: Option<&Path>,
        migration: Option<(&Fact, &'static str)>,
        snaps: &mut BTreeMap<PathBuf, BTreeMap<String, String>>,
    ) -> Result<Vec<(String, String)>, String> {
        let p = &self.producers[&self.inputs[f.of].role];
        if f.receipt_invalid {
            return Err("was changed after the step that wrote it recorded it".into());
        }
        if p.number != 1 {
            return Err(
                "was made before OwnGenome kept receipts, by an older version of its step".into(),
            );
        }
        let Some(d) = d else {
            return Err("has no record of what it was made from".into());
        };
        if !snaps.contains_key(d) {
            snaps.insert(d.to_path_buf(), read_snapshot(d)?);
        }
        let recipe_key = recipe_role(&p.step, &p.output);
        let want = format!("sha256:{}", p.recipe);
        let held = match snaps.get(d).and_then(|m| m.get(&recipe_key)) {
            Some(v) => Some(v.clone()),
            None => record_snapshot(d, &recipe_key, &want)?,
        };
        if held.is_some_and(|h| h != want) {
            return Err("was made before OwnGenome kept receipts, and its step has changed since (other images or another og)".into());
        }
        if let Some((g, why)) = migration {
            return Err(format!(
                "was made before OwnGenome kept receipts, and {} {why}, so nothing shows which one it was made from",
                self.fact_shown(g)
            ));
        }
        // The snapshot's sources: each source file and the indexes beside
        // it, as first seen. Producer recipes and required inputs are
        // recorded there too, and are not sources.
        Ok(snaps
            .get(d)
            .into_iter()
            .flatten()
            .filter(|(k, _)| !k.starts_with("recipe/") && !k.starts_with("req/"))
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect())
    }

    fn staged_token(&self, input: String) -> Result<String, Refused> {
        let Some(name) = self.stage.as_deref() else {
            return Ok(input);
        };
        stage::prepare(&self.checked_dirs(name)?, &input)
    }

    /// The key of the inputs as they are now: take it before the tool runs
    /// and give it to [`Action::seal`] after, so an input replaced while the
    /// tool ran is never recorded as what the output was made from.
    pub fn token(&self) -> Result<String, Refused> {
        self.staged_token(self.resolve(Look::Whole)?.token)
    }

    /// [`Action::token`], and what it saw of each declared file and each
    /// index beside one: its role (`ROLE#LABEL` for an index) and whether it
    /// was there. A step builds its arguments from this, so they and the key
    /// come from one look at the disk.
    pub fn token_presence(&self) -> Result<(String, Vec<(String, bool)>), Refused> {
        let r = self.resolve(Look::Whole)?;
        Ok((self.staged_token(r.token)?, r.presence))
    }

    /// The CLI also distinguishes an empty file from a missing one, and
    /// names each input the look knew by its mark.
    pub(crate) fn token_listing(&self, presence: bool) -> Result<String, Refused> {
        let r = self.resolve(Look::Quick)?;
        let mut text = format!("{}\n", self.staged_token(r.token)?);
        for role in &r.quick {
            text.push_str(&format!("marked {role}\n"));
        }
        if presence {
            for (role, there) in r.presence {
                let word = if there { "present" } else { "absent" };
                text.push_str(&format!("{word} {role}\n"));
            }
            for role in r.empty {
                text.push_str(&format!("empty {role}\n"));
            }
        }
        Ok(text)
    }

    /// Whether every output on disk is the one these inputs make. A refusal
    /// when the inputs disagree with each other or a required input has no
    /// receipt.
    pub fn hit(&self) -> Result<Hit, Refused> {
        self.hit_detail().map(|(h, _, _)| h)
    }

    /// [`Action::hit`] and the token of the inputs it checked. On a miss,
    /// prepare the requested staging folders as [`Action::token`] does.
    pub fn hit_token(&self) -> Result<(Hit, String), Refused> {
        let (hit, input, _) = self.hit_detail()?;
        let token = if hit == Hit::Hit {
            input
        } else {
            self.staged_token(input)?
        };
        Ok((hit, token))
    }

    /// A read-only check, the input token without staging, and on a hit
    /// whether the outputs are legacy:
    /// adopted, or made from a legacy input. A legacy output whose inputs
    /// are all verified now misses, so the step runs and its receipt is
    /// verified too.
    pub fn hit_detail(&self) -> Result<(Hit, String, bool), Refused> {
        self.hit_by(self.resolve(Look::Whole)?)
    }

    /// [`Action::hit_detail`] for a step that only wants to skip, and the
    /// inputs it knew by their mark ([`Action::mark`]). A hit that names one
    /// says that the outputs were made from a file with that mark, not that
    /// its bytes were checked.
    pub fn skip(&self) -> Result<(Hit, String, bool, Vec<String>), Refused> {
        let mut r = self.resolve(Look::Quick)?;
        let quick = std::mem::take(&mut r.quick);
        let (hit, token, legacy) = self.hit_by(r)?;
        Ok((hit, token, legacy, quick))
    }

    fn hit_by(&self, r: Resolved) -> Result<(Hit, String, bool), Refused> {
        if let Some(m) = r.missing {
            return Err(m);
        }
        let hit = self.outputs_match(&r.key);
        if hit != Hit::Hit {
            return Ok((hit, r.token, false));
        }
        // An output made from inputs as they are now, whose inputs are now
        // legacy, is legacy too.
        let mut legacy = r.legacy;
        for (_, path, _) in &self.outputs {
            if let Ok(Some(rec)) = Receipt::read(path) {
                // What the inputs were made from is part of what the output
                // was made from: an input made again from other sources,
                // with the same bytes and key, misses.
                if rec.lineage != r.lineage {
                    return Ok((
                        Hit::Miss(
                            "an output was made from inputs whose own sources have changed since"
                                .into(),
                        ),
                        r.token,
                        false,
                    ));
                }
                if rec.legacy && !rec.adopted && !r.legacy {
                    return Ok((
                        Hit::Miss(
                            "an output was made from a legacy input that has been made again since"
                                .into(),
                        ),
                        r.token,
                        false,
                    ));
                }
                legacy |= rec.is_legacy();
            }
        }
        Ok((Hit::Hit, r.token, legacy))
    }

    /// Whether the outputs on disk are one set that one seal recorded for
    /// `key`: every receipt names the same outputs with the same digests,
    /// every output still has its digest, and an optional output is there
    /// exactly when the seal recorded it. Outputs from two seals of the same
    /// key (a data file from one run, its index from another) miss, and so
    /// does a run that left no output at all.
    fn outputs_match(&self, key: &str) -> Hit {
        let declared: BTreeSet<&String> = self.outputs.iter().map(|(role, _, _)| role).collect();
        let mut present: BTreeSet<&String> = BTreeSet::new();
        let mut set: Option<BTreeMap<String, FileDigest>> = None;
        for (role, path, optional) in &self.outputs {
            if !path.exists() {
                if *optional {
                    continue;
                }
                return Hit::Miss("an output does not exist".into());
            }
            present.insert(role);
            let Ok(Some(rec)) = Receipt::read(path) else {
                return Hit::Miss("an output has no receipt".into());
            };
            if rec.key != key {
                return Hit::Miss("an output was made from other inputs or settings".into());
            }
            if rec.this != *role || !rec.outputs.keys().all(|k| declared.contains(k)) {
                return Hit::Miss("an output was recorded as another output".into());
            }
            match &set {
                None => set = Some(rec.outputs.clone()),
                Some(s) if *s == rec.outputs => {}
                Some(_) => {
                    return Hit::Miss(
                        "an output was recorded by another run than the other outputs".into(),
                    );
                }
            }
        }
        let Some(set) = set else {
            return Hit::Miss("the step has no output".into());
        };
        for (role, path, _) in &self.outputs {
            if present.contains(role) != set.contains_key(role) {
                return Hit::Miss("the set of outputs has changed".into());
            }
            if !present.contains(role) {
                continue;
            }
            match digest(path, self.memo.as_ref()) {
                Ok(d) if Some(&d) == set.get(role) => {}
                _ => {
                    return Hit::Miss("an output changed after it was made".into());
                }
            }
        }
        Hit::Hit
    }

    /// Records that the outputs these inputs make are the ones readers
    /// find. `before` is the [`Action::token`] taken before the tool ran:
    /// the inputs are read again now, and when any changed meanwhile nothing
    /// is recorded or published. For a fresh seal, [`Action::stage`] is required.
    /// the seal reads only the files the tool wrote there, and publishes
    /// each one to its own path by a rename on the same file system; an
    /// output the run did not write is withdrawn with its receipt, so no
    /// earlier output outlives the run. A required output the run did not
    /// write withdraws them all and refuses. With `adopted`, the outputs
    /// already in place, and only when none has a receipt yet: the legacy
    /// receipt of an output made before receipts existed, which the step's
    /// old check would have skipped, and only while every fact the run
    /// reads is the file of the upgrade. When none is known to be another
    /// file but one cannot be shown to be it, [`Sealed::Unknown`].
    pub fn seal(&self, before: &str, adopted: bool) -> Result<Sealed, Refused> {
        self.outputs_apart()?;
        if adopted {
            return self.seal_inner(before, true, None);
        }
        let name = self.stage.as_deref().ok_or_else(stage::refused)?;
        // A link in place of a staging folder, or of a file in it, names
        // files this run did not write there, and a relative one names
        // another file once it is moved: nothing is published or removed
        // through it, and the earlier outputs stay as they are.
        let dirs = self.checked_dirs(name)?;
        let linked = |p: &Path| {
            Refused(format!(
                "ERROR: step {}: {} is a symbolic link, so nothing shows that this run wrote what it names. Nothing was recorded.\n  Run the step again.",
                self.step,
                shown(p)
            ))
        };
        if let Some(d) = dirs.iter().find(|d| d.is_symlink()) {
            return Err(linked(d));
        }
        let before = stage::claim(&dirs, before)?;
        let link = dirs.iter().find_map(|d| match staged_link(d) {
            Ok(None) => None,
            Ok(Some(p)) => Some(linked(&p)),
            Err(e) => Some(Refused(format!("ERROR: cannot read {}: {e}", shown(d)))),
        });
        let result = match link {
            Some(refused) => Err(refused),
            None => self.seal_inner(before, false, Some(name)),
        };
        // The staging folders never outlive the seal: what the run wrote
        // there is published, or dropped with the run.
        for d in dirs {
            let _ = std::fs::remove_dir_all(d);
        }
        result
    }

    fn checked_dirs(&self, name: &str) -> Result<BTreeSet<PathBuf>, Refused> {
        if !stage::valid(name) || self.outputs.is_empty() {
            return Err(stage::refused());
        }
        let dirs = self.stage_dirs(name);
        if self.outputs.iter().any(|(_, p, _)| {
            p.file_name().is_none() || dirs.iter().any(|d| p.starts_with(d) || d.starts_with(p))
        }) {
            return Err(stage::refused());
        }
        Ok(dirs.into_iter().map(|d| way_here(&d, false).end).collect())
    }

    /// Where the tool writes `final_path` for the staging folder `name`.
    pub fn staged(final_path: &Path, name: &str) -> PathBuf {
        let dir = final_path.parent().unwrap_or(Path::new("."));
        let file = final_path.file_name().unwrap_or_default();
        dir.join(name).join(file)
    }

    fn stage_dirs(&self, name: &str) -> BTreeSet<PathBuf> {
        self.outputs
            .iter()
            .map(|(_, p, _)| p.parent().unwrap_or(Path::new(".")).join(name))
            .collect()
    }

    /// Removes an output and its receipt: the receipt first, so a reader
    /// never finds the receipt of a file that is gone.
    fn withdraw(path: &Path) -> std::io::Result<()> {
        remove_any(&receipt_path(path))?;
        remove_any(path)
    }

    /// Whether `p` is an output of the run, however either is written.
    fn is_output(&self, p: &Path) -> bool {
        let at = way_here(p, false).end;
        let mut outputs = self.outputs.iter().map(|(_, o, _)| o);
        outputs.any(|o| o == p || way_here(o, false).end == at)
    }

    /// Refuses outputs that publishing would mix up or lose. A receipt names
    /// an output by its role and sits beside its file, so neither may stand
    /// for two outputs. Publishing an output removes what was there, so an
    /// output needs a name of its own and no `..` (that is the folder above),
    /// except in GENOME_DIR as the person set it. Nothing the run reads,
    /// writes or stages may be in an output, or be reached through it.
    fn outputs_apart(&self) -> Result<(), Refused> {
        let refuse = |why: String| Err(Refused(format!("ERROR: step {}: {why}.", self.step)));
        let mut at: Vec<(&str, &Path, Way)> = Vec::new();
        for (role, path, _) in &self.outputs {
            let genome = self.genome.as_deref();
            let own = genome.and_then(|g| path.strip_prefix(g).ok());
            let own = own.unwrap_or(path);
            let as_given = path.display().to_string();
            if own.components().any(|c| c == Component::ParentDir) {
                return refuse(format!(
                    "the output {role} has \"..\" in its path, which only GENOME_DIR itself may have: {as_given:?}"
                ));
            }
            if own.file_name().is_none() {
                return refuse(format!(
                    "the output {role} has no name of its own: {as_given:?}"
                ));
            }
            let w = way_here(path, false);
            if let Some((r, p, _)) = at.iter().find(|(r, _, o)| r == role || o.end == w.end) {
                return refuse(format!(
                    "two outputs share a role or a file: {} ({r}) and {} ({role})",
                    shown(p),
                    shown(path)
                ));
            }
            at.push((role, path, w));
        }
        let stages = self.stage.iter().flat_map(|name| self.stage_dirs(name));
        let stages: Vec<(PathBuf, Way)> = stages
            .map(|d| {
                let w = way_here(&d, false);
                (d, w)
            })
            .collect();
        // An input may be an output too (the run rewrites it).
        let read = self.inputs.iter().filter_map(|i| i.path.as_deref());
        let read: Vec<(&Path, Way)> = read
            .chain(self.continues.as_deref())
            .filter(|p| !self.is_output(p))
            .map(|p| (p, way_here(p, true)))
            .collect();
        for (role, path, own) in &at {
            let others = at
                .iter()
                .filter(|(r, _, _)| r != role)
                .map(|(_, p, w)| (*p, w));
            let mut all = others
                .chain(stages.iter().map(|(p, w)| (p.as_path(), w)))
                .chain(
                    read.iter()
                        .filter(|(_, w)| w.end != own.end)
                        .map(|(p, w)| (*p, w)),
                );
            if let Some((p, _)) = all.find(|(_, w)| w.through.contains(&own.end)) {
                return refuse(format!(
                    "the output {} ({role}) holds {}, which publishing it would remove",
                    shown(path),
                    shown(p)
                ));
            }
        }
        Ok(())
    }

    /// Removes the indexes a tool may open with the output `path`. An
    /// earlier run, or a person, made them of the file that was there, so
    /// they go before it is replaced or withdrawn. An index that is an output
    /// itself has its own rule. A stem form (`S1.dict` of the output `S1.fa`)
    /// stays while another file it may be of (`S1.fasta`) is there.
    fn withdraw_indexes(&self, path: &Path) -> std::io::Result<()> {
        let declared = |p: &Path| self.is_output(p);
        for (label, side) in sidecar_names(path) {
            if declared(&side) {
                continue;
            }
            if let Some(ext) = label.strip_prefix("~.") {
                let of: Vec<PathBuf> = STEM_INDEXES
                    .iter()
                    .filter(|(e, _)| *e == ext)
                    .flat_map(|(_, exts)| exts.iter().map(|e| side.with_extension(e)))
                    .collect();
                let another = |p: &PathBuf| p != path && !declared(p) && p.exists();
                if !of.iter().any(|p| p == path) || of.iter().any(another) {
                    continue;
                }
            }
            Self::withdraw(&side)?;
        }
        Ok(())
    }

    fn seal_inner(
        &self,
        before: &str,
        adopted: bool,
        staged: Option<&str>,
    ) -> Result<Sealed, Refused> {
        let r = self.resolve(Look::Seal)?;
        if let Some(m) = r.missing {
            return Err(m);
        }
        if r.token != before {
            return Err(Refused(format!(
                "ERROR: step {}: an input changed while the step ran (its bytes, or the receipt that vouches for them), so its output may come from the file as it was before.\n  Run the step again.",
                self.step
            )));
        }
        let io = |what: &str, p: &Path, e: std::io::Error| {
            Refused(format!("ERROR: cannot {what} {}: {e}", shown(p)))
        };
        if adopted {
            // A raised number means the output's meaning changed since
            // receipts began: an output from before them is older code's.
            if r.number != 1 {
                return Ok(Sealed::NotAdopted(format!(
                    "CACHE_RECIPE is {}, so the old output needs a fresh run",
                    r.number
                )));
            }
            if let Some((why, false)) = &r.not_of_upgrade {
                return Ok(Sealed::NotAdopted(format!("{why} Run the step again.")));
            }
            for (_, path, optional) in &self.outputs {
                if !path.exists() && !*optional {
                    return Ok(Sealed::NotAdopted("an output does not exist".into()));
                }
                if receipt_path(path).exists() {
                    return Ok(Sealed::NotAdopted("an output already has a receipt".into()));
                }
            }
            if !self.outputs.iter().any(|(_, p, _)| p.exists()) {
                return Ok(Sealed::NotAdopted("the step has no output".into()));
            }
            if let Some((why, true)) = r.not_of_upgrade {
                return Ok(Sealed::Unknown(why));
            }
        }
        // Where each output's bytes are now: the staging folder, or for
        // adoption and a seal with no staging, its own path.
        let source = |p: &Path| match staged {
            Some(name) => Self::staged(p, name),
            None => p.to_path_buf(),
        };
        if let Some((role, path, _)) = self
            .outputs
            .iter()
            .find(|(_, p, opt)| !*opt && !source(p).exists())
        {
            if staged.is_some() {
                for (_, p, _) in &self.outputs {
                    self.withdraw_indexes(p)
                        .and_then(|()| Self::withdraw(p))
                        .map_err(|e| io("remove", p, e))?;
                }
            }
            return Err(Refused(format!(
                "ERROR: step {}: the run wrote no {} ({role}), so its earlier outputs are withdrawn.\n  Run the step again.",
                self.step,
                shown(path)
            )));
        }
        // Legacy or verified is the seal's to decide, from the receipts of
        // what the outputs were made from: the inputs, and the workspace a
        // run resumed, all read at the token. No caller can make a result
        // verified. A run of a workspace kept from before the upgrade made
        // its outputs partly before it too: they count as adopted, so they
        // stay legacy hits.
        let legacy = r.legacy;
        let adopted = adopted || r.adopted;
        let mut outputs = BTreeMap::new();
        for (role, path, _) in &self.outputs {
            let from = source(path);
            if !from.exists() {
                continue;
            }
            let d: FileDigest = digest(&from, self.memo.as_ref()).map_err(|e| {
                Refused(format!(
                    "ERROR: cannot read output {} ({role}): {e}",
                    shown(&from)
                ))
            })?;
            outputs.insert(role.clone(), d);
        }
        // Publish: each output the run wrote replaces the earlier one, and
        // one it did not write is withdrawn, each with its receipt and the
        // indexes of the earlier one.
        if let Some(name) = staged {
            for (role, path, _) in &self.outputs {
                remove_any(&receipt_path(path))
                    .map_err(|e| io("remove", &receipt_path(path), e))?;
                self.withdraw_indexes(path)
                    .map_err(|e| io("remove the indexes of", path, e))?;
                if outputs.contains_key(role) {
                    publish(&source(path), path).map_err(|e| io("publish", path, e))?;
                } else {
                    remove_any(path).map_err(|e| io("remove", path, e))?;
                }
            }
            // What else the tool wrote beside its outputs (an index it
            // makes itself) goes to the same folder.
            for d in self.stage_dirs(name) {
                let to = d.parent().unwrap_or(Path::new("."));
                for e in entries(&d).map_err(|e| io("read", &d, e))? {
                    let dest = to.join(e.file_name());
                    publish(&e.path(), &dest).map_err(|e| io("publish", &dest, e))?;
                }
            }
        }
        for (role, path, _) in &self.outputs {
            if !outputs.contains_key(role) {
                continue;
            }
            let rec = Receipt {
                step: self.step.clone(),
                cache_recipe: r.number,
                images: sorted_images(&self.images),
                og: self.og.clone(),
                recipe: r.recipe.clone(),
                params: self.params.clone(),
                inputs: r.inputs.clone(),
                marks: r.marks.clone(),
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

/// Removes a file, a link or a folder; nothing there is not an error.
fn remove_any(p: &Path) -> std::io::Result<()> {
    match std::fs::symlink_metadata(p) {
        Ok(m) if m.is_dir() => std::fs::remove_dir_all(p),
        Ok(_) => std::fs::remove_file(p),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e),
    }
}

/// A path without a slash or `/.` at its end, which would make a link stand
/// for the folder it names.
fn named(p: &Path) -> PathBuf {
    p.components().as_path().to_path_buf()
}

/// What is in the folder `d`; nothing when there is no such folder.
fn entries(d: &Path) -> std::io::Result<Vec<std::fs::DirEntry>> {
    match std::fs::read_dir(d) {
        Ok(rd) => rd.collect(),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Vec::new()),
        Err(e) => Err(e),
    }
}

/// A link in the staging folder `stage` that cannot be published: one in
/// place of a file or a folder the tool wrote, or one inside such a folder
/// that does not stay in it.
fn staged_link(stage: &Path) -> std::io::Result<Option<PathBuf>> {
    let mut todo: Vec<(PathBuf, Option<PathBuf>)> = vec![(stage.to_path_buf(), None)];
    while let Some((d, top)) = todo.pop() {
        for e in entries(&d)? {
            let p = e.path();
            let kind = e.file_type()?;
            if kind.is_symlink() {
                if top.as_deref().is_none_or(|top| !stays_in(&p, top)) {
                    return Ok(Some(p));
                }
            } else if kind.is_dir() {
                let top = top.clone().unwrap_or_else(|| p.clone());
                todo.push((p, Some(top)));
            }
        }
    }
    Ok(None)
}

/// Whether the link `p` in the staged folder `top` names something in that
/// folder by a relative path that never leaves it, so that it names the same
/// thing once the folder is published. An absolute link never counts: what it
/// leads to can be in staging, or be replaced by this very publication.
fn stays_in(p: &Path, top: &Path) -> bool {
    let stays = || -> std::io::Result<bool> {
        let to = std::fs::read_link(p)?;
        std::fs::metadata(p)?;
        let top = top.canonicalize()?;
        let w = way(&p.parent().unwrap_or(&top).canonicalize()?, &to, true);
        Ok(!to.is_absolute()
            && w.end.starts_with(&top)
            && w.through.iter().all(|e| e.starts_with(&top)))
    };
    stays().unwrap_or(false)
}

/// A path as the file system goes along it.
struct Way {
    /// Every entry it passes, links too, each by its real place.
    through: Vec<PathBuf>,
    /// Where it ends.
    end: PathBuf,
}

/// The way of `path`, from the folder `from` when it is relative. Links are
/// followed, the last entry only when `whole`. What is not there is taken as
/// it is written.
fn way(from: &Path, path: &Path, whole: bool) -> Way {
    fn add(todo: &mut Vec<std::ffi::OsString>, p: &Path) {
        todo.extend(p.components().rev().map(|c| c.as_os_str().to_owned()));
    }
    let (mut end, mut through, mut todo) = (from.to_path_buf(), Vec::new(), Vec::new());
    // As many links as Linux follows; a loop ends there.
    let mut links = 40;
    add(&mut todo, path);
    while let Some(name) = todo.pop() {
        if name == "/" {
            end = PathBuf::from("/");
        } else if name == ".." {
            end.pop();
        } else if name != "." {
            let mut e = end.join(&name);
            let to = std::fs::read_link(&e);
            if let Ok(to) = &to
                && links > 0
                && (whole || !todo.is_empty())
            {
                links -= 1;
                through.push(e);
                add(&mut todo, to);
                continue;
            }
            // A disk that ignores case has one name for `Out` and `out`.
            if to.is_err() {
                e = e.canonicalize().unwrap_or(e);
            }
            through.push(e.clone());
            end = e;
        }
    }
    Way { through, end }
}

/// The way of `path` from the folder og runs in.
fn way_here(path: &Path, whole: bool) -> Way {
    way(&std::env::current_dir().unwrap_or_default(), path, whole)
}

/// Moves `from` to `to` by a rename on one file system: a file replaces an
/// earlier file at once; a folder, or what replaces one, after the earlier
/// one is gone.
fn publish(from: &Path, to: &Path) -> std::io::Result<()> {
    let folder = |p: &Path| std::fs::symlink_metadata(p).is_ok_and(|m| m.is_dir());
    if folder(from) || folder(to) {
        remove_any(to)?;
    }
    std::fs::rename(from, to)
}

/// The message for two inputs that name different files for one lineage
/// role, or that disagree on whether there was one (`a_id` and `b_id` are
/// the ids each brought; [`ABSENT`] when an optional input was absent).
fn conflict(key: &str, a: &Origin, a_id: &str, b: &Origin, b_id: &str) -> Refused {
    let last = key.rsplit('/').next().unwrap_or(key);
    // An index beside a file: `.bai index beside the alignment`.
    let (what, a_what, whats) = match last.split_once('#') {
        Some((base, label)) => (
            last.to_owned(),
            format!("{label} index beside the {base}"),
            format!("{label} indexes beside the {base}"),
        ),
        None => (
            last.to_owned(),
            format!("{last} file"),
            format!("{last} files"),
        ),
    };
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
                "ERROR: {} was made with a {a_what}, but this step has none.",
                name(with)
            ),
            (_, true) => format!(
                "ERROR: {} was made without a {a_what}, but this step has {}.",
                name(without),
                name(with)
            ),
            _ => format!(
                "ERROR: {} ({}) was made without a {a_what}, and {} ({}) with one.",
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
        "ERROR: {} ({}) and {} ({}) were made from different {whats}.",
        name(a),
        a.role,
        name(b),
        b.role
    ))
}
