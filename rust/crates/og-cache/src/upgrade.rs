//! The upgrade stamps: one `stat` of every file under GENOME_DIR (and
//! `OG_DOWNLOADS`), and optionally digests of shipped assets taken before
//! replacing the checkout. A source or resource first digested later
//! counts as the file of the upgrade only while it keeps its stamp; a file
//! that was not there, or has another stamp, is unknown
//! (docs/design/cache-keys.md, "Prerequisite read").

use crate::action::{SNAPSHOT, shown};
use crate::digest::{FolderDigest, digest, sha256_hex, stamp, writable_dir};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io;
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};

/// The stamps file, in `GENOME_DIR/.owngenome-upgrade/`. Its name starts
/// with a dot, so the snapshot never reads it as an entry.
pub const STAMPS: &str = ".stamps";

/// A missing asset entry proves absence only in a complete listing. Check
/// the body as a whole, including when truncated at a row boundary.
const FORMAT: &str = "og-stamps-3";

/// The stamps: hashed path → stamp. No path is kept.
#[derive(Clone, Debug, Default)]
pub struct Stamps {
    genome: PathBuf,
    pre_upgrade_assets: bool,
    downloads: Option<PathBuf>,
    map: BTreeMap<String, String>,
}

/// The key of a file under a root: the SHA-256 of the root's
/// letter and the path below it.
fn key(root: &str, rest: &Path) -> String {
    let mut b = root.as_bytes().to_vec();
    b.extend_from_slice(rest.as_os_str().as_bytes());
    sha256_hex(&b)[..32].to_owned()
}

impl Stamps {
    fn key_of(&self, p: &Path) -> Option<String> {
        if let Ok(rest) = p.strip_prefix(&self.genome) {
            return Some(key("g/", rest));
        }
        let d = self.downloads.as_ref()?;
        p.strip_prefix(d).ok().map(|rest| key("d/", rest))
    }

    /// Whether `p` was there when the stamps were taken.
    pub fn had(&self, p: &Path) -> bool {
        self.key_of(p).is_some_and(|k| self.map.contains_key(&k))
    }

    /// An asset tree is recorded in full or not at all. Even its empty
    /// folders have entries. Without the root digest (including stamps
    /// from older versions) we cannot infer the absence of any member.
    pub(crate) fn asset(&self, relative: &Path) -> Option<Option<&str>> {
        if !self.pre_upgrade_assets
            || relative
                .components()
                .any(|c| c == std::path::Component::ParentDir)
        {
            return None;
        }
        self.map.get(&key("a/", Path::new("")))?;
        Some(self.map.get(&key("a/", relative)).map(String::as_str))
    }

    /// Whether the metadata walk covers `p` under GENOME_DIR or OG_DOWNLOADS.
    pub fn covers(&self, p: &Path) -> bool {
        self.key_of(p).is_some()
    }

    /// Whether `p` is the file the stamps saw: there then, and the same
    /// stamp now. A folder is kept when it lists the same names and every
    /// file under it is kept.
    pub fn kept(&self, p: &Path) -> bool {
        let mut seen = BTreeSet::new();
        self.kept_in(p, &mut seen)
    }

    fn kept_in(&self, p: &Path, seen: &mut BTreeSet<(u64, u64)>) -> bool {
        let Some(want) = self.key_of(p).and_then(|k| self.map.get(&k)) else {
            return false;
        };
        let Ok(m) = fs::metadata(p) else {
            return false;
        };
        if !m.is_dir() {
            return stamp(p).is_ok_and(|s| s == *want);
        }
        if !seen.insert((m.dev(), m.ino())) {
            return true;
        }
        let Ok(names) = listing(p) else { return false };
        *want == listing_stamp(&names) && names.iter().all(|n| self.kept_in(&p.join(n), seen))
    }
}

/// The names in a folder that the stamps follow, sorted: every entry but
/// OwnGenome's own `.owngenome-*` folders and dangling links.
fn listing(dir: &Path) -> io::Result<Vec<std::ffi::OsString>> {
    let mut names: Vec<_> = fs::read_dir(dir)?
        .flatten()
        .map(|e| e.file_name())
        .filter(|n| !n.as_bytes().starts_with(b".owngenome-"))
        .filter(|n| fs::metadata(dir.join(n)).is_ok_and(|m| m.is_dir() || m.is_file()))
        .collect();
    names.sort();
    Ok(names)
}

/// A folder's stamp: the names it lists, so a file that came or went
/// inside it shows.
fn listing_stamp(names: &[std::ffi::OsString]) -> String {
    let mut b = Vec::new();
    for n in names {
        b.extend_from_slice(n.as_bytes());
        b.push(0);
    }
    format!("dir:{}", sha256_hex(&b))
}

/// Every file under `root`, symlinks followed, with its stamp, and every
/// folder below it with the names it lists. A folder reached twice (a link
/// loop, two links to one folder) is listed once. Folders named
/// `.owngenome-*` are OwnGenome's own and skipped.
fn walk(root: &Path, letter: &str, out: &mut BTreeMap<String, String>) -> io::Result<()> {
    let mut seen = BTreeSet::new();
    let top = fs::metadata(root)?;
    seen.insert((top.dev(), top.ino()));
    let mut todo = vec![PathBuf::new()];
    while let Some(rel) = todo.pop() {
        let Ok(rd) = fs::read_dir(root.join(&rel)) else {
            continue;
        };
        for e in rd.flatten() {
            let name = e.file_name();
            if name.as_bytes().starts_with(b".owngenome-") {
                continue;
            }
            let r = rel.join(&name);
            let p = root.join(&r);
            // A dangling link, or a file gone since the listing: not there.
            let Ok(m) = fs::metadata(&p) else { continue };
            if m.is_dir() {
                if seen.insert((m.dev(), m.ino())) {
                    if let Ok(names) = listing(&p) {
                        out.insert(key(letter, &r), listing_stamp(&names));
                    }
                    todo.push(r);
                }
            } else if m.is_file()
                && let Ok(s) = stamp(&p)
            {
                out.insert(key(letter, &r), s);
            }
        }
    }
    Ok(())
}

/// Resolve the installed checkout independently of the requested resource.
/// A custom folder named assets, or the current directory, is no evidence.
pub(crate) fn shipped_assets() -> Option<PathBuf> {
    if let Some(root) = std::env::var_os("PGP_ROOT").filter(|s| !s.is_empty()) {
        return Some(PathBuf::from(root).join("assets"));
    }
    let exe = std::env::current_exe().ok()?;
    let dir = exe.parent()?;
    let root = dir.parent()?.parent()?;
    (dir == root.join("bin/.og")).then(|| root.join("assets"))
}

/// Hash each shipped file once, adding its digest to each enclosing
/// folder's listing. Never follow a link into a custom tree. An incomplete
/// walk supplies no evidence, even for files visited before the failure.
fn assets(root: &Path) -> io::Result<BTreeMap<String, String>> {
    if !fs::symlink_metadata(root)?.is_dir() {
        return Err(io::Error::other("no shipped asset directory"));
    }
    let mut entries = BTreeMap::new();
    let mut folders = BTreeMap::<PathBuf, FolderDigest>::new();
    let mut todo = vec![PathBuf::new()];
    while let Some(rel) = todo.pop() {
        let p = root.join(&rel);
        let meta = fs::symlink_metadata(&p)?;
        if meta.is_dir() {
            folders.entry(rel.clone()).or_default();
            for e in fs::read_dir(&p)? {
                todo.push(rel.join(e?.file_name()));
            }
        } else if meta.is_file() && !rel.as_os_str().is_empty() {
            let d = digest(&p, None)?;
            for parent in rel.ancestors().skip(1) {
                // The walk visits every enclosing folder before its files.
                let folder = folders.get_mut(parent).expect("visited asset parent");
                folder.add(rel.strip_prefix(parent).expect("asset ancestor"), &d);
            }
            entries.insert(key("a/", &rel), format!("sha256:{}", d.sha256));
        } else {
            return Err(io::Error::other("incomplete asset tree"));
        }
    }
    for (rel, folder) in folders {
        entries.insert(
            key("a/", &rel),
            format!("sha256:{}", folder.finish().sha256),
        );
    }
    Ok(entries)
}

fn parse(text: &str, genome: &Path, downloads: Option<&Path>) -> Option<Stamps> {
    let (header, body) = text.split_once('\n')?;
    if header != "og-stamps-1" {
        let (version, checksum) = header.split_once('\t')?;
        if !matches!(version, FORMAT | "og-stamps-2") || checksum != sha256_hex(body.as_bytes()) {
            return None;
        }
    }
    let mut map = BTreeMap::new();
    for l in body.lines() {
        let (k, v) = l.split_once('\t')?;
        map.insert(k.to_owned(), v.to_owned());
    }
    Some(Stamps {
        genome: genome.to_path_buf(),
        // Version 2 could have observed the checkout only after replacement.
        pre_upgrade_assets: header.split_once('\t').is_some_and(|(v, _)| v == FORMAT),
        downloads: downloads.map(Path::to_path_buf),
        map,
    })
}

/// The stamps of `genome`, taken now when there are none yet. None when
/// GENOME_DIR cannot be written at all (a read-only folder keeps no
/// snapshot either). Stamps that cannot be written into a writable
/// GENOME_DIR, or that are damaged, are an error: stamps taken later would
/// vouch for the files as they are then.
pub fn load_or_record(genome: &Path, downloads: Option<&Path>) -> Result<Option<Stamps>, String> {
    // First use may follow a release checkout. Never infer what shipped
    // with the previous release from the bytes installed today.
    record(genome, downloads, None)
}

/// Record the still-installed assets before replacing the checkout. This is
/// an explicit assertion by the upgrader about the origin of the tree.
/// An earlier record always wins, even one with no asset evidence.
pub fn prepare_upgrade(
    genome: &Path,
    downloads: Option<&Path>,
    old_assets: &Path,
) -> Result<(), String> {
    const UNAVAILABLE: &str = "ERROR: no complete pre-upgrade asset record is available. Steps using shipped assets must run again.";
    let stamps = record(genome, downloads, Some(old_assets))
        .map_err(|_| UNAVAILABLE)?
        .ok_or(UNAVAILABLE)?;
    stamps.asset(Path::new("")).flatten().ok_or(UNAVAILABLE)?;
    Ok(())
}

fn record(
    genome: &Path,
    downloads: Option<&Path>,
    shipped: Option<&Path>,
) -> Result<Option<Stamps>, String> {
    let dir = genome.join(SNAPSHOT);
    let file = dir.join(STAMPS);
    let damaged = || {
        format!(
            "ERROR: {} is damaged, so nothing shows which files were there when OwnGenome was upgraded.\n  Run again the steps whose results were made before the upgrade.",
            shown(&file)
        )
    };
    let read = || -> Result<Option<Stamps>, String> {
        let text = fs::read_to_string(&file)
            .map_err(|e| format!("ERROR: cannot read {}: {e}", shown(&file)))?;
        parse(&text, genome, downloads)
            .map(Some)
            .ok_or_else(damaged)
    };
    if file.exists() {
        return read();
    }
    let fail = |e: io::Error| -> Result<Option<Stamps>, String> {
        if !writable_dir(genome) {
            return Ok(None);
        }
        Err(format!("ERROR: cannot record {}: {e}", shown(&file)))
    };
    let mut map = BTreeMap::new();
    if let Err(e) = walk(genome, "g/", &mut map) {
        return Err(format!("ERROR: cannot list {}: {e}", shown(genome)));
    }
    if let Some(d) = downloads.filter(|d| d.is_dir()) {
        walk(d, "d/", &mut map).map_err(|e| format!("ERROR: cannot list {}: {e}", d.display()))?;
    }
    // Publish these in the very same hard link as the stamps. A losing
    // concurrent writer reads the winner's digests, never its own.
    if let Some(root) = shipped
        && let Ok(digests) = assets(root)
    {
        map.extend(digests);
    }
    if let Err(e) = fs::create_dir_all(&dir) {
        return fail(e);
    }
    let mut body = String::new();
    for (k, v) in &map {
        body.push_str(&format!("{k}\t{v}\n"));
    }
    let text = format!("{FORMAT}\t{}\n{body}", sha256_hex(body.as_bytes()));
    use std::sync::atomic::{AtomicU64, Ordering};
    static N: AtomicU64 = AtomicU64::new(0);
    let tmp = dir.join(format!(
        ".tmp-stamps-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let written = fs::write(&tmp, &text).and_then(|()| fs::File::open(&tmp)?.sync_all());
    if let Err(e) = written {
        let _ = fs::remove_file(&tmp);
        return fail(e);
    }
    // Another run that started together may have linked its stamps first:
    // those hold.
    let linked = fs::hard_link(&tmp, &file);
    let _ = fs::remove_file(&tmp);
    if let Err(e) = linked
        && !file.exists()
    {
        return fail(e);
    }
    read()
}
