//! The upgrade stamps: one `stat` of every file under GENOME_DIR (and
//! `OG_DOWNLOADS`), taken by the first `og cache` call there, before any
//! upgraded step runs a tool. A source or resource first digested later
//! counts as the file of the upgrade only while it keeps its stamp; a file
//! that was not there, or has another stamp, is unknown
//! (docs/design/cache-keys.md, "Prerequisite read").

use crate::action::{SNAPSHOT, shown};
use crate::digest::{sha256_hex, stamp, writable_dir};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io;
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};

/// The stamps file, in `GENOME_DIR/.owngenome-upgrade/`. Its name starts
/// with a dot, so the snapshot never reads it as an entry.
pub const STAMPS: &str = ".stamps";

/// The first word of the stamps file; another word is not read.
const FORMAT: &str = "og-stamps-1";

/// The stamps: hashed path → stamp. No path is kept.
#[derive(Clone, Debug, Default)]
pub struct Stamps {
    genome: PathBuf,
    downloads: Option<PathBuf>,
    map: BTreeMap<String, String>,
}

/// The key of a file under one of the two roots: the SHA-256 of the root's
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

    /// Whether `p` is the file the stamps saw: there then, and the same
    /// stamp now.
    pub fn kept(&self, p: &Path) -> bool {
        let Some(want) = self.key_of(p).and_then(|k| self.map.get(&k)) else {
            return false;
        };
        stamp(p).is_ok_and(|s| s == *want)
    }
}

/// Every file under `root`, symlinks followed, with its stamp. A folder
/// reached twice (a link loop, two links to one folder) is listed once.
/// Folders named `.owngenome-*` are OwnGenome's own and skipped.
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

fn parse(text: &str, genome: &Path, downloads: Option<&Path>) -> Option<Stamps> {
    let mut lines = text.lines();
    if lines.next()? != FORMAT {
        return None;
    }
    let mut map = BTreeMap::new();
    for l in lines {
        let (k, v) = l.split_once('\t')?;
        map.insert(k.to_owned(), v.to_owned());
    }
    Some(Stamps {
        genome: genome.to_path_buf(),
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
    if let Err(e) = fs::create_dir_all(&dir) {
        return fail(e);
    }
    let mut text = format!("{FORMAT}\n");
    for (k, v) in &map {
        text.push_str(&format!("{k}\t{v}\n"));
    }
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
