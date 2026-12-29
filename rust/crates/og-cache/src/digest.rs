//! A file's digest: the SHA-256 of all its bytes, and the memo that keeps a
//! file that has not changed from being read again.
//!
//! The memo maps (device, inode, size, mtime, ctime) to a digest and holds
//! no path. The kernel sets ctime on every write and rename, and no user
//! tool can set it back, so an edited or replaced file always misses it. An
//! entry is written only when the file's mtime and ctime were at least
//! [`SETTLE`] old when the hash started, so a file still being written is
//! never memoised. Correctness never depends on the memo: without it every
//! check hashes again.
//!
//! The notes of one step run ([`Memo::with_notes`]) do the same on any disk
//! and in a container, where a stamp proves less. They spare the checks
//! between a step's first look and its last one; that last look reads every
//! file again without them.
//!
//! The [`mark`] of an alignment is the one thing here that does not read the
//! whole file. It is no digest: only a skip may rest on it, and only where no
//! memo is kept (docs/design/cache-keys.md, "Digest").

use sha2::{Digest, Sha256};
use std::fs::{self, File};
use std::io::{self, Read, Seek, SeekFrom};
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

/// How old a file's last change must be, when its hash starts, for its
/// digest to be memoised.
pub const SETTLE: Duration = Duration::from_secs(2);

/// The first word of a memo entry; another word is not read.
const MEMO_FORMAT: &str = "og-memo-1";

/// The first word of a note of one step run.
const NOTE_FORMAT: &str = "og-note-1";

/// The SHA-256 of a file's bytes and its size.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FileDigest {
    pub sha256: String,
    pub size: u64,
}

/// What the memo keys on: everything `stat` says changes when the bytes do.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Stamp {
    dev: u64,
    ino: u64,
    size: u64,
    mtime: (i64, i64),
    ctime: (i64, i64),
}

impl Stamp {
    fn of(m: &fs::Metadata) -> Self {
        Stamp {
            dev: m.dev(),
            ino: m.ino(),
            size: m.size(),
            mtime: (m.mtime(), m.mtime_nsec()),
            ctime: (m.ctime(), m.ctime_nsec()),
        }
    }

    fn line(&self) -> String {
        format!(
            "{} {}.{:09} {}.{:09}",
            self.size, self.mtime.0, self.mtime.1, self.ctime.0, self.ctime.1
        )
    }

    /// The whole stamp on one line, device and inode first.
    fn full(&self) -> String {
        format!("{:x} {:x} {}", self.dev, self.ino, self.line())
    }

    /// Whether both times lie at least [`SETTLE`] before `start`.
    fn settled_before(&self, start: SystemTime) -> bool {
        let Some(limit) = start
            .checked_sub(SETTLE)
            .and_then(|t| t.duration_since(UNIX_EPOCH).ok())
        else {
            return false;
        };
        let limit = (
            i64::try_from(limit.as_secs()).unwrap_or(i64::MAX),
            i64::from(limit.subsec_nanos()),
        );
        self.mtime <= limit && self.ctime <= limit
    }
}

/// The digest memo, a folder of one small file per (device, inode), and the
/// notes of one step run.
#[derive(Clone, Debug)]
pub struct Memo {
    dir: Option<PathBuf>,
    notes: Option<PathBuf>,
}

impl Memo {
    /// A memo in `dir`, made when the first entry is written.
    pub fn at(dir: impl Into<PathBuf>) -> Self {
        Memo {
            dir: Some(dir.into()),
            notes: None,
        }
    }

    /// The memo of this host: `memo/` in [`cache_dir`], or none.
    pub fn for_host() -> Option<Self> {
        if std::env::var("OG_CACHE_MEMO").is_ok_and(|v| v == "off") || in_container() {
            return None;
        }
        cache_dir().map(|d| Memo::at(d.join("memo")))
    }

    /// `host`'s memo and the notes of one step run in the folder `notes`,
    /// which the step makes for itself and removes. The notes answer on any
    /// file system. A folder that is not there takes none.
    pub fn with_notes(host: Option<Self>, notes: &Path) -> Self {
        Memo {
            dir: host.and_then(|m| m.dir),
            notes: Some(notes.to_path_buf()),
        }
    }

    /// The memo's folder, where the file system of `path` keeps a real ctime.
    fn dir_for(&self, path: &Path) -> Option<&Path> {
        self.dir.as_deref().filter(|_| ctime_reliable(path))
    }

    /// Whether the digest of the file at `path` is kept from run to run: its
    /// file system keeps a real ctime, and an entry can be written. It writes
    /// a probe, so `get` and `put`, which run for every file, do not ask it.
    pub fn keeps(&self, path: &Path) -> bool {
        self.dir_for(path).is_some_and(writable_dir)
    }

    fn get(&self, path: &Path, s: &Stamp) -> Option<String> {
        self.dir_for(path)
            .and_then(|d| memo_entry(d, s))
            .or_else(|| self.notes.as_deref().and_then(|d| read_note(d, path, s)))
    }

    /// Writes an entry; a memo that cannot be written is simply not used.
    fn put(&self, path: &Path, s: &Stamp, sha: &str) {
        if let Some(d) = self.dir_for(path)
            && fs::create_dir_all(d).is_ok()
        {
            let body = format!("{MEMO_FORMAT} {} {sha}\n", s.line());
            let _ = og_io::write_atomic(entry(d, s), body.as_bytes());
        }
        if let Some(d) = &self.notes {
            let body = note_head(path, s) + " " + sha;
            let sum = sha256_hex(body.as_bytes());
            let _ = og_io::write_atomic(note(d, path, s), format!("{body} {sum}\n").as_bytes());
        }
    }
}

fn entry(dir: &Path, s: &Stamp) -> PathBuf {
    dir.join(format!("{:x}-{:x}", s.dev, s.ino))
}

fn memo_entry(dir: &Path, s: &Stamp) -> Option<String> {
    let text = fs::read_to_string(entry(dir, s)).ok()?;
    let (head, sha) = text.trim_end().rsplit_once(' ')?;
    let want = format!("{MEMO_FORMAT} {}", s.line());
    (head == want && is_sha256(sha)).then(|| sha.to_owned())
}

/// What a note is about: the path and the whole stamp. The path counts here,
/// because some mounted disks give two files one inode number.
fn note_head(path: &Path, s: &Stamp) -> String {
    use std::os::unix::ffi::OsStrExt;
    let name = sha256_hex(path.as_os_str().as_bytes());
    format!("{NOTE_FORMAT} {name} {}", s.full())
}

fn note(dir: &Path, path: &Path, s: &Stamp) -> PathBuf {
    dir.join(sha256_hex(note_head(path, s).as_bytes()))
}

/// The digest a note holds, or none when the note is missing, unreadable,
/// cut short or edited: it ends with the SHA-256 of the text before it.
fn read_note(dir: &Path, path: &Path, s: &Stamp) -> Option<String> {
    let text = fs::read_to_string(note(dir, path, s)).ok()?;
    let (body, sum) = text.strip_suffix('\n')?.rsplit_once(' ')?;
    let (head, sha) = body.rsplit_once(' ')?;
    (sum == sha256_hex(body.as_bytes()) && head == note_head(path, s) && is_sha256(sha))
        .then(|| sha.to_owned())
}

/// OwnGenome's own cache folder on this host: `OG_CACHE_DIR` when set, else
/// `GENOME_DIR/.owngenome-cache` when it can be written, else the user's
/// cache folder (`XDG_CACHE_HOME`, `~/Library/Caches` on macOS, `~/.cache`)
/// under `owngenome`. None when no folder can be written: then nothing is
/// memoised, and every check hashes again.
pub fn cache_dir() -> Option<PathBuf> {
    cache_dir_with(|k| std::env::var_os(k))
}

/// [`cache_dir`] with the environment read through `var`.
pub fn cache_dir_with(var: impl Fn(&str) -> Option<std::ffi::OsString>) -> Option<PathBuf> {
    let env = |k: &str| var(k).filter(|v| !v.is_empty());
    if let Some(d) = env("OG_CACHE_DIR") {
        return Some(PathBuf::from(d));
    }
    let mut tries = Vec::new();
    if let Some(g) = env("GENOME_DIR") {
        tries.push(PathBuf::from(g).join(".owngenome-cache"));
    }
    if let Some(x) = env("XDG_CACHE_HOME") {
        tries.push(PathBuf::from(x).join("owngenome"));
    } else if let Some(h) = env("HOME") {
        let base = if cfg!(target_vendor = "apple") {
            PathBuf::from(h).join("Library/Caches")
        } else {
            PathBuf::from(h).join(".cache")
        };
        tries.push(base.join("owngenome"));
    }
    tries.into_iter().find(|d| writable_dir(d))
}

/// Whether `dir` exists or can be made, and a file can be created in it.
pub fn writable_dir(dir: &Path) -> bool {
    if fs::create_dir_all(dir).is_err() {
        return false;
    }
    use std::sync::atomic::{AtomicU64, Ordering};
    static N: AtomicU64 = AtomicU64::new(0);
    let probe = dir.join(format!(
        ".probe-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    match fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&probe)
    {
        Ok(_) => fs::remove_file(&probe).is_ok(),
        Err(_) => false,
    }
}

/// Inside a container the file system's times come through a layer og
/// cannot vouch for (Docker Desktop's file sharing), so og there always
/// hashes.
fn in_container() -> bool {
    Path::new("/.dockerenv").exists() || Path::new("/run/.containerenv").exists()
}

/// Linux file systems, by `statfs` magic, whose kernel keeps a real ctime:
/// ext2/3/4, XFS, Btrfs, ZFS and tmpfs. On any other (NFS, SMB, SSHFS and
/// other FUSE mounts, FAT, exFAT, VirtioFS) a time set back by hand, a
/// server's clock or an unstable inode could fool the memo, so it is off.
pub fn linux_keeps_ctime(magic: i64) -> bool {
    matches!(
        magic,
        0xef53 | 0x5846_5342 | 0x9123_683e | 0x2fc1_2fc1 | 0x0102_1994
    )
}

/// The same for macOS, by file system name: APFS, HFS+ and ZFS.
pub fn apple_keeps_ctime(name: &[u8]) -> bool {
    matches!(name, b"apfs" | b"hfs" | b"zfs")
}

/// The stamp of the file at `path` (a symlink is followed) on one line:
/// device, inode, size, mtime and ctime. Any write or rename changes it on a
/// file system that keeps a real ctime ([`ctime_reliable`]).
pub fn stamp(path: &Path) -> io::Result<String> {
    Ok(Stamp::of(&fs::metadata(path)?).full())
}

/// How much of each end of a file its [`mark`] holds.
const END: u64 = 1 << 20;

/// The mark of the file at `path`: its size, its modification time and the
/// SHA-256 of its first and of its last MiB. None when it changed meanwhile.
/// An edit between the two ends that puts size and time back keeps the mark.
pub fn mark(path: &Path) -> io::Result<Option<String>> {
    let s = Stamp::of(&fs::metadata(path)?);
    let text = ends(path, &s)?;
    Ok((Stamp::of(&fs::metadata(path)?) == s).then_some(text))
}

fn ends(path: &Path, s: &Stamp) -> io::Result<String> {
    let mut f = File::open(path)?;
    let mut end = |from: u64| -> io::Result<String> {
        f.seek(SeekFrom::Start(from))?;
        let mut buf = Vec::new();
        f.by_ref().take(END).read_to_end(&mut buf)?;
        Ok(sha256_hex(&buf))
    };
    let (head, tail) = (end(0)?, end(s.size.saturating_sub(END))?);
    Ok(format!(
        "{} {}.{:09} {head} {tail}",
        s.size, s.mtime.0, s.mtime.1
    ))
}

/// The digest of the whole file, and its mark when that is the mark of the
/// bytes that were read: the file's times lay [`SETTLE`] before the read,
/// and nothing changed from the mark to the end of it.
pub(crate) fn digest_and_mark(
    path: &Path,
    memo: Option<&Memo>,
) -> io::Result<(FileDigest, Option<String>)> {
    let start = SystemTime::now();
    let s = Stamp::of(&fs::metadata(path)?);
    let text = if s.settled_before(start) {
        Some(ends(path, &s)?)
    } else {
        None
    };
    let d = digest(path, memo)?;
    let same = Stamp::of(&fs::metadata(path)?) == s;
    Ok((d, text.filter(|_| same)))
}

/// Whether `s` is written as [`mark`] writes one.
pub(crate) fn is_mark(s: &str) -> bool {
    let number = |n: &str| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit());
    let c: Vec<&str> = s.split(' ').collect();
    let [size, time, head, tail] = c[..] else {
        return false;
    };
    number(size)
        && time
            .split_once('.')
            .is_some_and(|(s, n)| number(s.trim_start_matches('-')) && number(n) && n.len() == 9)
        && is_sha256(head)
        && is_sha256(tail)
}

/// Whether the file system holding `path` keeps a real ctime.
#[cfg(target_os = "linux")]
pub fn ctime_reliable(path: &Path) -> bool {
    #[allow(clippy::unnecessary_cast)]
    rustix::fs::statfs(path).is_ok_and(|s| linux_keeps_ctime(s.f_type as i64))
}

#[cfg(target_vendor = "apple")]
pub fn ctime_reliable(path: &Path) -> bool {
    rustix::fs::statfs(path).is_ok_and(|s| {
        let name: Vec<u8> = s
            .f_fstypename
            .iter()
            .take_while(|c| **c != 0)
            .map(|c| *c as u8)
            .collect();
        apple_keeps_ctime(&name)
    })
}

#[cfg(not(any(target_os = "linux", target_vendor = "apple")))]
pub fn ctime_reliable(_path: &Path) -> bool {
    false
}

/// A relative path on one line of a folder listing, from its bytes: a
/// backslash, a control byte and any byte outside ASCII are written as
/// escapes, so two different names never give the same line, whatever
/// their encoding.
fn escape(p: &Path) -> String {
    use std::os::unix::ffi::OsStrExt;
    let mut out = String::new();
    for &b in p.as_os_str().as_bytes() {
        match b {
            b'\\' => out.push_str("\\\\"),
            b'\t' => out.push_str("\\t"),
            b'\n' => out.push_str("\\n"),
            0x20..=0x7e => out.push(b as char),
            _ => out.push_str(&format!("\\x{b:02x}")),
        }
    }
    out
}

/// The canonical listing of a keyed folder.
#[derive(Default)]
struct FolderDigest {
    lines: Vec<String>,
    total: u64,
}

impl FolderDigest {
    fn add(&mut self, relative: &Path, d: &FileDigest) {
        let shown = escape(relative);
        self.total += d.size;
        self.lines
            .push(format!("file\t{shown}\t{}\t{}\n", d.sha256, d.size));
    }

    fn finish(mut self) -> FileDigest {
        self.lines.sort();
        FileDigest {
            sha256: sha256_hex(self.lines.concat().as_bytes()),
            size: self.total,
        }
    }
}

fn digest_dir(root: &Path, memo: Option<&Memo>) -> io::Result<FileDigest> {
    let mut folder = FolderDigest::default();
    let top = fs::metadata(root)?;
    // Each folder to list, with the folders above it (device, inode): a
    // linked folder is entered like any other, and one that leads back to
    // a folder above it is a loop, an error.
    let mut todo = vec![(PathBuf::new(), vec![(top.dev(), top.ino())])];
    while let Some((rel, above)) = todo.pop() {
        for e in fs::read_dir(root.join(&rel))? {
            let e = e?;
            let r = rel.join(e.file_name());
            let p = root.join(&r);
            let m = fs::metadata(&p)?;
            if m.is_dir() {
                let id = (m.dev(), m.ino());
                if above.contains(&id) {
                    return Err(io::Error::other(format!(
                        "{} leads back to a folder above it",
                        p.display()
                    )));
                }
                let mut below = above.clone();
                below.push(id);
                todo.push((r, below));
            } else {
                folder.add(&r, &digest(&p, memo)?);
            }
        }
    }
    Ok(folder.finish())
}

/// Lower-case hex of `bytes`.
pub fn hex(bytes: &[u8]) -> String {
    use std::fmt::Write;
    bytes
        .iter()
        .fold(String::with_capacity(bytes.len() * 2), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        })
}

/// The SHA-256 of `bytes`, in hex.
pub fn sha256_hex(bytes: &[u8]) -> String {
    hex(&Sha256::digest(bytes))
}

pub(crate) fn is_sha256(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// The digest of the file at `path` (a symlink is followed). With a memo,
/// a file whose stamp the memo holds is not read. A file that changes while
/// it is read is an error, never a digest. A folder's digest is the SHA-256
/// of its sorted list of relative paths, each with its file's digest and
/// size (a linked folder inside it is entered, and a link back to a folder
/// above it is an error); its size is the sum of its files'.
pub fn digest(path: &Path, memo: Option<&Memo>) -> io::Result<FileDigest> {
    let before = fs::metadata(path)?;
    if before.is_dir() {
        return digest_dir(path, memo);
    }
    if !before.is_file() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{} is not a regular file", path.display()),
        ));
    }
    let stamp = Stamp::of(&before);
    let start = SystemTime::now();
    // An entry is used only while the file's times still lie SETTLE before
    // now: after the clock was set back they may not, and the entry waits.
    if let Some(sha) = memo
        .filter(|_| stamp.settled_before(start))
        .and_then(|m| m.get(path, &stamp))
    {
        return Ok(FileDigest {
            sha256: sha,
            size: stamp.size,
        });
    }
    let mut f = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut size = 0u64;
    loop {
        let n = match f.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        h.update(&buf[..n]);
        size += n as u64;
    }
    let after = Stamp::of(&f.metadata()?);
    if after != stamp || size != stamp.size {
        return Err(io::Error::other(format!(
            "{} changed while it was read",
            path.display()
        )));
    }
    let sha256 = hex(&h.finalize());
    if let Some(m) = memo
        && stamp.settled_before(start)
    {
        m.put(path, &stamp, &sha256);
    }
    Ok(FileDigest { sha256, size })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hex_and_known_digest() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert!(is_sha256(&sha256_hex(b"x")));
        assert!(!is_sha256("E3B0"));
    }

    #[test]
    fn names_that_decode_to_the_same_text_list_apart() {
        use std::ffi::OsStr;
        use std::os::unix::ffi::OsStrExt;
        let a = Path::new(OsStr::from_bytes(b"a\xff"));
        let b = Path::new(OsStr::from_bytes(b"a\xfe"));
        assert_eq!(a.to_string_lossy(), b.to_string_lossy());
        assert_ne!(escape(a), escape(b));
        assert_ne!(escape(Path::new("a\tb")), escape(Path::new("a\\tb")));
        assert_eq!(escape(Path::new("dir/x.vcf")), "dir/x.vcf");
    }

    #[test]
    fn the_memo_runs_only_on_local_file_systems_with_a_real_ctime() {
        assert!(linux_keeps_ctime(0xef53) && linux_keeps_ctime(0x5846_5342));
        // NFS, SMB2, FUSE, VirtioFS, FAT and exFAT.
        for m in [
            0x6969,
            0xfe53_4d42,
            0x6573_5546,
            0x6a65_6a62,
            0x4d44,
            0x2011_bab0,
        ] {
            assert!(!linux_keeps_ctime(m), "{m:#x}");
        }
        assert!(apple_keeps_ctime(b"apfs") && apple_keeps_ctime(b"hfs"));
        for n in [
            &b"nfs"[..],
            b"smbfs",
            b"macfuse",
            b"msdos",
            b"exfat",
            b"webdav",
        ] {
            assert!(!apple_keeps_ctime(n));
        }
    }

    #[test]
    fn a_change_inside_the_settle_time_is_not_settled() {
        let now = SystemTime::now();
        let secs = |t: SystemTime| {
            let d = t.duration_since(UNIX_EPOCH).unwrap();
            (d.as_secs() as i64, i64::from(d.subsec_nanos()))
        };
        let mut s = Stamp {
            dev: 1,
            ino: 2,
            size: 3,
            mtime: secs(now - Duration::from_secs(60)),
            ctime: secs(now - Duration::from_secs(60)),
        };
        assert!(s.settled_before(now));
        s.ctime = secs(now - Duration::from_millis(500));
        assert!(!s.settled_before(now));
        s.ctime = s.mtime;
        s.mtime = secs(now);
        assert!(!s.settled_before(now));
    }
}
