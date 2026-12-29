//! The index of a sample's reads (a BAM or a CRAM) that the viewer sends:
//! one og-live built itself from the reads file, never the file beside it.
//! A `.bai`, `.crai` or `.csi` beside the reads may be stale: igv.js then
//! seeks to the wrong places and reads silently go missing from the view.
//!
//! One build per version of the reads file. A version is the file's
//! `Key`: device, inode, size, mtime and ctime. Every write moves the
//! ctime, and no user can set it, so an in-place rewrite of the same size
//! with its mtime put back is a new version too. The build runs in the
//! background, one at a time in a process, on a file whose last change is
//! at least `SETTLED` old when the build starts. It reads the file
//! through a pipe, so the viewer knows how far it is. The index goes to
//! the per-user cache folder ([`cache_dir`], mode 0700), under a name made
//! from the path and the key, and it is kept there across restarts. The
//! folder keeps at most [`CACHE_CAP`] bytes: the least recently used
//! indexes go first.
//!
//! While the build runs, the reads track is left out of the config with a
//! note that says how far it is, and every other track works.

use super::{Key, SETTLED, file_name, key};
use sha2::{Digest, Sha256};
use std::fs::{self, File};
use std::io::{self, Read, Write};
use std::os::fd::AsRawFd;
use std::os::unix::fs::{DirBuilderExt, FileExt, MetadataExt, PermissionsExt};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread;
use std::time::{Duration, SystemTime};

/// The most bytes of indexes the cache folder keeps (1 GiB). An index of a
/// 30x whole-genome BAM is about 10 MB, of a CRAM about 2 MB.
pub const CACHE_CAP: u64 = 1 << 30;

/// The threads of htslib's pool for one build. With 4, a build of a BAM of
/// one tenth of a 30x genome (3.3 GB) took 35 to 45 s of wall time (216 s
/// once, when other jobs kept the disk busy) and 35 to 38 s of CPU; with
/// 1, 56 to 172 s.
const THREADS: u32 = 4;

/// Why there is no index for the reads as they are now. None quotes the
/// file's contents.
pub const NOT_INDEXABLE: &str = "no index can be built for these reads as they are: they must be \
     a coordinate-sorted BAM or CRAM (samtools sort)";
pub const CUT_SHORT: &str = "the reads file ends before its end-of-file marker: it is cut \
     short, or still being written";
pub const NO_CACHE: &str = "the viewer has no private cache folder for the reads index: set HOME \
     to a folder of this account";
pub const NOT_PRIVATE: &str = "the viewer's cache folder for the reads index belongs to another \
     account";
pub const NOT_WRITTEN: &str = "the reads index could not be written to the viewer's cache folder";

/// Why a request for the reads index waits: the 503 text.
pub const PREPARING: &str = "the reads index is still being prepared: reload the page in a moment";

/// What the viewer can send for the reads as they are now.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum State {
    /// The index built from this version, in the cache folder.
    Ready(PathBuf),
    /// Being built: how much of the file it has read, in percent.
    Preparing(u8),
    /// No index can be built, or kept: why.
    Refused(&'static str),
}

/// Opens `path` as a regular file, confined inside every folder of `roots`
/// when `roots` is non-empty.
fn open_confined(path: &Path, roots: &[PathBuf]) -> io::Result<(File, fs::Metadata)> {
    if roots.is_empty() {
        og_io::confined::open_regular(path)
    } else {
        let rs: Vec<&Path> = roots.iter().map(PathBuf::as_path).collect();
        og_io::confined::open_within(path, &rs)
    }
}

/// A build of one version of one reads file.
struct Job {
    reads: PathBuf,
    roots: Vec<PathBuf>,
    key: Key,
    done: AtomicU64,
    refused: Mutex<Option<&'static str>>,
}

/// The builds that run, wait to run, or were refused, by reads file and
/// version. A build that ends with an index leaves the list: the file in
/// the cache folder says it is done.
static JOBS: Mutex<Vec<Arc<Job>>> = Mutex::new(Vec::new());
/// Held while one build runs.
static BUILDING: Mutex<()> = Mutex::new(());
/// The cache folder [`set_cache_dir`] set, if any.
static CACHE_DIR: Mutex<Option<PathBuf>> = Mutex::new(None);
/// How many builds of each reads file ran to the end in this process.
static BUILT: Mutex<Vec<(PathBuf, u64)>> = Mutex::new(Vec::new());
/// The `.bai` files compared with a built index: (the `.bai`, its key, the
/// built index) and whether they differ ([`stale_sidecar`]).
type Compared = ((PathBuf, Key, PathBuf), bool);
static COMPARED: Mutex<Vec<Compared>> = Mutex::new(Vec::new());

/// Keeps the reads indexes in `dir` instead of the per-user cache folder
/// (the tests use their own).
pub fn set_cache_dir(dir: &Path) {
    *CACHE_DIR.lock().unwrap_or_else(PoisonError::into_inner) = Some(dir.to_owned());
}

/// Whether `reads` is a CRAM, by its name, as the viewer names its track.
pub fn is_cram(reads: &Path) -> bool {
    reads.to_string_lossy().ends_with(".cram")
}

/// The name of the reads index's URL: `<reads name>.crai` for a CRAM,
/// `<reads name>.bai` otherwise.
pub fn index_name(reads: &Path) -> String {
    file_name(reads) + if is_cram(reads) { ".crai" } else { ".bai" }
}

/// The generation in the URLs of the reads and of their index: 16 hex
/// digits of a hash of the version's [`Key`]. An answer is sent only while
/// the file is that version.
pub(super) fn generation(k: &Key) -> String {
    let mut h = Sha256::new();
    for v in k.0 {
        h.update(v.to_le_bytes());
    }
    let d: [u8; 32] = h.finalize().into();
    d[..8].iter().map(|b| format!("{b:02x}")).collect()
}

/// Starts the build of the index of `reads` as the file is now, unless
/// there is one, or one is running.
pub fn prepare(reads: &Path) {
    let _ = state(reads);
}

/// [`prepare`], confining every open of `reads` inside `roots`.
pub fn prepare_within(reads: &Path, roots: &[&Path]) {
    let _ = state_within(reads, roots);
}

/// The generation of `reads` as the file is now.
pub fn version(reads: &Path) -> io::Result<String> {
    Ok(generation(&key(&File::open(reads)?.metadata()?)))
}

/// The per-user cache folder of the reads indexes, made private (0700) if
/// needed; `Err` with why there is none.
pub fn cache_dir() -> Result<PathBuf, &'static str> {
    let set = CACHE_DIR
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .clone();
    let dir = match set {
        Some(d) => d,
        None => {
            let home = std::env::var_os("HOME")
                .filter(|h| !h.is_empty())
                .map(PathBuf::from);
            let base = if cfg!(target_os = "macos") {
                home.map(|h| h.join("Library/Caches"))
            } else {
                std::env::var_os("XDG_CACHE_HOME")
                    .filter(|x| !x.is_empty())
                    .map(PathBuf::from)
                    .filter(|x| x.is_absolute())
                    .or_else(|| home.map(|h| h.join(".cache")))
            };
            base.ok_or(NO_CACHE)?.join("owngenome/reads-index")
        }
    };
    fs::DirBuilder::new()
        .recursive(true)
        .mode(0o700)
        .create(&dir)
        .map_err(|_| NO_CACHE)?;
    let m = fs::symlink_metadata(&dir).map_err(|_| NO_CACHE)?;
    if !m.is_dir() || m.uid() != rustix::process::geteuid().as_raw() {
        return Err(NOT_PRIVATE);
    }
    if m.mode() & 0o077 != 0 {
        fs::set_permissions(&dir, fs::Permissions::from_mode(0o700)).map_err(|_| NOT_PRIVATE)?;
    }
    Ok(dir)
}

/// The cache file name of version `k` of `reads`: 32 hex digits of a hash
/// of the path and the key, and the index's ending.
fn entry(reads: &Path, k: &Key) -> String {
    let mut h = Sha256::new();
    h.update(reads.as_os_str().as_encoded_bytes());
    h.update([0]);
    for v in k.0 {
        h.update(v.to_le_bytes());
    }
    let d: [u8; 32] = h.finalize().into();
    let hex: String = d[..16].iter().map(|b| format!("{b:02x}")).collect();
    hex + if is_cram(reads) { ".crai" } else { ".bai" }
}

/// Whether `name` is a cache file name [`entry`] makes.
fn is_entry(name: &str) -> bool {
    let Some((hex, ext)) = name.split_once('.') else {
        return false;
    };
    hex.len() == 32 && hex.bytes().all(|b| b.is_ascii_hexdigit()) && matches!(ext, "bai" | "crai")
}

/// How many builds of `reads` (the absolute path the config names) ran to
/// the end in this process. A request answered from the cache adds
/// nothing: the tests tell a kept index from a new one by it.
pub fn index_builds(reads: &Path) -> u64 {
    let built = BUILT.lock().unwrap_or_else(PoisonError::into_inner);
    built.iter().find(|(p, _)| p == reads).map_or(0, |b| b.1)
}

/// The key of `reads` as it is now, and what the viewer can send for that
/// version. Starts its build when there is no index for it yet.
pub(super) fn state(reads: &Path) -> io::Result<(Key, State)> {
    state_within(reads, &[])
}

/// [`state`], confining every open of `reads` inside `roots` when non-empty.
pub(super) fn state_within(reads: &Path, roots: &[&Path]) -> io::Result<(Key, State)> {
    let roots_vec: Vec<PathBuf> = roots.iter().map(|r| r.to_path_buf()).collect();
    let k = key(&open_confined(reads, &roots_vec)?.1);
    let dir = match cache_dir() {
        Ok(d) => d,
        Err(why) => return Ok((k, State::Refused(why))),
    };
    let out = dir.join(entry(reads, &k));
    let ready = |out: PathBuf| {
        // The modification time orders the cache for eviction.
        let _ = File::options()
            .write(true)
            .open(&out)
            .and_then(|f| f.set_modified(SystemTime::now()));
        Ok((k, State::Ready(out)))
    };
    if out.is_file() {
        return ready(out);
    }
    #[cfg(test)]
    tests::after_cache_check(reads, &out);
    let mut jobs = JOBS.lock().unwrap_or_else(PoisonError::into_inner);
    // A build that ended since the check above left the list and the index.
    if out.is_file() {
        drop(jobs);
        return ready(out);
    }
    if let Some(s) = job_state(&jobs, reads, &k) {
        return Ok((k, s));
    }
    // A build of another version of this file is no longer wanted once it
    // ends; drop its refusal now.
    jobs.retain(|j| j.reads != reads || !is_refused(j));
    let job = Arc::new(Job {
        reads: reads.to_owned(),
        roots: roots_vec,
        key: k,
        done: AtomicU64::new(0),
        refused: Mutex::new(None),
    });
    jobs.push(Arc::clone(&job));
    drop(jobs);
    thread::spawn(move || run(&job, &dir, &out));
    Ok((k, State::Preparing(0)))
}

/// What the build of version `k` of `reads` in `jobs` says, if there is one.
fn job_state(jobs: &[Arc<Job>], reads: &Path, k: &Key) -> Option<State> {
    let j = jobs.iter().find(|j| j.reads == reads && j.key == *k)?;
    if let Some(why) = *j.refused.lock().unwrap_or_else(PoisonError::into_inner) {
        return Some(State::Refused(why));
    }
    let done = j.done.load(Ordering::SeqCst);
    Some(State::Preparing(
        (done.saturating_mul(100) / k.size().max(1)).min(99) as u8,
    ))
}

/// [`state`] without a build: for a request of the index itself. With no
/// index and no build of this version, the answer is
/// `Preparing(0)`: the page's next config request starts the build.
/// [`peek`], confining the open of `reads` inside `roots` when non-empty.
pub(super) fn peek_within(reads: &Path, roots: &[&Path]) -> io::Result<(Key, State)> {
    let roots_vec: Vec<PathBuf> = roots.iter().map(|r| r.to_path_buf()).collect();
    let k = key(&open_confined(reads, &roots_vec)?.1);
    let dir = match cache_dir() {
        Ok(d) => d,
        Err(why) => return Ok((k, State::Refused(why))),
    };
    let out = dir.join(entry(reads, &k));
    if out.is_file() {
        return Ok((k, State::Ready(out)));
    }
    let jobs = JOBS.lock().unwrap_or_else(PoisonError::into_inner);
    if out.is_file() {
        return Ok((k, State::Ready(out)));
    }
    Ok((
        k,
        job_state(&jobs, reads, &k).unwrap_or(State::Preparing(0)),
    ))
}

fn is_refused(j: &Job) -> bool {
    j.refused
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .is_some()
}

/// Takes a job out of [`JOBS`] when its worker ends, however it ends, a
/// panic included: a job left behind would say `Preparing` for its
/// version for as long as the process runs. A refusal stays, on the job.
struct Leave<'a> {
    job: &'a Arc<Job>,
    refused: Option<&'static str>,
}

impl Drop for Leave<'_> {
    fn drop(&mut self) {
        let mut jobs = JOBS.lock().unwrap_or_else(PoisonError::into_inner);
        match self.refused {
            Some(why) => {
                *self
                    .job
                    .refused
                    .lock()
                    .unwrap_or_else(PoisonError::into_inner) = Some(why);
            }
            None => jobs.retain(|j| !Arc::ptr_eq(j, self.job)),
        }
    }
}

/// Runs `job` and records how it ended: an index at `out`, a refusal kept
/// in [`JOBS`], or nothing (the file changed: the next request builds the
/// new version).
fn run(job: &Arc<Job>, dir: &Path, out: &Path) {
    let mut leave = Leave { job, refused: None };
    let still = || open_confined(&job.reads, &job.roots).is_ok_and(|(_, m)| key(&m) == job.key);
    if !settle(&job.key, still) {
        return;
    }
    let _one = BUILDING.lock().unwrap_or_else(PoisonError::into_inner);
    // Another worker built this version while this one waited.
    if out.is_file() {
        return;
    }
    #[cfg(test)]
    tests::before_build(&job.reads);
    if let Ended::Refused(why) = build(job, dir, out) {
        leave.refused = Some(why);
    }
}

/// Waits until the last change of the version `k` is [`SETTLED`] old
/// ([`Key::age`], which counts a change time in the future from when the
/// key was first seen, so the wait ends at most [`SETTLED`] after that).
/// False as soon as `still` says the file is no longer that version.
fn settle(k: &Key, still: impl Fn() -> bool) -> bool {
    loop {
        let wait = SETTLED.saturating_sub(k.age());
        if wait.is_zero() {
            return true;
        }
        thread::sleep(wait.min(Duration::from_millis(250)));
        if !still() {
            return false;
        }
    }
}

enum Ended {
    Built,
    Changed,
    Refused(&'static str),
}

/// The 28-byte BGZF end-of-file block every complete BAM ends with.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];
/// The 38-byte end-of-file container every complete CRAM 3 ends with.
const CRAM3_EOF: [u8; 38] = [
    0x0f, 0, 0, 0, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0, 0, 0, 0, 0x01, 0, 0x05,
    0xbd, 0xd9, 0x4f, 0, 0x01, 0, 0x06, 0x06, 0x01, 0, 0x01, 0, 0x01, 0, 0xee, 0x63, 0x01, 0x4b,
];

/// Whether the open reads file ends with its end-of-file marker. Only a
/// CRAM 3 has the CRAM marker: a CRAM of another version is not checked.
/// A file shorter than a CRAM's magic is cut short.
fn has_end(f: &File, size: u64, cram: bool) -> bool {
    let mut magic = [0u8; 5];
    if size < 5 || f.read_exact_at(&mut magic, 0).is_err() {
        return false;
    }
    if cram && &magic[..4] == b"CRAM" && magic[4] != 3 {
        return true;
    }
    let want: &[u8] = if cram { &CRAM3_EOF } else { &BGZF_EOF };
    let mut tail = vec![0u8; want.len()];
    size >= want.len() as u64
        && f.read_exact_at(&mut tail, size - want.len() as u64).is_ok()
        && tail == want
}

/// One build of `job`'s version, whose last change is [`SETTLED`], from
/// the file opened here: check its end, then let htslib index the bytes
/// this thread feeds it through a pipe. The index is kept only when every
/// byte went through and the file is still the same version.
fn build(job: &Job, dir: &Path, out: &Path) -> Ended {
    let reads = &job.reads;
    let Ok((mut f, m)) = open_confined(reads, &job.roots) else {
        return Ended::Changed;
    };
    if key(&m) != job.key {
        return Ended::Changed;
    }
    let size = job.key.size();
    let cram = is_cram(reads);
    if !has_end(&f, size, cram) {
        return Ended::Refused(CUT_SHORT);
    }
    let Ok((rx, mut tx)) = io::pipe() else {
        return Ended::Refused(NOT_WRITTEN);
    };
    let tmp = dir.join(format!(
        ".{}.{}.tmp",
        out.file_name().unwrap_or_default().to_string_lossy(),
        std::process::id()
    ));
    if File::create(&tmp).is_err() {
        return Ended::Refused(NOT_WRITTEN);
    }
    let stopped = AtomicBool::new(false);
    let stop = &stopped;
    let fed = thread::scope(|s| {
        // The writer moves into the feeder, so htslib sees the end of the
        // pipe when the feeder ends.
        let feeder = s.spawn(move || {
            let mut buf = vec![0u8; 1 << 20];
            let mut total = 0u64;
            loop {
                match f.read(&mut buf) {
                    Ok(0) => return Some(total),
                    Ok(n) => {
                        if stop.load(Ordering::SeqCst) || tx.write_all(&buf[..n]).is_err() {
                            return None;
                        }
                        total += n as u64;
                        job.done.store(total, Ordering::SeqCst);
                    }
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(_) => return None,
                }
            }
        });
        // htslib opens the pipe by its /dev/fd name and reads it to the end.
        let from = PathBuf::from(format!("/dev/fd/{}", rx.as_raw_fd()));
        let built = rust_htslib::bam::index::build(
            &from,
            Some(&tmp),
            rust_htslib::bam::index::Type::Bai,
            THREADS,
        );
        // htslib stopped: a feeder still writing ends at its next block.
        // Reading the pipe to its end unblocks it, whoever else holds a
        // copy of the read end (a child process started meanwhile).
        stop.store(true, Ordering::SeqCst);
        let mut rx = rx;
        let _ = io::copy(&mut rx, &mut io::sink());
        let fed = feeder.join().ok().flatten();
        (built.is_ok(), fed)
    });
    let same = open_confined(reads, &job.roots).is_ok_and(|(_, m)| key(&m) == job.key);
    let ended = match fed {
        (_, _) if !same => Ended::Changed,
        (true, Some(n)) if n == size => {
            let kept = fs::set_permissions(&tmp, fs::Permissions::from_mode(0o600))
                .and_then(|()| fs::rename(&tmp, out));
            match kept {
                Ok(()) => {
                    let mut built = BUILT.lock().unwrap_or_else(PoisonError::into_inner);
                    match built.iter_mut().find(|(p, _)| p == reads) {
                        Some(b) => b.1 += 1,
                        None => built.push((reads.clone(), 1)),
                    }
                    drop(built);
                    evict(dir, out, CACHE_CAP);
                    Ended::Built
                }
                // Another viewer's eviction removed our stale .tmp while this
                // builder was suspended: let the next request build again.
                Err(e) if e.kind() == io::ErrorKind::NotFound => Ended::Changed,
                Err(_) => Ended::Refused(NOT_WRITTEN),
            }
        }
        _ => Ended::Refused(NOT_INDEXABLE),
    };
    let _ = fs::remove_file(&tmp);
    ended
}

/// Removes stale `.tmp` files left by crashed builds (older than 1 hour) and
/// then removes the least recently used indexes until the cache folder holds
/// at most `cap` bytes; never removes `keep` (a single index larger than
/// `cap` is kept alone).
fn evict(dir: &Path, keep: &Path, cap: u64) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    let now = SystemTime::now();
    let mut all: Vec<(SystemTime, u64, PathBuf)> = Vec::new();
    for e in entries.flatten() {
        let name = e.file_name();
        let name = name.to_string_lossy();
        let Ok(m) = e.metadata() else { continue };
        let Ok(mt) = m.modified() else { continue };
        if name.starts_with('.') && name.ends_with(".tmp") {
            if now
                .duration_since(mt)
                .is_ok_and(|age| age >= Duration::from_secs(3600))
            {
                let _ = fs::remove_file(e.path());
            }
            continue;
        }
        if is_entry(&name) {
            all.push((mt, m.len(), e.path()));
        }
    }
    let mut total: u64 = all.iter().map(|e| e.1).sum();
    all.sort();
    for (_, len, p) in all {
        if total <= cap {
            break;
        }
        if p != keep && fs::remove_file(&p).is_ok() {
            total -= len;
        }
    }
}

/// The bin of a BAI that holds htslib's counts of a reference.
const PSEUDO_BIN: u32 = 37450;

/// A reader of little-endian fields.
struct Cursor<'a>(&'a [u8]);

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        if self.0.len() < n {
            return None;
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Some(a)
    }

    fn count(&mut self) -> Option<usize> {
        usize::try_from(i32::from_le_bytes(self.take(4)?.try_into().ok()?)).ok()
    }

    fn u32(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(self.take(4)?.try_into().ok()?))
    }

    fn u64(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }
}

/// For each reference of the BAI `bai`, the counts of its mapped and
/// unmapped reads that htslib writes into the pseudo-bin, if it has that
/// bin. `None` when the bytes are not a BAI.
fn pseudo_bins(bai: &[u8]) -> Option<Vec<Option<(u64, u64)>>> {
    let mut c = Cursor(bai);
    if c.take(4)? != b"BAI\x01" {
        return None;
    }
    let mut refs = Vec::new();
    for _ in 0..c.count()? {
        let mut pseudo = None;
        for _ in 0..c.count()? {
            let bin = c.u32()?;
            let n_chunk = c.count()?;
            if bin == PSEUDO_BIN && n_chunk == 2 {
                c.take(16)?;
                pseudo = Some((c.u64()?, c.u64()?));
            } else {
                c.take(n_chunk.checked_mul(16)?)?;
            }
        }
        let n_intv = c.count()?;
        c.take(n_intv.checked_mul(8)?)?;
        refs.push(pseudo);
    }
    Some(refs)
}

/// Whether the BAI `theirs` says other counts than `ours`, the index the
/// viewer built: another number of references, or other mapped or unmapped
/// counts for one. Only a BAI that parses and has htslib's pseudo-bins can
/// say so. A valid index from another writer may differ byte for byte
/// (bins, linear index, no pseudo-bins), and that proves nothing.
fn counts_differ(ours: &[u8], theirs: &[u8]) -> bool {
    let (Some(o), Some(t)) = (pseudo_bins(ours), pseudo_bins(theirs)) else {
        return false;
    };
    if t.iter().all(Option::is_none) {
        return false;
    }
    // htslib writes no bins for a reference without reads.
    let at = |v: &[Option<(u64, u64)>], i: usize| v.get(i).copied().flatten().unwrap_or((0, 0));
    o.len() != t.len() || (0..o.len()).any(|i| at(&o, i) != at(&t, i))
}

/// The most bytes of a `.bai` beside the reads that are compared (256 MiB).
const SIDECAR_LIMIT: u64 = 256 << 20;

/// The name of the `.bai` beside the BAM `reads` (`<reads>.bai`, else
/// `<stem>.bai`) when its counts differ from those of the index the viewer
/// built, `built` ([`counts_differ`]): it may be stale. Never for a CRAM.
/// Each version of a `.bai` is compared once.
/// [`stale_sidecar`], confining the open of any `.bai` sidecar inside `roots`
/// when non-empty so a symlink out of the run folder is never opened.
pub(crate) fn stale_sidecar_within(reads: &Path, built: &Path, roots: &[&Path]) -> Option<String> {
    if is_cram(reads) {
        return None;
    }
    let roots_vec: Vec<PathBuf> = roots.iter().map(|r| r.to_path_buf()).collect();
    let mut beside = reads.as_os_str().to_owned();
    beside.push(".bai");
    let mut stem = reads.with_extension("").into_os_string();
    stem.push(".bai");
    let (side, f, m) = [PathBuf::from(beside), PathBuf::from(stem)]
        .into_iter()
        .find_map(|p| {
            let (f, m) = open_confined(&p, &roots_vec).ok()?;
            Some((p, f, m))
        })?;
    let id = (side.clone(), key(&m), built.to_owned());
    let known = COMPARED
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .iter()
        .find(|c| c.0 == id)
        .map(|c| c.1);
    let differs = match known {
        Some(d) => d,
        None => {
            // The files are read with no lock held.
            let mut theirs = Vec::new();
            let d = m.len() <= SIDECAR_LIMIT
                && f.take(SIDECAR_LIMIT).read_to_end(&mut theirs).is_ok()
                && fs::read(built).is_ok_and(|ours| counts_differ(&ours, &theirs));
            let mut compared = COMPARED.lock().unwrap_or_else(PoisonError::into_inner);
            if !compared.iter().any(|c| c.0 == id) {
                if compared.len() >= 16 {
                    compared.remove(0);
                }
                compared.push((id, d));
            }
            d
        }
    };
    differs.then(|| file_name(&side))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{Instant, UNIX_EPOCH};

    /// The reads whose next build panics before it reads a byte ([`run`]).
    static PANIC_AT: Mutex<Option<PathBuf>> = Mutex::new(None);
    /// The reads whose index [`state`] finds built between its check of the
    /// cache folder and its look at the builds: the index is written then.
    static BUILT_BETWEEN: Mutex<Option<PathBuf>> = Mutex::new(None);

    pub(super) fn before_build(reads: &Path) {
        let mut p = PANIC_AT.lock().unwrap_or_else(PoisonError::into_inner);
        if p.as_deref() == Some(reads) {
            *p = None;
            drop(p);
            panic!("a planted panic in the build of the reads index");
        }
    }

    pub(super) fn after_cache_check(reads: &Path, out: &Path) {
        let mut p = BUILT_BETWEEN.lock().unwrap_or_else(PoisonError::into_inner);
        if p.as_deref() == Some(reads) {
            *p = None;
            fs::write(out, b"built meanwhile").unwrap();
        }
    }

    /// This process's cache folder for the tests, and a folder for reads.
    fn folders(name: &str) -> (PathBuf, PathBuf) {
        let base = std::env::temp_dir().join(format!("og-live-reads-{}", std::process::id()));
        let cache = base.join("cache");
        set_cache_dir(&cache);
        let reads = base.join(name);
        fs::create_dir_all(&reads).unwrap();
        (cache_dir().unwrap(), reads)
    }

    fn has_job(reads: &Path) -> bool {
        JOBS.lock()
            .unwrap_or_else(PoisonError::into_inner)
            .iter()
            .any(|j| j.reads == reads)
    }

    #[test]
    fn a_change_time_in_the_future_ends_the_wait_after_settled() {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| d.as_secs() as i64);
        let t = Instant::now();
        let waits: Vec<_> = [now + 86_400, -1, i64::MAX]
            .into_iter()
            .enumerate()
            .map(|(i, ctime)| {
                let k = Key([0x5e77, i as i64, 1, 0, 0, ctime, 0]);
                let (tx, rx) = std::sync::mpsc::channel();
                thread::spawn(move || tx.send(settle(&k, || true)));
                (ctime, rx)
            })
            .collect();
        for (ctime, rx) in waits {
            assert_eq!(
                rx.recv_timeout(Duration::from_secs(10)),
                Ok(true),
                "the wait for a ctime of {ctime} did not end"
            );
        }
        assert!(t.elapsed() >= SETTLED, "{:?}", t.elapsed());
    }

    #[test]
    fn a_build_that_panics_leaves_no_job_behind() {
        let (_, dir) = folders("panic");
        let reads = dir.join("S.bam");
        fs::write(&reads, b"not a BAM").unwrap();
        *PANIC_AT.lock().unwrap() = Some(reads.clone());
        assert_eq!(state(&reads).unwrap().1, State::Preparing(0));
        let t = Instant::now();
        while has_job(&reads) {
            assert!(
                t.elapsed() < Duration::from_secs(20),
                "the job of a build that panicked is still listed"
            );
            thread::sleep(Duration::from_millis(50));
        }
        // The next request starts a new build, which ends.
        let t = Instant::now();
        loop {
            match state(&reads).unwrap().1 {
                State::Refused(why) => break assert_eq!(why, CUT_SHORT),
                s => assert!(t.elapsed() < Duration::from_secs(20), "{s:?}"),
            }
            thread::sleep(Duration::from_millis(50));
        }
    }

    #[test]
    fn an_index_built_during_the_lookup_is_not_built_again() {
        let (cache, dir) = folders("race");
        let reads = dir.join("S.bam");
        fs::write(&reads, b"not a BAM").unwrap();
        *BUILT_BETWEEN.lock().unwrap() = Some(reads.clone());
        let (k, s) = state(&reads).unwrap();
        assert_eq!(s, State::Ready(cache.join(entry(&reads, &k))));
        assert!(!has_job(&reads), "a second build of the same version");
    }

    #[test]
    fn a_worker_whose_version_was_built_meanwhile_builds_nothing() {
        let (cache, dir) = folders("meanwhile");
        let reads = dir.join("S.bam");
        fs::write(&reads, b"not a BAM").unwrap();
        let k = key(&File::open(&reads).unwrap().metadata().unwrap());
        let out = cache.join(entry(&reads, &k));
        fs::write(&out, b"kept").unwrap();
        let job = Arc::new(Job {
            reads: reads.clone(),
            roots: Vec::new(),
            key: k,
            done: AtomicU64::new(0),
            refused: Mutex::new(None),
        });
        JOBS.lock().unwrap().push(Arc::clone(&job));
        run(&job, &cache, &out);
        assert_eq!(fs::read(&out).unwrap(), b"kept");
        assert!(!is_refused(&job), "a build ran");
        assert!(!has_job(&reads));
    }

    #[test]
    fn the_cache_drops_the_least_recently_used_index_first() {
        let dir = std::env::temp_dir().join(format!("og-live-reads-evict-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let t0 = SystemTime::now() - Duration::from_secs(100);
        let name = |i: u8| format!("{:032x}.bai", i);
        for i in 0..4u8 {
            let p = dir.join(name(i));
            fs::write(&p, vec![0u8; 100]).unwrap();
            File::options()
                .write(true)
                .open(&p)
                .unwrap()
                .set_modified(t0 + Duration::from_secs(u64::from(i)))
                .unwrap();
        }
        // Not an index: never removed.
        fs::write(dir.join("notes.txt"), vec![0u8; 1000]).unwrap();
        // The oldest is the one being kept: the next two go.
        evict(&dir, &dir.join(name(0)), 200);
        let mut left: Vec<String> = fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        left.sort();
        assert_eq!(left, [name(0), name(3), "notes.txt".to_owned()]);
        assert!(is_entry(&name(9)) && !is_entry("notes.txt") && !is_entry(".x.bai.1.tmp"));
        fs::remove_dir_all(&dir).unwrap();
    }

    /// The bins of one reference: (bin, chunks).
    type Bins = Vec<(u32, Vec<(u64, u64)>)>;

    /// A BAI of `refs`, each with its bins and no linear index.
    fn bai(refs: &[Bins]) -> Vec<u8> {
        let mut out = b"BAI\x01".to_vec();
        out.extend((refs.len() as i32).to_le_bytes());
        for bins in refs {
            out.extend((bins.len() as i32).to_le_bytes());
            for (bin, chunks) in bins {
                out.extend(bin.to_le_bytes());
                out.extend((chunks.len() as i32).to_le_bytes());
                for (a, b) in chunks {
                    out.extend(a.to_le_bytes());
                    out.extend(b.to_le_bytes());
                }
            }
            out.extend(0i32.to_le_bytes());
        }
        out
    }

    #[test]
    fn a_bai_is_called_stale_only_by_htslibs_counts() {
        let pseudo = |m: u64, u: u64| (PSEUDO_BIN, vec![(0, 0), (m, u)]);
        let ours = bai(&[vec![(4681, vec![(1, 2)]), pseudo(30, 0)], vec![]]);
        assert_eq!(pseudo_bins(&ours), Some(vec![Some((30, 0)), None]));
        // The same counts, other bins: not stale.
        let same = bai(&[vec![(4682, vec![(5, 9)]), pseudo(30, 0)], vec![]]);
        assert!(!counts_differ(&ours, &same));
        // Other counts on a reference, or another number of references.
        let other = bai(&[vec![], vec![pseudo(1, 0)]]);
        assert!(counts_differ(&ours, &other));
        let more = bai(&[vec![pseudo(30, 0)], vec![], vec![]]);
        assert!(counts_differ(&ours, &more));
        // No pseudo-bins (another writer), not a BAI, or cut short: no claim.
        let plain = bai(&[vec![(4681, vec![(1, 2)])], vec![]]);
        assert!(!counts_differ(&ours, &plain));
        assert!(!counts_differ(&ours, b"stale"));
        assert!(!counts_differ(&ours, &other[..other.len() - 3]));
    }

    #[test]
    fn a_reads_generation_names_the_version() {
        let k = Key([1, 2, 3, 4, 5, 6, 7]);
        let g = generation(&k);
        assert!(g.len() == 16 && g.bytes().all(|b| b.is_ascii_hexdigit()));
        let mut later = k;
        later.0[6] += 1;
        assert_ne!(generation(&later), g, "a new ctime is a new version");
        assert_ne!(
            entry(Path::new("/a.bam"), &k),
            entry(Path::new("/b.bam"), &k)
        );
        assert!(entry(Path::new("/a.cram"), &k).ends_with(".crai"));
    }

    #[test]
    fn only_a_cram_3_needs_the_cram_end_marker() {
        let (_, dir) = folders("ends");
        let at = |name: &str, bytes: &[u8]| {
            let p = dir.join(name);
            fs::write(&p, bytes).unwrap();
            let f = File::open(&p).unwrap();
            has_end(&f, bytes.len() as u64, is_cram(&p))
        };
        assert!(!at("empty.cram", b""));
        assert!(!at("four.cram", b"CRAM"));
        assert!(!at("four.bam", b"\x1f\x8b\x08\x04"));
        assert!(at("v2.cram", b"CRAM\x02\x01 and no marker"));
        assert!(at("v4.cram", b"CRAM\x04\x00 and no marker"));
        assert!(!at("v3.cram", b"CRAM\x03\x00 and no marker"));
        let mut v3 = b"CRAM\x03\x00".to_vec();
        v3.extend(CRAM3_EOF);
        assert!(at("v3e.cram", &v3));
        let mut bam = b"BAM\x01".to_vec();
        bam.extend(BGZF_EOF);
        assert!(at("e.bam", &bam));
    }

    #[test]
    fn evict_removes_stale_tmp_files_and_keeps_fresh_tmp_and_oversized_keep() {
        let (_, dir) = folders("evict-tmp-and-cap");
        let stale_tmp = dir.join(".0123456789abcdef0123456789abcdef.bai.1.tmp");
        let fresh_tmp = dir.join(".fedcba9876543210fedcba9876543210.bai.2.tmp");
        let old_entry = dir.join("00000000000000000000000000000001.bai");
        let big_keep = dir.join("00000000000000000000000000000002.bai");
        fs::write(&stale_tmp, b"stale").unwrap();
        fs::write(&fresh_tmp, b"fresh").unwrap();
        fs::write(&old_entry, vec![0u8; 64]).unwrap();
        fs::write(&big_keep, vec![0u8; 256]).unwrap();
        let two_hours_ago = SystemTime::now() - Duration::from_secs(7200);
        File::options()
            .write(true)
            .open(&stale_tmp)
            .unwrap()
            .set_modified(two_hours_ago)
            .unwrap();
        File::options()
            .write(true)
            .open(&old_entry)
            .unwrap()
            .set_modified(two_hours_ago)
            .unwrap();
        // Cap is smaller than big_keep alone: old_entry and stale_tmp are removed,
        // while fresh_tmp and big_keep stay.
        evict(&dir, &big_keep, 100);
        assert!(!stale_tmp.exists(), "stale .tmp removed");
        assert!(fresh_tmp.exists(), "fresh .tmp kept");
        assert!(!old_entry.exists(), "older cache entry evicted");
        assert!(big_keep.exists(), "oversized keep entry stays alone");
    }
}
