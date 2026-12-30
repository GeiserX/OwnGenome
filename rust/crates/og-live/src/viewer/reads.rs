//! The index of a sample's reads (a BAM or a CRAM) that the viewer sends:
//! one og-live built itself from the reads file, never the file beside it.
//! A `.bai`, `.crai` or `.csi` beside the reads may be stale: igv.js then
//! seeks to the wrong places and reads silently go missing from the view.
//!
//! Built per version of the reads file (once while kept in the cache; cache
//! eviction, a removed temporary file or two processes starting together can
//! trigger another build). A version is the file's `Key`: device, inode,
//! size, mtime and ctime. Every normal write or rename moves the ctime, and
//! no user can set it, so a rewrite of the same size with its mtime put back
//! is a new version too; a same-size rewrite through a writable memory map
//! leaves metadata unchanged and is not detected. Builds run in the
//! background on one worker thread with an unbounded queue, once a file's
//! last change is at least `SETTLED` old (or `SETTLED` after the job was
//! queued, on a monotonic clock, when the ctime is in the future). The
//! builder reads the file through a pipe, so the viewer knows how far it is.
//! The index goes to the per-user cache folder ([`cache_dir`], mode 0700),
//! under a name made from the path and the key, and it is kept there across
//! restarts. The folder keeps at most [`CACHE_CAP`] bytes (least recently
//! used indexes go first; a single index larger than [`CACHE_CAP`] is kept
//! alone).
//!
//! While the build runs, the reads track is left out of the config with a
//! note that says how far it is, and every other track works.

use super::{Key, SETTLED, file_name, key};
use rustix::fs::{OFlags, fcntl_getfl, fcntl_setfl};
use sha2::{Digest, Sha256};
use std::collections::VecDeque;
use std::fs::{self, File};
use std::io::{self, Read, Write};
use std::os::fd::AsRawFd;
use std::os::unix::fs::{DirBuilderExt, FileExt, MetadataExt, OpenOptionsExt, PermissionsExt};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex, PoisonError};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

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
pub const NOT_STARTED: &str =
    "the reads index builder could not start right now: reload the page to try again";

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

/// Opens a cache entry at `path` without following symlinks and verifies it
/// is a regular file owned by this effective user.
pub(super) fn open_cache_entry(path: &Path, write: bool) -> io::Result<(File, fs::Metadata)> {
    let flags = (OFlags::NOFOLLOW | OFlags::NONBLOCK).bits() as i32;
    let file = fs::OpenOptions::new()
        .read(true)
        .write(write)
        .custom_flags(flags)
        .open(path)?;
    let meta = file.metadata()?;
    if !meta.is_file() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cache entry is not a regular file",
        ));
    }
    if meta.uid() != rustix::process::geteuid().as_raw() {
        return Err(io::Error::new(
            io::ErrorKind::PermissionDenied,
            "cache entry belongs to another account",
        ));
    }
    fcntl_setfl(&file, fcntl_getfl(&file)? - OFlags::NONBLOCK)?;
    Ok((file, meta))
}

/// A build of one version of one reads file.
struct Job {
    reads: PathBuf,
    roots: Vec<PathBuf>,
    key: Key,
    ready_at: Instant,
    done: AtomicU64,
    refused: Mutex<Option<&'static str>>,
}

struct WorkItem {
    job: Arc<Job>,
    dir: PathBuf,
    out: PathBuf,
}

struct WorkerState {
    running: bool,
    queue: VecDeque<WorkItem>,
}

/// The builds that run, wait to run, or were refused, by reads file and
/// version. A build that ends with an index leaves the list: the file in
/// the cache folder says it is done.
static JOBS: Mutex<Vec<Arc<Job>>> = Mutex::new(Vec::new());
/// The single worker thread's state and unbounded job queue.
/// Lock order when both locks are taken: `JOBS`, then `WORKER.0`.
static WORKER: (Mutex<WorkerState>, Condvar) = (
    Mutex::new(WorkerState {
        running: false,
        queue: VecDeque::new(),
    }),
    Condvar::new(),
);
/// The cache folder [`set_cache_dir`] set, if any.
static CACHE_DIR: Mutex<Option<PathBuf>> = Mutex::new(None);
/// How many builds of each reads file ran to the end in this process.
static BUILT: Mutex<Vec<(PathBuf, u64)>> = Mutex::new(Vec::new());
/// Per-process sequence counter for temporary file names.
static TMP_SEQ: AtomicU64 = AtomicU64::new(0);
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

/// Monotonic deadline at which `k` is considered settled for building.
fn settle_deadline(k: &Key) -> Instant {
    Instant::now() + SETTLED.saturating_sub(k.ctime_age())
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
    if let Ok((f, _)) = open_cache_entry(&out, true) {
        let _ = f.set_modified(SystemTime::now());
        return Ok((k, State::Ready(out)));
    }
    #[cfg(test)]
    tests::after_cache_check(reads, &out);
    let mut jobs = JOBS.lock().unwrap_or_else(PoisonError::into_inner);
    // A build that ended since the check above left the list and the index.
    if let Ok((f, _)) = open_cache_entry(&out, true) {
        drop(jobs);
        let _ = f.set_modified(SystemTime::now());
        return Ok((k, State::Ready(out)));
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
        ready_at: settle_deadline(&k),
        done: AtomicU64::new(0),
        refused: Mutex::new(None),
    });
    jobs.push(Arc::clone(&job));
    let mut worker = WORKER.0.lock().unwrap_or_else(PoisonError::into_inner);
    worker.queue.push_back(WorkItem {
        job: Arc::clone(&job),
        dir,
        out,
    });
    if !worker.running {
        if spawn_worker().is_err() {
            worker.queue.pop_back();
            jobs.retain(|j| !Arc::ptr_eq(j, &job));
            return Ok((k, State::Refused(NOT_STARTED)));
        }
        worker.running = true;
    } else {
        WORKER.1.notify_one();
    }
    Ok((k, State::Preparing(0)))
}

fn spawn_worker() -> io::Result<()> {
    #[cfg(test)]
    if tests::take_fail_spawn() {
        return Err(io::Error::other("injected worker spawn failure"));
    }
    thread::Builder::new()
        .name("og-reads-index".into())
        .spawn(worker_loop)
        .map(|_| ())
}

/// Resets `WORKER.0.running = false` if `worker_loop` ever exits abnormally.
struct WorkerExit;

impl Drop for WorkerExit {
    fn drop(&mut self) {
        let mut worker = WORKER.0.lock().unwrap_or_else(PoisonError::into_inner);
        worker.running = false;
    }
}

/// Runs queued reads index builds one at a time on a single worker thread.
/// Catches panics per build so one fault never stops the remaining queue,
/// and exits cleanly once the queue is empty.
fn worker_loop() {
    let _exit = WorkerExit;
    loop {
        let item = {
            let mut worker = WORKER.0.lock().unwrap_or_else(PoisonError::into_inner);
            loop {
                if worker.queue.is_empty() {
                    worker.running = false;
                    return;
                }
                let now = Instant::now();
                if let Some(pos) = worker.queue.iter().position(|w| w.job.ready_at <= now) {
                    break worker.queue.remove(pos).expect("index in bounds");
                }
                let earliest = worker
                    .queue
                    .iter()
                    .map(|w| w.job.ready_at)
                    .min()
                    .expect("queue is non-empty");
                let wait = earliest
                    .saturating_duration_since(now)
                    .min(Duration::from_millis(250));
                worker = WORKER
                    .1
                    .wait_timeout(worker, wait)
                    .unwrap_or_else(PoisonError::into_inner)
                    .0;
            }
        };
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            run(&item.job, &item.dir, &item.out);
        }));
    }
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
/// Confines the open of `reads` inside `roots` when non-empty.
pub(super) fn peek_within(reads: &Path, roots: &[&Path]) -> io::Result<(Key, State)> {
    let roots_vec: Vec<PathBuf> = roots.iter().map(|r| r.to_path_buf()).collect();
    let k = key(&open_confined(reads, &roots_vec)?.1);
    let dir = match cache_dir() {
        Ok(d) => d,
        Err(why) => return Ok((k, State::Refused(why))),
    };
    let out = dir.join(entry(reads, &k));
    if open_cache_entry(&out, false).is_ok() {
        return Ok((k, State::Ready(out)));
    }
    let jobs = JOBS.lock().unwrap_or_else(PoisonError::into_inner);
    if open_cache_entry(&out, false).is_ok() {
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
    if !settle(job.ready_at, still) {
        return;
    }
    // Another process or worker built this version while this one waited.
    if open_cache_entry(out, false).is_ok() {
        return;
    }
    #[cfg(test)]
    tests::before_build(&job.reads);
    if let Ended::Refused(why) = build(job, dir, out) {
        leave.refused = Some(why);
    }
}

/// Waits until the monotonic deadline `ready_at` has elapsed, returning false
/// as soon as `still` says the file is no longer that version.
fn settle(ready_at: Instant, still: impl Fn() -> bool) -> bool {
    loop {
        let wait = ready_at.saturating_duration_since(Instant::now());
        if wait.is_zero() {
            return still();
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

/// Creates a unique, private (`0600`) temporary file exclusively inside `dir`
/// for one build attempt of `out`. Two processes sharing a PID and cache
/// folder never collide on the same temporary path.
fn create_unique_tmp(dir: &Path, out: &Path) -> io::Result<PathBuf> {
    let name = out.file_name().unwrap_or_default().to_string_lossy();
    let pid = std::process::id();
    for _ in 0..16 {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let mut rand = [0u8; 8];
        if let Ok(mut u) = File::open("/dev/urandom")
            && u.read_exact(&mut rand).is_ok()
        {
        } else {
            let t = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map_or(0, |d| d.as_nanos() as u64);
            rand = (t ^ seq.rotate_left(17)).to_le_bytes();
        }
        let hex: String = rand.iter().map(|b| format!("{b:02x}")).collect();
        let tmp = dir.join(format!(".{name}.{pid}.{seq}.{hex}.tmp"));
        match fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .mode(0o600)
            .open(&tmp)
        {
            Ok(_) => return Ok(tmp),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(io::Error::new(
        io::ErrorKind::AlreadyExists,
        "could not allocate unique temporary index path",
    ))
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
    let Ok(tmp) = create_unique_tmp(dir, out) else {
        return Ended::Refused(NOT_WRITTEN);
    };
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
            #[cfg(test)]
            tests::before_publish(reads, &tmp);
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
        let path = e.path();
        let Ok(m) = fs::symlink_metadata(&path) else {
            continue;
        };
        let Ok(mt) = m.modified() else { continue };
        if name.starts_with('.') && name.ends_with(".tmp") {
            if now
                .duration_since(mt)
                .is_ok_and(|age| age >= Duration::from_secs(3600))
            {
                let _ = fs::remove_file(&path);
            }
            continue;
        }
        if m.is_file() && is_entry(&name) {
            all.push((mt, m.len(), path));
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
/// Confines the open of any `.bai` sidecar inside `roots` when non-empty so
/// a symlink out of the run folder is never opened, and opens `built` via
/// [`open_cache_entry`] so a cache symlink is never followed.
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
            let mut ours = Vec::new();
            let d = m.len() <= SIDECAR_LIMIT
                && f.take(SIDECAR_LIMIT).read_to_end(&mut theirs).is_ok()
                && open_cache_entry(built, false).is_ok_and(|(bf, bm)| {
                    bm.len() <= SIDECAR_LIMIT
                        && bf.take(SIDECAR_LIMIT).read_to_end(&mut ours).is_ok()
                        && counts_differ(&ours, &theirs)
                });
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
    use std::os::unix::fs::symlink;
    use std::sync::mpsc;

    /// Serializes tests that install global worker/spawn hooks.
    static WORKER_TEST_LOCK: Mutex<()> = Mutex::new(());
    /// The reads whose next build panics before it reads a byte ([`run`]).
    static PANIC_AT: Mutex<Option<PathBuf>> = Mutex::new(None);
    /// The reads whose index [`state`] finds built between its check of the
    /// cache folder and its look at the builds: the index is written then.
    static BUILT_BETWEEN: Mutex<Option<PathBuf>> = Mutex::new(None);
    /// The reads whose next build removes its `.tmp` just before publish.
    static REMOVE_TMP_ONCE: Mutex<Option<PathBuf>> = Mutex::new(None);
    /// Injects a one-shot worker thread spawn failure.
    static FAIL_SPAWN: AtomicBool = AtomicBool::new(false);
    /// Pauses the build of one specific path until released by a test.
    type BlockHook = (PathBuf, mpsc::Sender<()>, Arc<(Mutex<bool>, Condvar)>);
    static BLOCK_BUILD: Mutex<Option<BlockHook>> = Mutex::new(None);

    pub(super) fn take_fail_spawn() -> bool {
        FAIL_SPAWN.swap(false, Ordering::SeqCst)
    }

    pub(super) fn before_build(reads: &Path) {
        let block = {
            let mut b = BLOCK_BUILD.lock().unwrap_or_else(PoisonError::into_inner);
            if b.as_ref().is_some_and(|(p, _, _)| p == reads) {
                b.take()
            } else {
                None
            }
        };
        if let Some((_, entered, gate)) = block {
            let _ = entered.send(());
            let mut open = gate.0.lock().unwrap_or_else(PoisonError::into_inner);
            while !*open {
                open = gate.1.wait(open).unwrap_or_else(PoisonError::into_inner);
            }
        }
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

    pub(super) fn before_publish(reads: &Path, tmp: &Path) {
        let mut p = REMOVE_TMP_ONCE
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        if p.as_deref() == Some(reads) {
            *p = None;
            let _ = fs::remove_file(tmp);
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

    fn write_tiny_bam(path: &Path) {
        let mut seed = 11;
        let seq = og_browser::synthetic::sequence(&mut seed, 200);
        let contigs = vec![("chr1".to_owned(), seq.clone())];
        let reads = vec![(0usize, 10i64, seq[10..40].to_owned())];
        og_browser::synthetic::write_bam(path, &contigs, &reads);
    }

    fn has_job(reads: &Path) -> bool {
        JOBS.lock()
            .unwrap_or_else(PoisonError::into_inner)
            .iter()
            .any(|j| j.reads == reads)
    }

    fn wait_worker_idle() {
        let deadline = Instant::now() + Duration::from_secs(30);
        loop {
            let idle = {
                let w = WORKER.0.lock().unwrap_or_else(PoisonError::into_inner);
                !w.running && w.queue.is_empty()
            };
            if idle {
                return;
            }
            assert!(Instant::now() < deadline, "worker did not drain");
            thread::sleep(Duration::from_millis(20));
        }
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
                let deadline = settle_deadline(&k);
                let (tx, rx) = mpsc::channel();
                thread::spawn(move || tx.send(settle(deadline, || true)));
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
    fn future_dated_reads_settle_even_past_seen_table_limit() {
        let future = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| d.as_secs() as i64)
            + 86_400;
        // More than the 256-entry VCF SEEN table: every reads key gets its own
        // monotonic deadline and never resets when other keys are checked.
        let keys: Vec<Key> = (0..300i64)
            .map(|i| Key([0x9999, i, 10, 0, 0, future, 0]))
            .collect();
        let t = Instant::now();
        let deadlines: Vec<Instant> = keys.iter().map(settle_deadline).collect();
        // Flood VCF's shared SEEN table with unrelated keys too.
        for k in &keys {
            let _ = k.age();
        }
        assert!(settle(deadlines[0], || true));
        assert!(Instant::now() >= deadlines[0]);
        assert!(t.elapsed() >= SETTLED && t.elapsed() < Duration::from_secs(10));
        // All remaining deadlines already elapsed alongside deadline[0].
        assert!(settle(deadlines[299], || true));
    }

    #[test]
    fn a_build_that_panics_leaves_no_job_behind() {
        let _lock = WORKER_TEST_LOCK
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        let (_, dir) = folders("panic");
        let reads = dir.join("S.bam");
        let other = dir.join("S_after_panic.bam");
        fs::write(&reads, b"not a BAM").unwrap();
        write_tiny_bam(&other);
        *PANIC_AT.lock().unwrap() = Some(reads.clone());
        assert_eq!(state(&reads).unwrap().1, State::Preparing(0));
        // Queue a valid BAM behind the panicking build: the worker must catch
        // the panic and still finish this second job.
        assert_eq!(state(&other).unwrap().1, State::Preparing(0));
        let t = Instant::now();
        while has_job(&reads) {
            assert!(
                t.elapsed() < Duration::from_secs(20),
                "the job of a build that panicked is still listed"
            );
            thread::sleep(Duration::from_millis(50));
        }
        let t = Instant::now();
        loop {
            match state(&other).unwrap().1 {
                State::Ready(p) => {
                    assert!(open_cache_entry(&p, false).is_ok());
                    break;
                }
                s => assert!(
                    t.elapsed() < Duration::from_secs(20),
                    "worker died after panic; queued BAM stuck in {s:?}"
                ),
            }
            thread::sleep(Duration::from_millis(50));
        }
        // The next request for the panicking file starts a new build, which ends.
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
    fn many_queued_runs_behind_a_slow_build_all_become_ready() {
        let _lock = WORKER_TEST_LOCK
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        wait_worker_idle();
        let (_, dir) = folders("many-queued");
        let bams: Vec<PathBuf> = (0..20)
            .map(|i| {
                let p = dir.join(format!("run-{i:02}.bam"));
                write_tiny_bam(&p);
                p
            })
            .collect();
        let (entered_tx, entered_rx) = mpsc::channel();
        let gate = Arc::new((Mutex::new(false), Condvar::new()));
        *BLOCK_BUILD.lock().unwrap_or_else(PoisonError::into_inner) =
            Some((bams[0].clone(), entered_tx, Arc::clone(&gate)));

        // Start the first run and wait until the worker is blocked inside it.
        assert_eq!(state(&bams[0]).unwrap().1, State::Preparing(0));
        entered_rx
            .recv_timeout(Duration::from_secs(15))
            .expect("first build never reached block hook");

        // Queue 19 more runs behind the slow build: none may be refused.
        for p in &bams[1..] {
            assert_eq!(
                state(p).unwrap().1,
                State::Preparing(0),
                "queued run {} was not Preparing",
                p.display()
            );
        }
        // Release the slow first build.
        {
            let mut open = gate.0.lock().unwrap_or_else(PoisonError::into_inner);
            *open = true;
            gate.1.notify_all();
        }
        let deadline = Instant::now() + Duration::from_secs(30);
        for p in &bams {
            loop {
                match state(p).unwrap().1 {
                    State::Ready(idx) => {
                        assert!(open_cache_entry(&idx, false).is_ok());
                        break;
                    }
                    State::Preparing(_) => {
                        assert!(
                            Instant::now() < deadline,
                            "queued run {} did not finish",
                            p.display()
                        );
                        thread::sleep(Duration::from_millis(50));
                    }
                    State::Refused(why) => {
                        panic!("queued run {} unexpectedly refused: {why}", p.display());
                    }
                }
            }
        }
    }

    #[test]
    fn spawn_failure_refuses_and_next_request_retries() {
        let _lock = WORKER_TEST_LOCK
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        wait_worker_idle();
        let (_, dir) = folders("spawn-fail");
        let bam = dir.join("S.bam");
        write_tiny_bam(&bam);

        FAIL_SPAWN.store(true, Ordering::SeqCst);
        assert_eq!(state(&bam).unwrap().1, State::Refused(NOT_STARTED));
        assert!(!has_job(&bam), "failed spawn left a stuck job behind");

        // The next request retries and builds the real index.
        assert_eq!(state(&bam).unwrap().1, State::Preparing(0));
        let deadline = Instant::now() + Duration::from_secs(20);
        loop {
            match state(&bam).unwrap().1 {
                State::Ready(idx) => {
                    assert!(open_cache_entry(&idx, false).is_ok());
                    break;
                }
                State::Preparing(_) => {
                    assert!(Instant::now() < deadline, "retry after spawn failure stuck");
                    thread::sleep(Duration::from_millis(50));
                }
                State::Refused(why) => panic!("retry refused: {why}"),
            }
        }
    }

    #[test]
    fn cache_entry_symlink_is_refused_and_never_touched_or_served() {
        let _lock = WORKER_TEST_LOCK
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        let (cache, dir) = folders("cache-symlink");
        let bam = dir.join("S.bam");
        write_tiny_bam(&bam);
        let k = key(&File::open(&bam).unwrap().metadata().unwrap());
        let out = cache.join(entry(&bam, &k));
        let _ = fs::remove_file(&out);

        let outside = dir.join("outside-secret.bai");
        let mut stale_bytes = Vec::new();
        stale_bytes.extend_from_slice(b"BAI\x01");
        stale_bytes.extend_from_slice(&1u32.to_le_bytes());
        stale_bytes.extend_from_slice(&1u32.to_le_bytes());
        stale_bytes.extend_from_slice(&PSEUDO_BIN.to_le_bytes());
        stale_bytes.extend_from_slice(&2u32.to_le_bytes());
        stale_bytes.extend_from_slice(&0u64.to_le_bytes());
        stale_bytes.extend_from_slice(&0u64.to_le_bytes());
        stale_bytes.extend_from_slice(&999u64.to_le_bytes());
        stale_bytes.extend_from_slice(&0u64.to_le_bytes());
        stale_bytes.extend_from_slice(&0u32.to_le_bytes());
        fs::write(&outside, &stale_bytes).unwrap();
        let old_time = SystemTime::now() - Duration::from_secs(7200);
        File::options()
            .write(true)
            .open(&outside)
            .unwrap()
            .set_modified(old_time)
            .unwrap();
        let before_mtime = fs::metadata(&outside).unwrap().modified().unwrap();

        symlink(&outside, &out).unwrap();
        // A symlink at the cache entry must never open, compare, or count as Ready.
        assert!(open_cache_entry(&out, false).is_err());
        assert!(open_cache_entry(&out, true).is_err());
        assert!(matches!(
            peek_within(&bam, &[]).unwrap().1,
            State::Preparing(0)
        ));
        let side = dir.join("S.bam.bai");
        fs::write(&side, &stale_bytes).unwrap();
        assert_eq!(stale_sidecar_within(&bam, &out, &[]), None);

        // state() refuses the symlink as a cache hit, does not touch outside's
        // mtime, and builds a real index that atomically replaces the symlink.
        assert_eq!(state(&bam).unwrap().1, State::Preparing(0));
        assert_eq!(
            fs::metadata(&outside).unwrap().modified().unwrap(),
            before_mtime,
            "cache symlink touched outside target mtime"
        );
        let deadline = Instant::now() + Duration::from_secs(20);
        loop {
            match state(&bam).unwrap().1 {
                State::Ready(idx) => {
                    assert_eq!(idx, out);
                    assert!(
                        !fs::symlink_metadata(&out).unwrap().file_type().is_symlink(),
                        "cache entry is still a symlink"
                    );
                    assert!(open_cache_entry(&out, false).is_ok());
                    break;
                }
                State::Preparing(_) => {
                    assert!(Instant::now() < deadline, "build did not replace symlink");
                    thread::sleep(Duration::from_millis(50));
                }
                State::Refused(why) => panic!("unexpected refusal: {why}"),
            }
        }
        assert_eq!(
            fs::read(&outside).unwrap(),
            stale_bytes,
            "outside target was modified"
        );
    }

    #[test]
    fn create_unique_tmp_gives_distinct_exclusive_files() {
        let (_, dir) = folders("unique-tmp");
        let out = dir.join("0123456789abcdef0123456789abcdef.bai");
        let a = create_unique_tmp(&dir, &out).unwrap();
        let b = create_unique_tmp(&dir, &out).unwrap();
        assert_ne!(a, b, "two attempts shared a temporary file");
        for p in [&a, &b] {
            let m = fs::symlink_metadata(p).unwrap();
            assert!(m.is_file());
            assert_eq!(m.mode() & 0o777, 0o600);
            let _ = fs::remove_file(p);
        }
    }

    #[test]
    fn removed_tmp_before_publish_allows_next_request_to_build_ready() {
        let _lock = WORKER_TEST_LOCK
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        let (_, dir) = folders("tmp-removed-retry");
        let bam = dir.join("S.bam");
        write_tiny_bam(&bam);

        *REMOVE_TMP_ONCE
            .lock()
            .unwrap_or_else(PoisonError::into_inner) = Some(bam.clone());
        assert_eq!(state(&bam).unwrap().1, State::Preparing(0));
        let deadline = Instant::now() + Duration::from_secs(20);
        while has_job(&bam) {
            assert!(
                Instant::now() < deadline,
                "first build did not leave JOBS after missing .tmp"
            );
            thread::sleep(Duration::from_millis(50));
        }
        // Must not be refused; next state() starts a fresh build that reaches Ready.
        assert_eq!(state(&bam).unwrap().1, State::Preparing(0));
        let deadline = Instant::now() + Duration::from_secs(20);
        loop {
            match state(&bam).unwrap().1 {
                State::Ready(idx) => {
                    assert!(open_cache_entry(&idx, false).is_ok());
                    break;
                }
                State::Preparing(_) => {
                    assert!(Instant::now() < deadline, "retry after removed .tmp stuck");
                    thread::sleep(Duration::from_millis(50));
                }
                State::Refused(why) => panic!("removed .tmp refused permanently: {why}"),
            }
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
            ready_at: Instant::now(),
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
