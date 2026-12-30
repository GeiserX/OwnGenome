//! `og view serve`: the local genome viewer. It serves igv.js and one
//! sample's reads and calls on 127.0.0.1, and nothing else from the disk:
//!
//! ```text
//!   /                 index.html of --assets (assets/viewer)
//!   /viewer.js        the page's script, from --assets
//!   /igv.min.js       the pinned igv.js release owngenome-view.sh checked by sha256
//!   /config.json      the reference, the tracks and the start locus (build_config)
//!   /data/<n>/<name>  the n-th file of the config, its name percent-encoded in
//!                     the URL: the reference FASTA and its .fai; for the BAM or
//!                     CRAM and the index this server builds for it
//!                     ([`reads`]), the VCF and the SV VCF, and the .tbi it
//!                     builds for each ([`vcf_index`]), the URL is
//!                     /data/<n>/<generation>/<name> ([`open_slot`])
//! ```
//!
//! `scripts/owngenome-view.sh` finds the sample's files and runs it. The
//! server binds 127.0.0.1 only (there is no bind option), answers byte-range
//! requests (igv.js reads a BAM, CRAM, FASTA or indexed VCF in pieces), and
//! sends a Content-Security-Policy that keeps the page on this server, so
//! igv.js's own calls to outside services are blocked by the browser.
//!
//! It has no login and needs none on loopback, but every account on the
//! machine can reach 127.0.0.1. Two requests are refused with 403: a `Host`
//! header that is not 127.0.0.1, localhost or `[::1]` (a web page reaching it
//! through a DNS name pointed at 127.0.0.1), and a request a proxy forwarded
//! (a `Forwarded`, `X-Forwarded-*` or `X-Real-IP` header): a reverse proxy
//! would hand the sample to whoever reaches the proxy, and the viewer has no
//! password to stop them. An ssh port forward adds no such header, so the
//! documented way to reach a remote viewer keeps working.
//!
//! The live site's server reuses [`sample_files`], [`build_config`],
//! [`parse_range`] and the policies here for its per-run viewer.

use crate::state::{obj, s};
use pycompat::json::{self, Dump, Value};
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufReader, Cursor, Read, Seek, SeekFrom, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::os::unix::fs::MetadataExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, PoisonError, mpsc};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

/// The only address the viewer listens on.
pub const BIND: &str = "127.0.0.1";
/// The port when none is given; the report's Viewer links use it.
pub const DEFAULT_PORT: u16 = 8765;
/// The policy of every answer: the page talks to this server only.
pub const CSP: &str = "default-src 'none'; script-src 'self'; connect-src 'self'; img-src 'self' data: blob:; \
     style-src 'self' 'unsafe-inline'; font-src 'self' data:; worker-src 'self' blob:; \
     base-uri 'none'; form-action 'none'; frame-ancestors 'none'";
/// The live site's viewer: the same policy, but a page of the same site may
/// frame it (the genome map's reads panel).
pub const LIVE_CSP: &str = "default-src 'none'; script-src 'self'; connect-src 'self'; img-src 'self' data: blob:; \
     style-src 'self' 'unsafe-inline'; font-src 'self' data:; worker-src 'self' blob:; \
     base-uri 'none'; form-action 'none'; frame-ancestors 'self'";
/// The `Host` names a request may carry (its port aside).
const ALLOWED_HOSTS: [&str; 3] = ["127.0.0.1", "localhost", "[::1]"];
/// Why a forwarded request is refused.
const FORWARDED_TEXT: &str = "the viewer has no password, so it does not answer a request a proxy \
     forwarded: reach it over an ssh port forward instead (docs/viewer.md)";
/// How much of a file one write sends.
const CHUNK: usize = 1 << 20;

const USAGE: &str = "usage: og view serve --sample NAME --fasta FASTA --igv-js FILE --assets DIR\n\
     \x20                    [--reads BAM|CRAM] [--vcf VCF] [--sv-vcf VCF] [--locus LOCUS] [--port N]\n";

/// What `og view serve --help` prints after `USAGE`: what the command
/// does, each option and the docs page. An error prints `USAGE` alone.
pub const HELP: &str = "
The genome viewer: igv.js over one sample's reads and calls, served on
127.0.0.1 until you stop it with Ctrl+C. ./scripts/owngenome-view.sh SAMPLE
[LOCUS] starts it with the sample's own files.

options:
  --sample NAME      the sample, named on the page (required)
  --fasta FASTA      the reference; its .fai must sit beside it (required)
  --igv-js FILE      igv.min.js (required)
  --assets DIR       the folder with the viewer's index.html and viewer.js
                     (required)
  --reads BAM|CRAM   the reads (the viewer builds its own index)
  --vcf VCF          the small-variant VCF
  --sv-vcf VCF       the structural-variant VCF
  --locus LOCUS      where it opens: chr17, chr17:43045000 or
                     chr17:43044000-43046000 (default: the first contig)
  --port N           the port (default 8765, which the report's links use)

Docs: https://geiserx.github.io/OwnGenome/viewer/
";

/// The contig names and lengths of a `.fai`, in order.
pub fn read_fai(fai: &Path) -> Result<Vec<(String, u64)>, String> {
    let text =
        fs::read_to_string(fai).map_err(|e| format!("cannot read {}: {e}", fai.display()))?;
    let mut out = Vec::new();
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        if p.len() >= 2 && !p[0].is_empty() {
            let len = p[1].trim().parse::<u64>().map_err(|_| {
                format!(
                    "{}: '{}' is not the length of {}",
                    fai.display(),
                    p[1],
                    p[0]
                )
            })?;
            out.push((p[0].to_owned(), len));
        }
    }
    if out.is_empty() {
        return Err(format!("{} names no contig", fai.display()));
    }
    Ok(out)
}

/// `chr`, `chr:pos` or `chr:start-end` split into its parts; `None` when
/// the text has another shape. A position is digits with optional commas,
/// starting with a digit.
fn split_locus(locus: &str) -> Option<(&str, Option<&str>, Option<&str>)> {
    let name_end = locus
        .find(|c: char| !(c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-')))
        .unwrap_or(locus.len());
    let (name, rest) = locus.split_at(name_end);
    if name.is_empty() {
        return None;
    }
    let pos = |s: &str| {
        s.starts_with(|c: char| c.is_ascii_digit())
            && s.chars().all(|c| c.is_ascii_digit() || c == ',')
    };
    if rest.is_empty() {
        return Some((name, None, None));
    }
    let rest = rest.strip_prefix(':')?;
    let (start, end) = match rest.split_once('-') {
        Some((s, e)) => (s, Some(e)),
        None => (rest, None),
    };
    if !pos(start) || end.is_some_and(|e| !pos(e)) {
        return None;
    }
    Some((name, Some(start), end))
}

/// A position as written (commas allowed); `None` past `u64`.
fn position(text: &str) -> Option<u64> {
    text.replace(',', "").parse().ok()
}

/// The locus as igv.js reads it (`chr`, `chr:pos` or `chr:start-end`),
/// checked against the reference: the contig exists, each position lies on
/// it, and the end does not come before the start. The first contig when
/// none is given.
pub fn check_locus(locus: Option<&str>, contigs: &[(String, u64)]) -> Result<String, String> {
    let Some(locus) = locus.filter(|l| !l.is_empty()) else {
        return Ok(contigs[0].0.clone());
    };
    let Some((name, start, end)) = split_locus(locus) else {
        return Err(format!(
            "'{locus}' is not a locus: give chr1, chr1:12345 or chr1:12000-13000"
        ));
    };
    let Some(&(_, len)) = contigs.iter().find(|(n, _)| n == name) else {
        return Err(format!("'{name}' is not a contig of the reference"));
    };
    let mut at = Vec::new();
    for x in [start, end].into_iter().flatten() {
        match position(x) {
            Some(p) if (1..=len).contains(&p) => at.push(p),
            _ => return Err(format!("{x} is outside {name} (1 to {len})")),
        }
    }
    if let [s, e] = at[..]
        && e < s
    {
        return Err(format!(
            "'{locus}' ends before it starts: give the smaller position first, as in {name}:{e}-{s}"
        ));
    }
    Ok(locus.to_owned())
}

/// `path` with `suffix` added to its name.
fn plus(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

/// The reads, the small-variant VCF and the SV VCF of a sample folder, by
/// the names the steps write; `None` for one that is not there.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SampleFiles {
    pub reads: Option<PathBuf>,
    pub vcf: Option<PathBuf>,
    pub sv_vcf: Option<PathBuf>,
}

/// The files of `sample_dir`, as `scripts/owngenome-view.sh` picks them
/// with none of `READS`, `VCF`, `SV_VCF`, `ALIGN_DIR` or `VCF_DIR` set: the
/// BAM, else the CRAM, of `aligned/`; the VCF of `vcf/`; and Manta's
/// diploid SVs (step 4), else step 22's consensus. Manta comes first because
/// the consensus keeps only the calls two callers agree on, and the reads
/// are where a call one caller made gets checked.
pub fn sample_files(sample_dir: &Path, sample: &str) -> SampleFiles {
    let first = |names: &[String]| {
        names
            .iter()
            .map(|n| sample_dir.join(n))
            .find(|p| p.is_file())
    };
    SampleFiles {
        reads: first(&[
            format!("aligned/{sample}_sorted.bam"),
            format!("aligned/{sample}_sorted.cram"),
        ]),
        vcf: first(&[format!("vcf/{sample}.vcf.gz")]),
        sv_vcf: first(&[
            "manta/results/variants/diploidSV.vcf.gz".to_owned(),
            format!("sv_merged/{sample}_sv_consensus.vcf.gz"),
        ]),
    }
}

/// `urllib.parse.quote` of a file name: every byte but letters, digits and
/// `_.-~/` as `%XX`.
pub fn quote(name: &str) -> String {
    let mut out = String::new();
    for b in name.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-' | b'~' | b'/') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

/// `urllib.parse.unquote`: each `%XX` as its byte, read as UTF-8 with
/// replacement; a `%` without two hex digits stays as it is.
pub fn unquote(text: &str) -> String {
    let b = text.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        let hex = |c: u8| (c as char).to_digit(16);
        if b[i] == b'%'
            && i + 2 < b.len()
            && let (Some(h), Some(l)) = (hex(b[i + 1]), hex(b[i + 2]))
        {
            out.push((h * 16 + l) as u8);
            i += 3;
        } else {
            out.push(b[i]);
            i += 1;
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// A file the viewer may send: one on disk, a VCF, or the `.tbi` it builds
/// in memory from the VCF at that path ([`vcf_index`]); the reads (a BAM or
/// CRAM), or the index it builds from the reads at that path ([`reads`]).
/// An index beside a VCF or beside the reads is never sent: it may be
/// stale, or another file's.
///
/// The URL of a VCF or of the reads, and of its index, carries a
/// generation (`data/<n>/<generation>/<name>`): both answer only while the
/// file is still the one that generation names, so a page never reads one
/// version of a file through the index of another ([`open_slot`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Served {
    File(PathBuf),
    Vcf(PathBuf),
    PrivateTbi(PathBuf),
    Reads(PathBuf),
    ReadsIndex(PathBuf),
}

impl Served {
    /// The file on disk: the file itself, or the VCF of a private index.
    pub fn path(&self) -> &Path {
        match self {
            Served::File(p)
            | Served::Vcf(p)
            | Served::PrivateTbi(p)
            | Served::Reads(p)
            | Served::ReadsIndex(p) => p,
        }
    }

    /// The name its URL ends with. A private index is `<VCF name>.tbi`, the
    /// ending readers expect of a tabix index, or `<reads name>.bai` or
    /// `.crai` ([`reads::index_name`]).
    pub fn name(&self) -> String {
        match self {
            Served::File(p) | Served::Vcf(p) | Served::Reads(p) => file_name(p),
            Served::PrivateTbi(p) => file_name(p) + ".tbi",
            Served::ReadsIndex(p) => reads::index_name(p),
        }
    }

    /// Whether its URL carries a generation.
    fn has_generation(&self) -> bool {
        !matches!(self, Served::File(_))
    }
}

pub mod reads;
mod snapshot;

/// The most bytes of a VCF the viewer sends in one answer, as stored
/// (16 MiB). igv.js reads a VCF it has no index for in one request and
/// keeps every record of it in the page's memory. A larger VCF that no
/// index can be built for is left out of the viewer, with the reason on
/// the page, and a request for more than this many bytes of any VCF, whole
/// or as a range, is refused (413). docs/viewer.md says why 16.
pub const WHOLE_LIMIT: u64 = 16 << 20;

/// How old a VCF's last change (ctime) must be when its index build starts
/// for the build to be kept: a filesystem with a coarse clock can give a
/// second write within its tick the same timestamps.
const SETTLED: Duration = Duration::from_secs(2);

/// The cache key of an open file: device, inode, size, mtime and ctime,
/// from `fstat` on the open file. It only finds a kept build and makes a
/// changed file build again; it never proves the bytes are the same (a
/// write through a shared mapping leaves it as it was). The block digests
/// do that.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Key([i64; 7]);

fn key(m: &fs::Metadata) -> Key {
    Key([
        m.dev() as i64,
        m.ino() as i64,
        m.size() as i64,
        m.mtime(),
        m.mtime_nsec(),
        m.ctime(),
        m.ctime_nsec(),
    ])
}

impl Key {
    fn size(&self) -> u64 {
        self.0[2] as u64
    }

    /// How long ago the file last changed: the time since its ctime (to
    /// the nanosecond), and at least the time since this process first saw
    /// this key. A ctime dated later than now, or one that cannot be read,
    /// counts as a change when the key was first seen, so such a file
    /// settles [`SETTLED`] after that instead of when the clock catches up.
    /// A write after the key was seen gives the file a new ctime, and so a
    /// new key, from the clock. Never panics.
    fn age(&self) -> Duration {
        let first = {
            let mut seen = SEEN.lock().unwrap_or_else(PoisonError::into_inner);
            match seen.iter().find(|(k, _)| k == self) {
                Some((_, t)) => *t,
                None => {
                    if seen.len() >= SEEN_KEPT {
                        seen.remove(0);
                    }
                    let now = Instant::now();
                    seen.push((*self, now));
                    now
                }
            }
        };
        let since_seen = Instant::now().saturating_duration_since(first);
        self.ctime_age().max(since_seen)
    }

    /// How long ago this version's ctime was according to the wall clock,
    /// or `Duration::ZERO` when the ctime is in the future or invalid.
    pub(super) fn ctime_age(&self) -> Duration {
        u64::try_from(self.0[5])
            .ok()
            .zip(
                u32::try_from(self.0[6])
                    .ok()
                    .filter(|ns| *ns < 1_000_000_000),
            )
            .and_then(|(s, ns)| UNIX_EPOCH.checked_add(Duration::new(s, ns)))
            .and_then(|at| SystemTime::now().duration_since(at).ok())
            .unwrap_or(Duration::ZERO)
    }
}

/// When this process first saw each [`Key`] whose age it was asked
/// ([`Key::age`]), the newest last; at most [`SEEN_KEPT`].
static SEEN: Mutex<Vec<(Key, Instant)>> = Mutex::new(Vec::new());
const SEEN_KEPT: usize = 256;

/// A VCF opened for one answer, with the [`Key`] of the open file.
struct Opened {
    file: File,
    key: Key,
}

/// Opens `vcf`, then checks that the path still names the file it opened:
/// a VCF replaced between the open and that check is opened again, at most
/// three times.
fn open_confined(path: &Path, roots: &[&Path]) -> io::Result<(File, fs::Metadata)> {
    if roots.is_empty() {
        og_io::confined::open_regular(path)
    } else {
        og_io::confined::open_within(path, roots)
    }
}

#[cfg(test)]
fn open_vcf(vcf: &Path) -> io::Result<Opened> {
    open_vcf_within(vcf, &[])
}

fn open_vcf_within(vcf: &Path, roots: &[&Path]) -> io::Result<Opened> {
    for _ in 0..3 {
        let (file, meta) = if roots.is_empty() {
            let f = File::open(vcf)?;
            let m = f.metadata()?;
            (f, m)
        } else {
            og_io::confined::open_within(vcf, roots)?
        };
        let key = key(&meta);
        let now = if roots.is_empty() {
            fs::metadata(vcf)?
        } else {
            og_io::confined::open_within(vcf, roots)?.1
        };
        if [now.dev() as i64, now.ino() as i64] == key.0[..2] {
            return Ok(Opened { file, key });
        }
    }
    Err(io::Error::other("it is being replaced"))
}

/// What the viewer can do with a VCF as it is now.
#[derive(Debug, Clone)]
pub enum Index {
    /// Its `.tbi`, as BGZF, built by og-io from the open file.
    Built(Arc<Vec<u8>>),
    /// No index can be built for the file as it is (not BGZF, unsorted, a
    /// position past 2^29): why.
    Refused(String),
    /// The file changed while it was read, or a read failed: why. Never
    /// kept, so the next request builds again.
    Unsettled(String),
}

/// The size of the blocks a build records a digest of (1 MiB).
const BLOCK: u64 = 1 << 20;

/// What one read of a VCF gave: the index built from those bytes, the
/// SHA-256 of each [`BLOCK`] of them, and the generation, which names the
/// size and those digests. An answer under the generation is sent only from
/// blocks that match the digests ([`staged`]), so every byte sent is a byte
/// the index was built from.
#[derive(Debug)]
struct Build {
    generation: String,
    digests: Vec<[u8; 32]>,
    index: Index,
}

/// The generation in the URLs, 16 hex digits: a hash of the size and the
/// block digests of the bytes one read of the file gave. It names those
/// bytes, not the file: a file whose bytes change gets a new generation even
/// when its [`Key`] does not.
fn generation(size: u64, digests: &[[u8; 32]]) -> String {
    let mut h = Sha256::new();
    h.update(size.to_le_bytes());
    for d in digests {
        h.update(d);
    }
    let d: [u8; 32] = h.finalize().into();
    d[..8].iter().map(|b| format!("{b:02x}")).collect()
}

/// The last builds, newest first, at most [`CACHED`]: (VCF, key, build).
/// Only a build whose index is [`Index::Built`] is kept: a refusal is made
/// again on each request, so a repair the key cannot see (a write through a
/// shared mapping) is found on the next load. The key only
/// finds a build: a write that leaves the key as it was (a shared writable
/// mapping, a second write in one tick of a coarse clock) is caught by the
/// digests when an answer is read, and the build is then dropped.
static BUILDS: Mutex<Vec<(PathBuf, Key, Arc<Build>)>> = Mutex::new(Vec::new());
/// Held while an index is built, so only one build runs at a time.
static BUILDING: Mutex<()> = Mutex::new(());
/// The tests of this crate share one process, so there it is large enough that
/// the builds of other tests do not push out the one a test looks for.
const CACHED: usize = if cfg!(test) { 256 } else { 8 };
/// How many times each VCF's index was built from its bytes in this
/// process, by the path the config names: [`index_builds`].
static BUILT: Mutex<Vec<(PathBuf, u64)>> = Mutex::new(Vec::new());

/// How many times the index of `vcf` (the absolute path the config names)
/// was built from its bytes in this process. A request answered from a
/// kept build adds nothing: the tests tell a kept build from a new one by
/// it, not by time.
pub fn index_builds(vcf: &Path) -> u64 {
    let built = BUILT.lock().unwrap_or_else(PoisonError::into_inner);
    built.iter().find(|(p, _)| p == vcf).map_or(0, |b| b.1)
}

fn count_build(vcf: &Path) {
    let mut built = BUILT.lock().unwrap_or_else(PoisonError::into_inner);
    match built.iter_mut().find(|(p, _)| p == vcf) {
        Some(b) => b.1 += 1,
        None => built.push((vcf.to_owned(), 1)),
    }
}

/// Drops the kept build `b` of `vcf`: its bytes are no longer the file's.
fn forget(vcf: &Path, b: &Arc<Build>) {
    let mut builds = BUILDS.lock().unwrap_or_else(PoisonError::into_inner);
    builds.retain(|(p, _, kept)| !(p == vcf && Arc::ptr_eq(kept, b)));
}

/// The build of the open VCF `o` (at `vcf`): its [`snapshot`], or kept
/// from a build of a file with the same [`Key`]. An index is kept only when
/// the file was at least [`SETTLED`] old when the build started and had the
/// same key before and after it. A refusal is never kept.
fn build_of_open(vcf: &Path, o: &Opened) -> Arc<Build> {
    let kept = || {
        let builds = BUILDS.lock().unwrap_or_else(PoisonError::into_inner);
        builds
            .iter()
            .find(|(p, k, _)| p == vcf && *k == o.key)
            .map(|b| b.2.clone())
    };
    if let Some(b) = kept() {
        return b;
    }
    let _one = BUILDING.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some(b) = kept() {
        return b;
    }
    // The age when the read starts: a build that ends 2 s after the change
    // may still have read the file in the tick of that change.
    #[cfg(not(test))]
    let age = o.key.age();
    #[cfg(test)]
    let age = tests::age(&o.key);
    let settled = age >= SETTLED;
    count_build(vcf);
    let s = match snapshot::build(o) {
        Ok(s) => s,
        Err(u) => {
            return Arc::new(Build {
                generation: u.generation,
                digests: Vec::new(),
                index: Index::Unsettled(u.why),
            });
        }
    };
    let b = Arc::new(Build {
        generation: s.generation,
        digests: s.digests,
        index: s.index,
    });
    if settled && s.still && matches!(b.index, Index::Built(_)) {
        let mut builds = BUILDS.lock().unwrap_or_else(PoisonError::into_inner);
        builds.retain(|(p, _, _)| p != vcf);
        builds.insert(0, (vcf.to_owned(), o.key, b.clone()));
        builds.truncate(CACHED);
    }
    b
}

/// The VCF at `vcf` as it is now: its generation, its size, and its index.
pub fn vcf_index(vcf: &Path) -> io::Result<(String, u64, Index)> {
    vcf_index_within(vcf, &[])
}

/// [`vcf_index`], confining every open of `vcf` inside `roots` when non-empty.
pub fn vcf_index_within(vcf: &Path, roots: &[&Path]) -> io::Result<(String, u64, Index)> {
    // An unsettled build is tried again, up to 3 times in all, so a config
    // made just after a write names the file's new generation.
    let mut tries = 0;
    loop {
        let o = open_vcf_within(vcf, roots)?;
        let b = build_of_open(vcf, &o);
        tries += 1;
        if tries < 3 && matches!(b.index, Index::Unsettled(_)) {
            continue;
        }
        return Ok((b.generation.clone(), o.key.size(), b.index.clone()));
    }
}

/// Why a request for a VCF or its index is refused: the VCF changed after
/// the page read the config (409).
pub const STALE: &str = "this VCF changed after the page loaded: reload the page";
/// ... the request asks for more than [`WHOLE_LIMIT`] bytes of it in one
/// answer (413).
pub const TOO_LARGE: &str = "this request asks for more than 16 MiB of this VCF in one answer: \
     zoom in to a smaller region (docs/viewer.md)";
/// ... no index can be built for it as it is now (409).
pub const NO_INDEX: &str = "no index can be built for this VCF as it is now: reload the page";
/// ... it is changing, or cannot be read now (503).
pub const UNSETTLED: &str =
    "this VCF is changing or cannot be read now: reload the page in a moment";
/// Why the reads, or their index, are not sent: they changed after the
/// page loaded (409) ...
pub const STALE_READS: &str = "the reads changed after the page loaded: reload the page";
/// ... or they cannot be read now (503).
pub const UNSETTLED_READS: &str = "the reads cannot be read now: reload the page";

/// The bytes of an answer and how many there are.
pub struct Body {
    pub reader: Box<dyn ReadSeek + Send>,
    pub size: u64,
}

/// `Read + Seek`, as one trait object.
pub trait ReadSeek: Read + Seek {}
impl<T: Read + Seek> ReadSeek for T {}

/// The bytes of an index the cache keeps, readable without a copy.
struct Kept(Arc<Vec<u8>>);
impl AsRef<[u8]> for Kept {
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

/// Bytes `start..start + len` of a file, held in `bytes` from `skip` on: a
/// sender seeks to the start of its range and reads it.
struct Window {
    start: u64,
    skip: usize,
    len: usize,
    bytes: Vec<u8>,
    pos: u64,
}

impl Read for Window {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let rest = self
            .pos
            .checked_sub(self.start)
            .and_then(|at| usize::try_from(at).ok())
            .filter(|&at| at <= self.len)
            .map(|at| &self.bytes[self.skip + at..self.skip + self.len])
            .ok_or_else(|| io::Error::other("outside the bytes read"))?;
        let n = rest.len().min(buf.len());
        buf[..n].copy_from_slice(&rest[..n]);
        self.pos += n as u64;
        Ok(n)
    }
}

impl Seek for Window {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let SeekFrom::Start(p) = to else {
            return Err(io::Error::other("only a seek from the start"));
        };
        self.pos = p;
        Ok(p)
    }
}

/// The bytes of the open VCF `o` (at `vcf`) that `range` asks for. The
/// whole [`BLOCK`]s that hold them are read into one buffer, and each must
/// have the digest the build `b` recorded: the answer is then cut from that
/// same buffer, so it holds only bytes the index was built from. A block
/// that differs answers 409 and drops the build, so the next request builds
/// again. [`open_slot`] keeps the range within [`WHOLE_LIMIT`].
fn staged(
    vcf: &Path,
    o: Opened,
    b: &Arc<Build>,
    range: Option<&str>,
) -> Result<Body, (u16, &'static str)> {
    let size = o.key.size();
    let (start, len) = match parse_range(range, size) {
        Range::Bad => (0, 0),
        Range::Whole => (0, size),
        Range::Part(a, b) => (a, b - a + 1),
    };
    let first = start / BLOCK;
    let end = if len == 0 {
        first * BLOCK
    } else {
        ((start + len).div_ceil(BLOCK) * BLOCK).min(size)
    };
    let too_large = |_| (413, TOO_LARGE);
    let mut bytes = vec![0; usize::try_from(end - first * BLOCK).map_err(too_large)?];
    let mut f = &o.file;
    let read = f
        .seek(SeekFrom::Start(first * BLOCK))
        .and_then(|_| f.read_exact(&mut bytes));
    let stale = || {
        forget(vcf, b);
        Err((409, STALE))
    };
    match read {
        Ok(()) => {}
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return stale(),
        Err(_) => return Err((503, UNSETTLED)),
    }
    for (i, block) in bytes.chunks(BLOCK as usize).enumerate() {
        let want = usize::try_from(first)
            .ok()
            .and_then(|f| b.digests.get(f + i));
        if want != Some(&<[u8; 32]>::from(Sha256::digest(block))) {
            return stale();
        }
    }
    #[cfg(test)]
    tests::after_hash(vcf);
    Ok(Body {
        reader: Box::new(Window {
            start,
            skip: usize::try_from(start - first * BLOCK).map_err(too_large)?,
            len: usize::try_from(len).map_err(too_large)?,
            bytes,
            pos: 0,
        }),
        size,
    })
}

/// The file `rest` names in `files`: `<n>/<name>`, or for a VCF and its
/// index `<n>/<generation>/<name>`, the name percent-encoded. The file and
/// the generation asked for.
pub fn slot<'a>(files: &'a [Option<Served>], rest: &str) -> Option<(&'a Served, Option<String>)> {
    let (n, tail) = rest.split_once('/')?;
    if n.is_empty() || !n.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let f = files.get(n.parse::<usize>().ok()?)?.as_ref()?;
    let (generation, name) = if f.has_generation() {
        let (g, name) = tail.split_once('/')?;
        (Some(g.to_owned()), name)
    } else {
        (None, tail)
    };
    (!name.is_empty() && unquote(name) == f.name()).then_some((f, generation))
}

/// The answer to a request for the VCF or index `f` of `generation`, with
/// the `Range` header `range`: bytes of the VCF that match the build the
/// generation names (`staged`), or the index of that build; else the
/// status and the reason. A request for more than [`WHOLE_LIMIT`] bytes of
/// a VCF, whole or as a range, is refused (413), whatever its generation. A
/// range of the VCF past its end builds nothing: the answer has the VCF's
/// size and no bytes, so the sender answers 416. The reads, and their
/// index, answer while the reads are the version the generation names
/// (`reads::generation`); the index answers 503 while it is being built.
/// A plain file is not answered here.
pub fn open_slot(
    f: &Served,
    generation: Option<&str>,
    range: Option<&str>,
) -> Result<Body, (u16, &'static str)> {
    open_slot_within(f, generation, range, &[])
}

/// [`open_slot`], confining every open of the served file inside `roots`
/// when non-empty (used by the live site so a path swapped to an outside
/// symlink after config generation is refused with 404).
pub fn open_slot_within(
    f: &Served,
    generation: Option<&str>,
    range: Option<&str>,
    roots: &[&Path],
) -> Result<Body, (u16, &'static str)> {
    if let Served::Reads(p) | Served::ReadsIndex(p) = f {
        return open_reads_within(f, p, generation, roots);
    }
    let (Served::Vcf(vcf) | Served::PrivateTbi(vcf)) = f else {
        return Err((404, "not found"));
    };
    let o = open_vcf_within(vcf, roots).map_err(|e| match e.kind() {
        io::ErrorKind::NotFound | io::ErrorKind::PermissionDenied | io::ErrorKind::InvalidInput => {
            (404, "not found")
        }
        _ => (503, UNSETTLED),
    })?;
    let size = o.key.size();
    let span = match parse_range(range, size) {
        Range::Whole => size,
        Range::Part(a, b) => b - a + 1,
        // The sender reads the same range against this size: 416 with
        // `Content-Range: bytes */<size>`, and no build for it.
        Range::Bad if matches!(f, Served::Vcf(_)) => {
            return Ok(Body {
                reader: Box::new(Cursor::new(Vec::new())),
                size,
            });
        }
        Range::Bad => 0,
    };
    if matches!(f, Served::Vcf(_)) && span > WHOLE_LIMIT {
        return Err((413, TOO_LARGE));
    }
    let b = build_of_open(vcf, &o);
    if let Index::Unsettled(_) = b.index {
        return Err((503, UNSETTLED));
    }
    if generation != Some(b.generation.as_str()) {
        return Err((409, STALE));
    }
    if matches!(f, Served::Vcf(_)) {
        return staged(vcf, o, &b, range);
    }
    match &b.index {
        Index::Built(i) => Ok(Body {
            size: i.len() as u64,
            reader: Box::new(Cursor::new(Kept(i.clone()))),
        }),
        Index::Refused(_) => Err((409, NO_INDEX)),
        Index::Unsettled(_) => Err((503, UNSETTLED)),
    }
}

/// [`open_slot_within`] of the reads `p` or of their index.
fn open_reads_within(
    f: &Served,
    p: &Path,
    generation: Option<&str>,
    roots: &[&Path],
) -> Result<Body, (u16, &'static str)> {
    let gone = |e: io::Error| match e.kind() {
        io::ErrorKind::NotFound | io::ErrorKind::PermissionDenied | io::ErrorKind::InvalidInput => {
            (404, "not found")
        }
        _ => (503, UNSETTLED_READS),
    };
    if matches!(f, Served::Reads(_)) {
        let (file, meta) = open_confined(p, roots).map_err(gone)?;
        let k = key(&meta);
        if generation != Some(reads::generation(&k).as_str()) {
            return Err((409, STALE_READS));
        }
        return Ok(Body {
            size: k.size(),
            reader: Box::new(file),
        });
    }
    // A data request never starts a build: the config request does.
    let (k, state) = reads::peek_within(p, roots).map_err(gone)?;
    if generation != Some(reads::generation(&k).as_str()) {
        return Err((409, STALE_READS));
    }
    match state {
        reads::State::Ready(at) => {
            let (file, meta) =
                reads::open_cache_entry(&at, false).map_err(|_| (503, reads::PREPARING))?;
            Ok(Body {
                size: meta.len(),
                reader: Box::new(file),
            })
        }
        reads::State::Preparing(_) => Err((503, reads::PREPARING)),
        reads::State::Refused(why) => Err((409, why)),
    }
}

/// What a config is built from, kept so the servers can build it again.
#[derive(Debug, Clone)]
struct Inputs {
    sample: String,
    fasta: PathBuf,
    reads: Option<PathBuf>,
    vcf: Option<PathBuf>,
    sv_vcf: Option<PathBuf>,
    locus: Option<String>,
}

/// What the viewer shows: the igv.js options (`config.json`), the files
/// the server may send (`data/<index>/<name>` each, a VCF and its index
/// under the VCF's generation), and why a VCF is not shown, if one is not.
#[derive(Debug, Clone)]
pub struct Config {
    pub json: Value,
    pub files: Vec<Served>,
    pub locus: String,
    pub sample: String,
    pub notes: Vec<String>,
    /// While the reads index is built: the note that says how far it is.
    /// The page asks for the config again until it is gone.
    pub pending: Option<String>,
    inputs: Inputs,
}

impl Config {
    /// `config.json` as the page reads it.
    pub fn to_json(&self) -> String {
        let opts = Dump {
            indent: Some(1),
            ..Dump::default()
        };
        json::dumps(&self.json, &opts).expect("the config holds no float")
    }

    /// The config built again from the same files, as they are now.
    pub fn again(&self) -> Result<Config, String> {
        let i = &self.inputs;
        build_config(
            &i.sample,
            &i.fasta,
            i.reads.as_deref(),
            i.vcf.as_deref(),
            i.sv_vcf.as_deref(),
            i.locus.as_deref(),
        )
    }
}

fn file_name(path: &Path) -> String {
    path.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// The config for `sample`: the reference (`fasta`, with its `.fai`
/// beside it), the reads (whose index the viewer builds itself), the VCF and the SV
/// VCF, and the start locus ([`check_locus`]). A VCF is read in pieces
/// through the index [`vcf_index`] builds; also when its build was
/// unsettled, since the index request builds again. It is read whole when
/// no index can be built and it is at most [`WHOLE_LIMIT`]; otherwise it
/// is left out, with the reason in `notes`. Each VCF has two slots in
/// `files`, its own and its index's, whether or not the index is used, so
/// the slots do not move when a build result changes.
pub fn build_config(
    sample: &str,
    fasta: &Path,
    reads: Option<&Path>,
    vcf: Option<&Path>,
    sv_vcf: Option<&Path>,
    locus: Option<&str>,
) -> Result<Config, String> {
    build_config_with(sample, fasta, reads, vcf, sv_vcf, locus, true)
}

/// [`build_config`]; without `index_vcfs` it reads no VCF and looks at no
/// reads index (no build, no cache folder, no comparison with the file
/// beside the reads), for a request that needs only the slots: they are
/// the same, and each VCF gets a track with an index and an empty
/// generation, which no request matches. The reads get their two slots
/// and no track.
pub fn build_config_with(
    sample: &str,
    fasta: &Path,
    reads: Option<&Path>,
    vcf: Option<&Path>,
    sv_vcf: Option<&Path>,
    locus: Option<&str>,
    index_vcfs: bool,
) -> Result<Config, String> {
    build_config_within(sample, fasta, reads, vcf, sv_vcf, locus, index_vcfs, &[])
}

/// [`build_config_with`], confining every open of the sample's reads and
/// sidecars inside `roots` when non-empty.
#[allow(clippy::too_many_arguments)]
pub fn build_config_within(
    sample: &str,
    fasta: &Path,
    reads: Option<&Path>,
    vcf: Option<&Path>,
    sv_vcf: Option<&Path>,
    locus: Option<&str>,
    index_vcfs: bool,
    roots: &[&Path],
) -> Result<Config, String> {
    let inputs = Inputs {
        sample: sample.to_owned(),
        fasta: fasta.to_owned(),
        reads: reads.map(Path::to_owned),
        vcf: vcf.map(Path::to_owned),
        sv_vcf: sv_vcf.map(Path::to_owned),
        locus: locus.map(str::to_owned),
    };
    let mut files: Vec<Served> = Vec::new();
    let mut notes = Vec::new();
    let mut push = |f: Served, generation: Option<&str>| {
        let name = quote(&f.name());
        files.push(f);
        let n = files.len() - 1;
        Value::Str(match generation {
            Some(g) => format!("data/{n}/{g}/{name}"),
            None => format!("data/{n}/{name}"),
        })
    };
    let mut url = |f: Served| push(f, None);
    let file =
        |path: &Path| Served::File(std::path::absolute(path).unwrap_or_else(|_| path.to_owned()));
    let fai = plus(fasta, ".fai");
    if !fasta.is_file() || !fai.is_file() {
        return Err(format!(
            "the reference needs its FASTA and .fai: {}",
            fasta.display()
        ));
    }
    let contigs = read_fai(&fai)?;
    let locus = check_locus(locus, &contigs)?;
    let reference = obj(vec![
        ("id", s("reference")),
        ("name", s(&file_name(fasta))),
        ("fastaURL", url(file(fasta))),
        ("indexURL", url(file(&fai))),
    ]);
    let mut tracks = Vec::new();
    let mut pending = None;
    if let Some(reads) = reads
        && !index_vcfs
    {
        // A data request: the same two slots, with an empty generation, and
        // no build, cache folder or comparison.
        let at = file(reads).path().to_owned();
        push(Served::Reads(at.clone()), Some(""));
        push(Served::ReadsIndex(at), Some(""));
    } else if let Some(reads) = reads {
        let at = file(reads).path().to_owned();
        let label = format!("{sample} reads");
        let fname = file_name(&at);
        let state = reads::state_within(&at, roots);
        let g = state
            .as_ref()
            .map(|(k, _)| reads::generation(k))
            .unwrap_or_default();
        let reads_url = push(Served::Reads(at.clone()), Some(&g));
        let index_url = push(Served::ReadsIndex(at.clone()), Some(&g));
        match state {
            Err(e) => notes.push(format!(
                "{label} are not shown: {fname} cannot be read now ({e}). Reload the page to try again."
            )),
            Ok((_, reads::State::Preparing(pct))) => {
                pending = Some(format!(
                    "{label} are not shown yet: preparing the reads index ({pct}%). The viewer builds \
                     it once for each version of {fname}; they appear when it is done."
                ));
            }
            Ok((_, reads::State::Refused(why))) => {
                notes.push(format!("{label} are not shown: {why}."));
            }
            Ok((_, reads::State::Ready(built))) => {
                if let Some(side) = reads::stale_sidecar_within(&at, &built, roots) {
                    notes.push(format!(
                        "The index file beside {fname} ({side}) does not match it (it may be \
                         stale); OwnGenome built its own."
                    ));
                }
                tracks.push(obj(vec![
                    ("name", Value::Str(label)),
                    ("type", s("alignment")),
                    ("format", s(if reads::is_cram(&at) { "cram" } else { "bam" })),
                    ("url", reads_url),
                    ("indexURL", index_url),
                ]));
            }
        }
    }
    for (path, name) in [(vcf, "small variants"), (sv_vcf, "structural variants")] {
        let Some(path) = path else { continue };
        let at = file(path).path().to_owned();
        let label = format!("{sample} {name}");
        let fname = file_name(&at);
        let opened = if index_vcfs {
            vcf_index_within(&at, roots)
        } else {
            Ok((String::new(), 0, Index::Unsettled(String::new())))
        };
        let g = opened.as_ref().map(|o| o.0.clone()).unwrap_or_default();
        let vcf_url = push(Served::Vcf(at.clone()), Some(&g));
        let tbi_url = push(Served::PrivateTbi(at), Some(&g));
        let mut t = vec![
            ("name", Value::Str(label.clone())),
            ("type", s("variant")),
            ("format", s("vcf")),
            ("url", vcf_url),
        ];
        match opened {
            Err(e) => {
                notes.push(format!(
                    "{label} are not shown: {fname} cannot be read now ({e}). Reload the page to try again."
                ));
                continue;
            }
            Ok((_, _, Index::Built(_))) => t.push(("indexURL", tbi_url)),
            // Without a build the URLs only reserve the slots.
            Ok((_, _, Index::Unsettled(_))) if !index_vcfs => t.push(("indexURL", tbi_url)),
            // Every try saw the file change or fail to read: its generation
            // names no bytes, so no request under it could be answered. The
            // slots stay reserved, and the note names no file.
            Ok((_, _, Index::Unsettled(_))) => {
                notes.push(format!(
                    "{label} are not shown: the file is changing or cannot be read now. \
                     Reload the page in a moment."
                ));
                continue;
            }
            Ok((_, size, Index::Refused(_))) if size <= WHOLE_LIMIT => {
                t.push(("indexed", Value::Bool(false)));
            }
            // The builder's reason can quote the file (a record, a contig, a
            // position): the note gives none of it.
            Ok((_, size, Index::Refused(_))) => {
                notes.push(format!(
                    "{label} are not shown: no index can be built for {fname}, and at {:.1} MiB \
                     it is larger than the {} MiB the viewer loads whole. docs/viewer.md lists \
                     what the viewer can index.",
                    size as f64 / f64::from(1 << 20),
                    WHOLE_LIMIT >> 20
                ));
                continue;
            }
        }
        tracks.push(obj(t));
    }
    let mut json = vec![
        ("sample", s(sample)),
        ("locus", s(&locus)),
        ("reference", reference),
        ("tracks", Value::Array(tracks)),
    ];
    if !notes.is_empty() {
        json.push(("notes", Value::Array(notes.iter().map(|n| s(n)).collect())));
    }
    if let Some(p) = &pending {
        json.push(("pending", s(p)));
    }
    Ok(Config {
        json: obj(json),
        files,
        locus,
        sample: sample.to_owned(),
        notes,
        pending,
        inputs,
    })
}

/// What a `Range` header asks of a file of `size` bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Range {
    /// No range, or one this server answers with the whole file.
    Whole,
    /// Bytes `start..=end`.
    Part(u64, u64),
    /// A range past the end: 416.
    Bad,
}

/// One `bytes=start-end`, `bytes=start-` or `bytes=-suffix` range. A list
/// of ranges, or anything else, is answered with the whole file.
pub fn parse_range(header: Option<&str>, size: u64) -> Range {
    let Some(spec) = header.map(str::trim).and_then(|h| h.strip_prefix("bytes=")) else {
        return Range::Whole;
    };
    let Some((a, b)) = spec.split_once('-') else {
        return Range::Whole;
    };
    let digits = |t: &str| t.chars().all(|c| c.is_ascii_digit());
    if !digits(a) || !digits(b) || (a.is_empty() && b.is_empty()) {
        return Range::Whole;
    }
    // Digits that overflow u64 ask for more than any file holds.
    let num = |t: &str| t.parse::<u64>().unwrap_or(u64::MAX);
    let (start, end) = if a.is_empty() {
        (size.saturating_sub(num(b)), size.saturating_sub(1))
    } else {
        let start = num(a);
        (
            start,
            if b.is_empty() {
                size.saturating_sub(1)
            } else {
                num(b)
            },
        )
    };
    if start >= size || end < start {
        return Range::Bad;
    }
    Range::Part(start, end.min(size - 1))
}

/// Where a route's answer comes from.
enum Source {
    File(PathBuf),
    /// `config.json`, built again for each request ([`Config::again`]).
    Config,
}

/// One logged request: `"GET / HTTP/1.1" 200 -`, as Python's
/// http.server writes it.
pub type Logger = Box<dyn Fn(&str) + Send + Sync>;

/// Why the local config is refused when the files it names have changed.
const MOVED: &str = "the sample's files changed after og view serve started: restart it";

struct Shared {
    routes: HashMap<String, (&'static str, Source)>,
    /// The config the server started with: its files, and what to build
    /// `config.json` from.
    cfg: Config,
    files: Vec<Option<Served>>,
    log: Option<Logger>,
}

/// The routes of `cfg`: the page and its script from `assets`, igv.js and
/// the config. The config's files are under `/data/` ([`slot`]).
fn routes(assets: &Path, igv_js: &Path) -> HashMap<String, (&'static str, Source)> {
    let html = "text/html; charset=utf-8";
    let js = "text/javascript; charset=utf-8";
    let mut r = HashMap::new();
    r.insert(
        "/".to_owned(),
        (html, Source::File(assets.join("index.html"))),
    );
    r.insert(
        "/index.html".to_owned(),
        (html, Source::File(assets.join("index.html"))),
    );
    r.insert(
        "/viewer.js".to_owned(),
        (js, Source::File(assets.join("viewer.js"))),
    );
    r.insert(
        "/igv.min.js".to_owned(),
        (js, Source::File(igv_js.to_owned())),
    );
    r.insert(
        "/config.json".to_owned(),
        ("application/json", Source::Config),
    );
    r
}

impl Shared {
    fn new(cfg: &Config, assets: &Path, igv_js: &Path, log: Option<Logger>) -> Shared {
        Shared {
            routes: routes(assets, igv_js),
            cfg: cfg.clone(),
            files: cfg.files.iter().cloned().map(Some).collect(),
            log,
        }
    }
}

/// A parsed request head.
struct Request {
    line: String,
    method: String,
    target: String,
    headers: Vec<(String, String)>,
}

impl Request {
    fn header(&self, name: &str) -> Option<&str> {
        self.headers
            .iter()
            .find(|(k, _)| k == name)
            .map(|(_, v)| v.as_str())
    }
}

/// Reads the request line and headers with the live site's reader; `None`
/// for anything that is not an HTTP request head within its size limit.
fn read_head(stream: &TcpStream) -> Option<Request> {
    let (line, method, target, headers) =
        crate::server::read_head_line(&mut BufReader::new(stream))?;
    if method.is_empty() {
        return None;
    }
    Some(Request {
        method,
        target,
        line,
        headers,
    })
}

/// The status line's reason.
fn reason(code: u16) -> &'static str {
    match code {
        200 => "OK",
        206 => "Partial Content",
        400 => "Bad Request",
        403 => "Forbidden",
        404 => "Not Found",
        405 => "Method Not Allowed",
        409 => "Conflict",
        413 => "Content Too Large",
        416 => "Range Not Satisfiable",
        503 => "Service Unavailable",
        _ => "",
    }
}

/// Writes the status line and headers: the viewer's policy and the
/// no-store, nosniff, no-referrer and same-origin headers on every answer.
fn head(
    out: &mut dyn Write,
    code: u16,
    ctype: &str,
    length: u64,
    extra: &[(&str, String)],
) -> io::Result<()> {
    let mut h = format!(
        "HTTP/1.1 {code} {}\r\nServer: owngenome-view\r\nContent-Type: {ctype}\r\nContent-Length: {length}\r\n\
         Cache-Control: no-store\r\nContent-Security-Policy: {CSP}\r\nX-Content-Type-Options: nosniff\r\n\
         Referrer-Policy: no-referrer\r\nCross-Origin-Resource-Policy: same-origin\r\nConnection: close\r\n",
        reason(code)
    );
    for (k, v) in extra {
        h.push_str(&format!("{k}: {v}\r\n"));
    }
    h.push_str("\r\n");
    out.write_all(h.as_bytes())
}

/// Sends `src`, or the one byte range `range` asks for (206, or 416 past
/// the end), `CHUNK` bytes at a time. Returns the status sent.
pub fn send_file(
    out: &mut dyn Write,
    is_head: bool,
    ctype: &str,
    src: &Path,
    range: Option<&str>,
) -> io::Result<u16> {
    let mut f = File::open(src)?;
    let size = f.metadata()?.len();
    send_part(out, is_head, ctype, &mut f, size, range)
}

/// [`send_file`] of the `size` bytes `f` reads.
fn send_part(
    out: &mut dyn Write,
    is_head: bool,
    ctype: &str,
    f: &mut (impl Read + Seek),
    size: u64,
    range: Option<&str>,
) -> io::Result<u16> {
    let rng = parse_range(range, size);
    if rng == Range::Bad {
        head(
            out,
            416,
            "text/plain; charset=utf-8",
            0,
            &[("Content-Range", format!("bytes */{size}"))],
        )?;
        return Ok(416);
    }
    let (start, end) = match rng {
        Range::Part(a, b) => (a, b),
        _ => (0, size.saturating_sub(1)),
    };
    let length = if size == 0 { 0 } else { end - start + 1 };
    let mut extra = vec![("Accept-Ranges", "bytes".to_owned())];
    if rng != Range::Whole {
        extra.push(("Content-Range", format!("bytes {start}-{end}/{size}")));
    }
    let code = if rng == Range::Whole { 200 } else { 206 };
    head(out, code, ctype, length, &extra)?;
    if is_head || length == 0 {
        return Ok(code);
    }
    f.seek(SeekFrom::Start(start))?;
    let mut left = length;
    let mut buf = vec![0u8; CHUNK.min(length as usize)];
    while left > 0 {
        let want = buf.len().min(left as usize);
        let n = f.read(&mut buf[..want])?;
        if n == 0 {
            break;
        }
        out.write_all(&buf[..n])?;
        left -= n as u64;
    }
    Ok(code)
}

/// A short text answer.
fn fail(out: &mut dyn Write, is_head: bool, code: u16, text: &str) -> io::Result<u16> {
    let body = format!("{text}\n");
    let extra: Vec<(&str, String)> = if code == 405 {
        vec![("Allow", "GET, HEAD".to_owned())]
    } else {
        Vec::new()
    };
    head(
        out,
        code,
        "text/plain; charset=utf-8",
        body.len() as u64,
        &extra,
    )?;
    if !is_head {
        out.write_all(body.as_bytes())?;
    }
    Ok(code)
}

/// The `Host` header without its port, as the allow-list compares it.
fn host_name(host: &str) -> &str {
    match host.rfind(':') {
        Some(i) if i + 1 < host.len() && host[i + 1..].bytes().all(|b| b.is_ascii_digit()) => {
            &host[..i]
        }
        _ => host,
    }
}

/// Answers one request on `stream`.
fn answer(shared: &Shared, stream: &mut TcpStream) -> io::Result<()> {
    let Some(req) = read_head(stream) else {
        let _ = fail(stream, false, 400, "bad request");
        return Ok(());
    };
    let is_head = req.method == "HEAD";
    let code = if req.method != "GET" && !is_head {
        fail(stream, false, 405, "only GET and HEAD")
    } else if !ALLOWED_HOSTS.contains(&host_name(req.header("host").unwrap_or(""))) {
        fail(
            stream,
            is_head,
            403,
            "the Host header must be 127.0.0.1 or localhost",
        )
    } else if crate::server::is_forwarded(&req.headers) {
        fail(stream, is_head, 403, FORWARDED_TEXT)
    } else {
        // The config percent-encodes each file name (a space, '#' or '?' in
        // it), so the browser asks for the encoded form; the routes hold
        // the plain name.
        let path = req.target.split(['?', '#']).next().unwrap_or("");
        let range = req.header("range");
        let send = |stream: &mut TcpStream, ctype: &str, src: &Path| match send_file(
            stream, is_head, ctype, src, range,
        ) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                fail(stream, is_head, 404, "not found")
            }
            other => other,
        };
        let data = "application/octet-stream";
        if let Some(rest) = path.strip_prefix("/data/") {
            match slot(&shared.files, rest) {
                None => fail(stream, is_head, 404, "not found"),
                Some((Served::File(src), _)) => send(stream, data, src),
                Some((f, generation)) => match open_slot(f, generation.as_deref(), range) {
                    Ok(mut b) => send_part(stream, is_head, data, &mut b.reader, b.size, range),
                    Err((code, why)) => fail(stream, is_head, code, why),
                },
            }
        } else {
            match shared.routes.get(&unquote(path)) {
                None => fail(stream, is_head, 404, "not found"),
                Some((ctype, Source::File(src))) => send(stream, ctype, src),
                Some((ctype, Source::Config)) => match shared.cfg.again() {
                    Ok(c) if c.files == shared.cfg.files => {
                        let body = c.to_json().into_bytes();
                        head(stream, 200, ctype, body.len() as u64, &[])
                            .and_then(|()| {
                                if is_head {
                                    Ok(())
                                } else {
                                    stream.write_all(&body)
                                }
                            })
                            .map(|()| 200)
                    }
                    Ok(_) => fail(stream, is_head, 409, MOVED),
                    Err(e) => fail(
                        stream,
                        is_head,
                        409,
                        &format!("the viewer cannot open the sample now: {e}"),
                    ),
                },
            }
        }
    };
    if let (Some(log), Ok(code)) = (&shared.log, &code) {
        log(&format!("\"{}\" {code} -", req.line));
    }
    code.map(|_| ())
}

fn handle(shared: &Shared, mut stream: TcpStream) {
    let _ = stream.set_read_timeout(Some(Duration::from_secs(30)));
    let _ = stream.set_write_timeout(Some(Duration::from_secs(60)));
    // A client that goes away mid-answer (igv.js cancels ranges it no
    // longer needs) is not an error of the server.
    let _ = answer(shared, &mut stream);
    let _ = stream.flush();
    let _ = stream.shutdown(Shutdown::Both);
}

/// Accepts connections until `stop` is set, one thread each.
fn serve(listener: TcpListener, shared: Arc<Shared>, stop: Arc<AtomicBool>) {
    for conn in listener.incoming() {
        if stop.load(Ordering::SeqCst) {
            break;
        }
        let Ok(stream) = conn else { continue };
        let shared = Arc::clone(&shared);
        thread::spawn(move || handle(&shared, stream));
    }
}

/// The viewer running in a thread; dropping it stops it.
pub struct Server {
    port: u16,
    stop: Arc<AtomicBool>,
    thread: Option<JoinHandle<()>>,
}

impl Server {
    /// Starts the viewer for `cfg` on 127.0.0.1:`port` (0 picks a free
    /// port), with the page from `assets` and igv.js from `igv_js`; each
    /// request goes to `log` when one is given.
    pub fn start(
        cfg: &Config,
        assets: &Path,
        igv_js: &Path,
        port: u16,
        log: Option<Logger>,
    ) -> io::Result<Server> {
        let listener = TcpListener::bind((BIND, port))?;
        let port = listener.local_addr()?.port();
        let shared = Arc::new(Shared::new(cfg, assets, igv_js, log));
        let stop = Arc::new(AtomicBool::new(false));
        let s = Arc::clone(&stop);
        let thread = thread::spawn(move || serve(listener, shared, s));
        Ok(Server {
            port,
            stop,
            thread: Some(thread),
        })
    }

    /// The port it listens on.
    pub fn port(&self) -> u16 {
        self.port
    }
}

impl Drop for Server {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
        // Wake the accept loop so it sees the flag.
        let _ = TcpStream::connect((BIND, self.port));
        if let Some(t) = self.thread.take() {
            let _ = t.join();
        }
    }
}

/// The options of `og view serve`.
#[derive(Debug, Default)]
struct Args {
    sample: Option<String>,
    fasta: Option<PathBuf>,
    reads: Option<PathBuf>,
    vcf: Option<PathBuf>,
    sv_vcf: Option<PathBuf>,
    locus: Option<String>,
    igv_js: Option<PathBuf>,
    assets: Option<PathBuf>,
    port: Option<String>,
}

fn parse_args(args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f, Some(v.to_owned())),
            _ => (arg.as_str(), None),
        };
        let mut value = || -> Result<String, String> {
            match &inline {
                Some(v) => Ok(v.clone()),
                None => it
                    .next()
                    .cloned()
                    .ok_or_else(|| format!("argument {flag}: expected one argument")),
            }
        };
        let path = |v: String| Some(PathBuf::from(v));
        match flag {
            "--sample" => a.sample = Some(value()?),
            "--fasta" => a.fasta = path(value()?),
            "--reads" => a.reads = path(value()?),
            "--vcf" => a.vcf = path(value()?),
            "--sv-vcf" => a.sv_vcf = path(value()?),
            "--locus" => a.locus = Some(value()?),
            "--igv-js" => a.igv_js = path(value()?),
            "--assets" => a.assets = path(value()?),
            "--port" => a.port = Some(value()?),
            _ => return Err(format!("unrecognized arguments: {arg}")),
        }
    }
    Ok(a)
}

/// `og view serve ARGS`: build the config, print the address and serve
/// until stopped. Exit 2 on a usage error or a config the reference
/// refuses, 1 when the port cannot be bound.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        let _ = write!(out, "{USAGE}{HELP}");
        return 0;
    }
    let usage = |err: &mut dyn Write, why: &str| {
        let _ = writeln!(err, "{USAGE}og view serve: error: {why}");
        2
    };
    let a = match parse_args(args) {
        Ok(a) => a,
        Err(why) => return usage(err, &why),
    };
    let (Some(sample), Some(fasta), Some(igv_js), Some(assets)) =
        (&a.sample, &a.fasta, &a.igv_js, &a.assets)
    else {
        return usage(
            err,
            "the following arguments are required: --sample, --fasta, --igv-js, --assets",
        );
    };
    let port = match a.port.as_deref().map(str::parse::<u16>) {
        None => DEFAULT_PORT,
        Some(Ok(p)) => p,
        Some(Err(_)) => {
            return usage(
                err,
                &format!(
                    "argument --port: '{}' is not a port number",
                    a.port.as_deref().unwrap_or_default()
                ),
            );
        }
    };
    let cfg = match build_config(
        sample,
        fasta,
        a.reads.as_deref(),
        a.vcf.as_deref(),
        a.sv_vcf.as_deref(),
        a.locus.as_deref(),
    ) {
        Ok(c) => c,
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            return 2;
        }
    };
    for (what, p) in [
        ("igv.min.js", igv_js.clone()),
        ("the viewer page", assets.join("index.html")),
        ("the viewer script", assets.join("viewer.js")),
    ] {
        if !p.is_file() {
            let _ = writeln!(err, "ERROR: {what} not found: {}", p.display());
            return 2;
        }
    }
    let listener = match TcpListener::bind((BIND, port)) {
        Ok(l) => l,
        Err(e) => {
            let _ = writeln!(
                err,
                "ERROR: cannot listen on {BIND}:{port}: {e}. Set OWNGENOME_VIEW_PORT to a free port."
            );
            return 1;
        }
    };
    let bound = listener.local_addr().map_or(port, |a| a.port());
    for note in cfg.notes.iter().chain(&cfg.pending) {
        let _ = writeln!(err, "NOTE: {note}");
    }
    let _ = writeln!(
        out,
        "Viewer for {}: http://{BIND}:{bound}/#{}",
        cfg.sample, cfg.locus
    );
    let _ = writeln!(out, "Press Ctrl-C to stop it.");
    let _ = out.flush();
    // The request log goes through `err`, which the caller may hold locked
    // (og's main holds stderr's lock while a verb runs). A handler thread
    // that wrote to stderr itself would wait on that lock forever, before it
    // closes its connection. So the handlers send their lines here, and
    // this thread, the one that owns `err`, writes them.
    let (tx, rx) = mpsc::channel::<String>();
    let log: Logger = Box::new(move |line: &str| {
        let _ = tx.send(line.to_owned());
    });
    let shared = Arc::new(Shared::new(&cfg, assets, igv_js, Some(log)));
    let server = thread::spawn(move || serve(listener, shared, Arc::new(AtomicBool::new(false))));
    for line in rx {
        let _ = writeln!(err, "{line}");
        let _ = err.flush();
    }
    let _ = server.join();
    0
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::{Cell, RefCell};
    use std::num::NonZero;
    use std::os::unix::fs::FileExt;
    use std::rc::Rc;

    type Hook<T> = RefCell<Option<Box<dyn FnMut(T)>>>;

    #[test]
    fn a_change_time_in_the_future_counts_from_when_it_is_first_seen() {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| d.as_secs() as i64);
        // A ctime a day ahead, before 1970, and past any clock.
        let keys: Vec<Key> = [now + 86_400, -1, i64::MAX]
            .into_iter()
            .enumerate()
            .map(|(i, ctime)| Key([0xa6e, i as i64, 1, 0, 0, ctime, 999_999_999]))
            .collect();
        for k in &keys {
            assert!(k.age() < SETTLED, "{k:?} is settled when first seen");
        }
        thread::sleep(SETTLED + Duration::from_millis(100));
        for k in &keys {
            assert!(k.age() >= SETTLED, "{k:?} never settles");
        }
        // A ctime in the past counts from the ctime.
        let old = Key([0xa6e, 9, 1, 0, 0, now - 3600, 0]);
        assert!(old.age() >= Duration::from_secs(3500));
    }
    thread_local! {
        /// Run by a build's read after each read, with the bytes read so far.
        static DURING_BUILD: Hook<u64> = RefCell::new(None);
        /// Run by [`staged`] after the blocks are hashed, before the answer
        /// is cut.
        static AFTER_HASH: Hook<()> = RefCell::new(None);
        /// Run by a build after the index parser stops, before the digests
        /// are sealed.
        static AFTER_PARSE: Hook<()> = RefCell::new(None);
        /// The age every file has for a build, for a test that must not
        /// depend on how fast the machine is; else its real age.
        static AGE: Cell<Option<Duration>> = const { Cell::new(None) };
    }

    pub(super) fn age(key: &Key) -> Duration {
        AGE.get().unwrap_or_else(|| key.age())
    }

    pub(super) fn after_parse() {
        AFTER_PARSE.with(|h| {
            if let Some(f) = h.borrow_mut().as_mut() {
                f(());
            }
        });
    }

    pub(super) fn during_build(read: u64) {
        DURING_BUILD.with(|h| {
            if let Some(f) = h.borrow_mut().as_mut() {
                f(read);
            }
        });
    }

    pub(super) fn after_hash(_vcf: &Path) {
        AFTER_HASH.with(|h| {
            if let Some(f) = h.borrow_mut().as_mut() {
                f(());
            }
        });
    }

    fn scratch(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("og-live-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn overwrite(path: &Path, bytes: &[u8], at: u64) {
        fs::OpenOptions::new()
            .write(true)
            .open(path)
            .unwrap()
            .write_all_at(bytes, at)
            .unwrap();
    }

    /// A sorted BGZF VCF of about 3 MiB: more than two [`BLOCK`]s.
    fn big_vcf(path: &Path) -> Vec<u8> {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut pos = 1000;
        while text.len() < 8 << 20 {
            let mut info = String::new();
            for _ in 0..4 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                info.push_str(&format!("{x:016x}"));
            }
            text.push_str(&format!("chr1\t{pos}\t.\tA\tG\t50\tPASS\tX={info}\n"));
            pos += 97;
        }
        let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN).unwrap();
        w.write_all(text.as_bytes()).unwrap();
        let bytes = w.finish().unwrap();
        assert!(bytes.len() as u64 > 2 * BLOCK, "{} bytes", bytes.len());
        fs::write(path, &bytes).unwrap();
        bytes
    }

    fn answer(vcf: &Path, g: &str, range: &str) -> Result<Vec<u8>, u16> {
        let mut b =
            open_slot(&Served::Vcf(vcf.to_owned()), Some(g), Some(range)).map_err(|e| e.0)?;
        let Range::Part(start, _) = parse_range(Some(range), b.size) else {
            panic!("{range}");
        };
        b.reader.seek(SeekFrom::Start(start)).unwrap();
        let mut got = Vec::new();
        b.reader.read_to_end(&mut got).unwrap();
        Ok(got)
    }

    #[test]
    fn an_answer_is_cut_from_the_bytes_that_were_hashed() {
        // A write between the hash and the send must not reach the answer:
        // the answer comes from the buffer that was hashed.
        let dir = scratch("one-buffer");
        let vcf = dir.join("S.vcf.gz");
        fs::write(&vcf, vec![b'a'; 3 << 20]).unwrap();
        let (g, _, i) = vcf_index(&vcf).unwrap();
        assert!(matches!(i, Index::Refused(_)), "{i:?}");
        let w = vcf.clone();
        AFTER_HASH.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |()| overwrite(&w, &vec![b'b'; 3 << 20], 0)));
        });
        let got = answer(&vcf, &g, "bytes=1048570-1048589");
        AFTER_HASH.with(|h| *h.borrow_mut() = None);
        assert_eq!(
            got,
            Ok(vec![b'a'; 20]),
            "bytes written after the hash were sent"
        );
        // The file has changed since: its old generation is refused.
        assert_eq!(answer(&vcf, &g, "bytes=0-9"), Err(409));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_write_during_the_build_gets_409_then_a_new_build() {
        // The digests come from the read the index is built from: a write
        // to bytes the build has already read makes its answers 409, never
        // the new bytes under the old index.
        let dir = scratch("build-write");
        let vcf = dir.join("S.vcf.gz");
        let a = big_vcf(&vcf);
        let new = vec![b'x'; 4096];
        let (w, n) = (vcf.clone(), new.clone());
        let mut done = false;
        DURING_BUILD.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |read| {
                if !done && read >= 2 * BLOCK {
                    overwrite(&w, &n, 0);
                    done = true;
                }
            }));
        });
        let (g1, _, i1) = vcf_index(&vcf).unwrap();
        DURING_BUILD.with(|h| *h.borrow_mut() = None);
        assert!(matches!(i1, Index::Built(_)), "{i1:?}");
        match answer(&vcf, &g1, "bytes=0-4095") {
            Err(code) => assert_eq!(code, 409),
            Ok(got) => assert_eq!(
                got,
                a[..4096],
                "an answer under the build's generation sent bytes the index was not built from"
            ),
        }
        let (g2, _, i2) = vcf_index(&vcf).unwrap();
        assert_ne!(g1, g2, "the changed file kept its generation");
        assert!(!matches!(i2, Index::Unsettled(_)), "{i2:?}");
        assert_eq!(answer(&vcf, &g2, "bytes=0-4095"), Ok(new));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_refusal_of_a_read_a_write_tore_is_not_kept() {
        // A write puts bad bytes in front of the build, then puts the good
        // ones back once the build has read past them: the build refuses
        // bytes the file no longer holds, and that refusal must not be kept.
        let dir = scratch("torn-refusal");
        let vcf = dir.join("S.vcf.gz");
        let a = big_vcf(&vcf);
        // Old enough for a build of it to be kept.
        thread::sleep(SETTLED + Duration::from_millis(200));
        let at = 2 * BLOCK;
        let good = a[at as usize..at as usize + 4096].to_vec();
        let w = vcf.clone();
        let mut step = 0;
        DURING_BUILD.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |read| {
                if step == 0 && read >= BLOCK {
                    overwrite(&w, &[b'x'; 4096], at);
                    step = 1;
                } else if step == 1 && read >= at + BLOCK / 2 {
                    overwrite(&w, &good, at);
                    step = 2;
                }
            }));
        });
        // The torn read is unsettled, and vcf_index builds again from the
        // restored file: an index of the good bytes, never a refusal.
        let (_, _, i1) = vcf_index(&vcf).unwrap();
        DURING_BUILD.with(|h| *h.borrow_mut() = None);
        assert!(
            !matches!(i1, Index::Refused(_)),
            "a refusal of a torn read was given"
        );
        let kept = BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .iter()
            .any(|(p, _, b)| p == &vcf && matches!(b.index, Index::Refused(_)));
        assert!(!kept, "a refusal of a torn read was kept");
        let (_, _, i2) = vcf_index(&vcf).unwrap();
        assert!(matches!(i2, Index::Built(_)), "{i2:?}");
        BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .retain(|(p, _, _)| p != &vcf);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn an_append_after_the_parse_is_never_indexed_under_the_whole_generation() {
        // The digests and the generation cover exactly the bytes the index
        // parser consumed: bytes appended after it stopped must not be
        // hashed into a build whose index never saw them.
        // Every file here counts as just written. By the real clock, a
        // machine slow for SETTLED after a write would keep the header's
        // control index, and the build under test would come from the cache.
        AGE.set(Some(Duration::ZERO));
        let dir = scratch("append-after-parse");
        let vcf = dir.join("S.vcf.gz");
        let bgzf = |text: &str| {
            let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN).unwrap();
            w.write_all(text.as_bytes()).unwrap();
            w.finish().unwrap()
        };
        let head = bgzf(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        let body: String = (0..50)
            .map(|i| format!("chr1\t{}\t.\tA\tG\t50\tPASS\t.\n", 1000 + 97 * i))
            .collect();
        let tail = bgzf(&body);
        // Controls: the index of the header alone and of the whole file.
        fs::write(&vcf, [head.clone(), tail.clone()].concat()).unwrap();
        let (gw, _, iw) = vcf_index(&vcf).unwrap();
        let Index::Built(whole) = iw else {
            panic!("{iw:?}")
        };
        fs::write(&vcf, &head).unwrap();
        let (gh, _, ih) = vcf_index(&vcf).unwrap();
        let Index::Built(prefix) = ih else {
            panic!("{ih:?}")
        };
        assert_ne!(whole, prefix, "the controls must differ");
        // The body is appended after the parser stopped, before the seal.
        let (w, t) = (vcf.clone(), tail.clone());
        let mut done = false;
        AFTER_PARSE.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |()| {
                if !done {
                    fs::OpenOptions::new()
                        .append(true)
                        .open(&w)
                        .unwrap()
                        .write_all(&t)
                        .unwrap();
                    done = true;
                }
            }));
        });
        // The first build, before any retry: its digests are sealed where
        // the parser stopped, so it names the header alone, and it is not
        // an index of the whole file.
        let o = open_vcf(&vcf).unwrap();
        let first = build_of_open(&vcf, &o);
        AFTER_PARSE.with(|h| *h.borrow_mut() = None);
        assert_eq!(
            first.generation, gh,
            "the digests went past the bytes the parser consumed"
        );
        assert!(
            matches!(first.index, Index::Unsettled(_)),
            "a build of the header alone was given after the file grew: {:?}",
            first.index
        );
        let got = vcf_index(&vcf);
        let (g, _, i) = got.unwrap();
        if let Index::Built(b) = &i {
            assert!(
                !(g == gw && **b == *prefix),
                "the header's index was given under the whole file's generation"
            );
        }
        // The build is tried again and names the whole file.
        assert_eq!(g, gw, "{i:?}");
        assert!(matches!(&i, Index::Built(b) if **b == *whole), "{i:?}");
        AGE.set(None);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_whole_get_opened_on_a_prefix_never_answers_under_the_whole_generation() {
        // A whole GET opens the file while it holds only its first block;
        // the rest comes back before the build reaches the end. The build
        // then reads the whole file, but the answer is cut to the size at
        // the open: it must be 503, never that prefix under the whole
        // file's generation.
        let dir = scratch("prefix-open");
        let vcf = dir.join("S.vcf.gz");
        let a = big_vcf(&vcf);
        let (gw, _, iw) = vcf_index(&vcf).unwrap();
        assert!(matches!(iw, Index::Built(_)), "{iw:?}");
        fs::OpenOptions::new()
            .write(true)
            .open(&vcf)
            .unwrap()
            .set_len(BLOCK)
            .unwrap();
        let (w, rest) = (vcf.clone(), a[BLOCK as usize..].to_vec());
        let mut done = false;
        DURING_BUILD.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |read| {
                if !done && read > 0 {
                    overwrite(&w, &rest, BLOCK);
                    done = true;
                }
            }));
        });
        let whole = |vcf: &Path| -> Result<Vec<u8>, u16> {
            let mut b =
                open_slot(&Served::Vcf(vcf.to_owned()), Some(&gw), None).map_err(|e| e.0)?;
            let mut got = Vec::new();
            b.reader.read_to_end(&mut got).unwrap();
            Ok(got)
        };
        let got = whole(&vcf);
        DURING_BUILD.with(|h| *h.borrow_mut() = None);
        match got {
            Err(code) => assert_eq!(code, 503),
            Ok(got) => panic!(
                "a whole GET answered {} of {} bytes under the whole file's generation",
                got.len(),
                a.len()
            ),
        }
        // The file is whole and stable now: the same GET gets all of it.
        assert_eq!(
            whole(&vcf),
            Ok(a),
            "the stable retry did not get the whole file"
        );
        BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .retain(|(p, _, _)| p != &vcf);
        fs::remove_dir_all(&dir).unwrap();
    }

    /// A VCF of two BGZF parts cut just after the first digit of a POS, as
    /// Codex's review describes: the header, padded to `pad` bytes of
    /// incompressible lines, then the record's name and first digit; then
    /// the rest of the record. The parts and the whole file.
    fn cut_after_a_digit(pad: usize) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let bgzf = |text: &str| {
            let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN).unwrap();
            w.write_all(text.as_bytes()).unwrap();
            w.finish().unwrap()
        };
        let mut head = String::from("##fileformat=VCFv4.2\n");
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        while head.len() < pad {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            head.push_str(&format!("##x={x:016x}\n"));
        }
        head.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        let p = bgzf(&format!("{head}cA\t1"));
        let q = bgzf("23456\t7\tA\tG\t50\tPASS\t.\n");
        let f = [p.clone(), q.clone()].concat();
        (p, q, f)
    }

    /// The generation and index of a stable build of `bytes`, at its own
    /// path so no kept build is used.
    fn stable(dir: &Path, bytes: &[u8]) -> (String, Arc<Vec<u8>>) {
        let control = dir.join("control.vcf.gz");
        fs::write(&control, bytes).unwrap();
        let (g, _, i) = vcf_index(&control).unwrap();
        let Index::Built(i) = i else { panic!("{i:?}") };
        (g, i)
    }

    /// Restores `q` at the end of `p` on the second read that reports
    /// `p`'s length: the first ends `p`, the second is the empty read at
    /// its end. With `cut`, the file is cut to `p` on the first read that
    /// gives bytes. Whether the restore ran.
    fn restore_after_the_end(vcf: &Path, p: &[u8], q: &[u8], cut: bool) -> Rc<Cell<bool>> {
        let fired = Rc::new(Cell::new(false));
        let (w, at, q, f) = (vcf.to_owned(), p.len() as u64, q.to_vec(), fired.clone());
        let (mut seen, mut cut) = (0, cut);
        DURING_BUILD.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |read| {
                if cut && read > 0 {
                    fs::OpenOptions::new()
                        .write(true)
                        .open(&w)
                        .unwrap()
                        .set_len(at)
                        .unwrap();
                    cut = false;
                }
                if read == at {
                    seen += 1;
                    if seen == 2 {
                        overwrite(&w, &q, at);
                        f.set(true);
                    }
                }
            }));
        });
        fired
    }

    #[test]
    fn a_line_cut_by_a_passing_end_of_file_is_never_indexed_under_its_generation() {
        // Codex 1204Z, the library case: the file is cut inside a line,
        // the build reads to that end, and the rest comes back before the
        // next read. The first empty read must end the read for good.
        let dir = scratch("cut-line");
        let vcf = dir.join("S.vcf.gz");
        let (p, q, f) = cut_after_a_digit(0);
        let (g, want) = stable(&dir, &f);
        fs::write(&vcf, &f).unwrap();
        let o = open_vcf(&vcf).unwrap();
        fs::OpenOptions::new()
            .write(true)
            .open(&vcf)
            .unwrap()
            .set_len(p.len() as u64)
            .unwrap();
        let fired = restore_after_the_end(&vcf, &p, &q, false);
        let first = build_of_open(&vcf, &o);
        DURING_BUILD.with(|h| *h.borrow_mut() = None);
        assert!(fired.get(), "the restore never ran");
        if let Index::Built(i) = &first.index {
            assert!(
                !(first.generation == g && **i != *want),
                "another index was given under the file's generation"
            );
        }
        assert!(
            matches!(first.index, Index::Unsettled(_)),
            "{:?}",
            first.index
        );
        let kept = BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .iter()
            .any(|(p, _, _)| p == &vcf);
        assert!(!kept, "the build was kept");
        let (g2, _, i2) = vcf_index(&vcf).unwrap();
        assert_eq!(g2, g);
        assert!(matches!(&i2, Index::Built(i) if **i == *want), "{i2:?}");
        BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .retain(|(p, _, _)| p != &vcf);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn an_index_get_whose_file_is_cut_inside_a_line_answers_503() {
        // Codex 1204Z, the HTTP case: a cold index GET; the first part is
        // larger than the first refill, the file is cut on the first read
        // that gives bytes and put back after the empty read at the cut.
        let dir = scratch("cut-line-get");
        let vcf = dir.join("S.vcf.gz");
        let (p, q, f) = cut_after_a_digit(64 << 10);
        assert!(p.len() > 8 << 10, "{}", p.len());
        let (g, want) = stable(&dir, &f);
        fs::write(&vcf, &f).unwrap();
        let get = |vcf: &Path| -> Result<Vec<u8>, u16> {
            let mut b =
                open_slot(&Served::PrivateTbi(vcf.to_owned()), Some(&g), None).map_err(|e| e.0)?;
            let mut got = Vec::new();
            b.reader.read_to_end(&mut got).unwrap();
            Ok(got)
        };
        let fired = restore_after_the_end(&vcf, &p, &q, true);
        let got = get(&vcf);
        DURING_BUILD.with(|h| *h.borrow_mut() = None);
        assert!(fired.get(), "the restore never ran");
        assert_eq!(got.map(|i| i == *want), Err(503));
        assert_eq!(get(&vcf), Ok(want.to_vec()), "the stable retry");
        BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .retain(|(p, _, _)| p != &vcf);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_end_size_is_the_open_files_not_the_paths() {
        // The size at the end of the read comes from the open file: the
        // path may name another file by then. Here the open file grows
        // after its read ended, and a file of the old size takes its path.
        let dir = scratch("end-size");
        let vcf = dir.join("S.vcf.gz");
        let (_, _, f) = cut_after_a_digit(0);
        fs::write(&vcf, &f).unwrap();
        let o = open_vcf(&vcf).unwrap();
        let (w, f2, len) = (vcf.clone(), f.clone(), f.len() as u64);
        let mut seen = 0;
        DURING_BUILD.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |read| {
                if read == len {
                    seen += 1;
                    if seen == 2 {
                        let mut a = fs::OpenOptions::new().append(true).open(&w).unwrap();
                        a.write_all(b"x").unwrap();
                        let other = w.with_extension("new");
                        fs::write(&other, &f2).unwrap();
                        fs::rename(&other, &w).unwrap();
                    }
                }
            }));
        });
        let b = build_of_open(&vcf, &o);
        DURING_BUILD.with(|h| *h.borrow_mut() = None);
        assert!(
            matches!(b.index, Index::Unsettled(_)),
            "a file that grew after the read was taken whole: {:?}",
            b.index
        );
        fs::remove_dir_all(&dir).unwrap();
    }

    fn contigs() -> Vec<(String, u64)> {
        vec![("chr1".into(), 3000), ("chr2".into(), 1000)]
    }

    #[test]
    fn a_vcf_range_past_the_end_answers_416_and_builds_nothing() {
        // An unsatisfiable range needs only the size: the sender answers
        // 416 with the VCF's size, and no index is built for it.
        let dir = scratch("range-past-end");
        let vcf = dir.join("S.vcf.gz");
        let bytes = big_vcf(&vcf);
        let size = bytes.len() as u64;
        for range in [format!("bytes={size}-"), format!("bytes={}-", size + 9)] {
            let b = open_slot(&Served::Vcf(vcf.clone()), Some("0000"), Some(&range))
                .map_err(|e| e.0)
                .unwrap_or_else(|code| panic!("{range}: {code}"));
            assert_eq!(b.size, size, "{range}");
            assert_eq!(parse_range(Some(&range), b.size), Range::Bad, "{range}");
            let mut out = Vec::new();
            let mut reader = b.reader;
            let code = send_part(&mut out, false, "x", &mut reader, b.size, Some(&range)).unwrap();
            let head = String::from_utf8_lossy(&out);
            assert_eq!(code, 416, "{head}");
            assert!(
                head.contains(&format!("Content-Range: bytes */{size}")),
                "{head}"
            );
        }
        assert_eq!(index_builds(&vcf), 0, "a range past the end built an index");
        // Control: a range inside the file builds the index, and the count
        // sees it.
        let (g, _, i) = vcf_index(&vcf).unwrap();
        assert!(matches!(i, Index::Built(_)), "{i:?}");
        assert_eq!(answer(&vcf, &g, "bytes=0-9"), Ok(bytes[..10].to_vec()));
        assert!(index_builds(&vcf) > 0, "the control built no index");
    }

    #[test]
    fn a_build_started_before_the_vcf_settled_is_not_kept() {
        // The age that counts is the one when the build starts. The test
        // sets it, and moves it on while the build reads, so the build
        // passes the mark on a machine of any speed.
        let dir = scratch("settled-at-the-start");
        let vcf = dir.join("S.vcf.gz");
        big_vcf(&vcf);
        // How many builds one request made.
        let request = |start: Duration, end: Duration| {
            AGE.set(Some(start));
            DURING_BUILD.with(|h| *h.borrow_mut() = Some(Box::new(move |_| AGE.set(Some(end)))));
            let n = index_builds(&vcf);
            let (_, _, i) = vcf_index(&vcf).unwrap();
            DURING_BUILD.with(|h| *h.borrow_mut() = None);
            assert!(matches!(i, Index::Built(_)), "{i:?}");
            let made = index_builds(&vcf) - n;
            if made > 0 {
                assert_eq!(AGE.get(), Some(end), "the age did not move in the build");
            }
            made
        };
        let young = SETTLED - Duration::from_nanos(1);
        assert_eq!(request(young, SETTLED), 1);
        assert_eq!(
            request(SETTLED, SETTLED),
            1,
            "a build that started before the mark and ended at it was kept"
        );
        // Other tests can keep builds of their own in between.
        for n in 0..8 {
            let other = dir.join(format!("other{n}.vcf.gz"));
            big_vcf(&other);
            AGE.set(Some(SETTLED));
            vcf_index(&other).unwrap();
        }
        // Control: that build started at the mark, so it is kept.
        assert_eq!(request(SETTLED, SETTLED), 0, "a settled build was not kept");
        AGE.set(None);
        BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .retain(|(p, _, _)| !p.starts_with(&dir));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_vcf_that_changes_on_every_try_gets_no_track_and_a_reload_note() {
        // Every config build sees the file grow: the track is left out and
        // the note names no file, but its slots stay reserved.
        let dir = scratch("unsettled-config");
        let fasta = dir.join("ref.fa");
        fs::write(&fasta, format!(">chr1\n{}\n", "A".repeat(60))).unwrap();
        fs::write(plus(&fasta, ".fai"), "chr1\t60\t6\t60\t61\n").unwrap();
        let vcf = dir.join("secret-name.vcf.gz");
        let bgzf = |text: &str| {
            let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::<usize>::MIN).unwrap();
            w.write_all(text.as_bytes()).unwrap();
            w.finish().unwrap()
        };
        let head = bgzf(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=60>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        let line = bgzf("chr1\t5\t.\tA\tG\t50\tPASS\t.\n");
        fs::write(&vcf, &head).unwrap();
        let w = vcf.clone();
        AFTER_PARSE.with(|h| {
            *h.borrow_mut() = Some(Box::new(move |()| {
                fs::OpenOptions::new()
                    .append(true)
                    .open(&w)
                    .unwrap()
                    .write_all(&line)
                    .unwrap();
            }));
        });
        let cfg = build_config("S", &fasta, None, Some(&vcf), None, None);
        AFTER_PARSE.with(|h| *h.borrow_mut() = None);
        let cfg = cfg.unwrap();
        let text = cfg.to_json();
        assert!(!text.contains("secret-name"), "{text}");
        assert!(!text.contains("small variants\""), "{text}");
        assert_eq!(cfg.notes.len(), 1, "{:?}", cfg.notes);
        assert!(
            cfg.notes[0].contains("Reload the page in a moment")
                && !cfg.notes[0].contains("secret"),
            "{:?}",
            cfg.notes
        );
        // The reference and its index, then the VCF and its index.
        assert!(
            matches!(&cfg.files[2..], [Served::Vcf(_), Served::PrivateTbi(_)]),
            "{:?}",
            cfg.files
        );
        // Control: once the file settles, the track and its index are shown.
        let cfg = build_config("S", &fasta, None, Some(&vcf), None, None).unwrap();
        let text = cfg.to_json();
        let tbi = Served::PrivateTbi(vcf.clone()).name();
        assert!(text.contains(&tbi), "{text}");
        assert!(cfg.notes.is_empty(), "{:?}", cfg.notes);
    }

    #[test]
    fn a_locus_is_checked_against_the_reference() {
        let c = contigs();
        assert_eq!(check_locus(None, &c).unwrap(), "chr1");
        assert_eq!(check_locus(Some(""), &c).unwrap(), "chr1");
        for ok in [
            "chr2",
            "chr1:451",
            "chr1:1,000-2,000",
            "chr1:5-5",
            "chr1:1-3000",
        ] {
            assert_eq!(check_locus(Some(ok), &c).unwrap(), ok);
        }
        for bad in [
            "chr9:100",
            "chr1:99999",
            "chr1;alert(1)",
            "BRCA1 x",
            "chr1:0",
            "chr1:",
            "chr1:-5",
            "chr1:5-",
            ":5",
            "chr1:99999999999999999999999",
        ] {
            assert!(check_locus(Some(bad), &c).is_err(), "{bad} was accepted");
        }
    }

    #[test]
    fn a_reversed_locus_is_refused() {
        let e = check_locus(Some("chr1:2,000-1000"), &contigs()).unwrap_err();
        assert!(
            e.contains("ends before it starts") && e.contains("chr1:1000-2000"),
            "{e}"
        );
    }

    #[test]
    fn ranges_as_http_reads_them() {
        assert_eq!(parse_range(None, 100), Range::Whole);
        assert_eq!(parse_range(Some("bytes=10-19"), 100), Range::Part(10, 19));
        assert_eq!(parse_range(Some(" bytes=90- "), 100), Range::Part(90, 99));
        assert_eq!(parse_range(Some("bytes=-28"), 100), Range::Part(72, 99));
        assert_eq!(parse_range(Some("bytes=-500"), 100), Range::Part(0, 99));
        assert_eq!(parse_range(Some("bytes=50-5000"), 100), Range::Part(50, 99));
        assert_eq!(parse_range(Some("bytes=100-"), 100), Range::Bad);
        assert_eq!(parse_range(Some("bytes=20-10"), 100), Range::Bad);
        assert_eq!(parse_range(Some("bytes=-"), 100), Range::Whole);
        assert_eq!(parse_range(Some("bytes=1-2,5-6"), 100), Range::Whole);
        assert_eq!(parse_range(Some("items=1-2"), 100), Range::Whole);
    }

    #[test]
    fn names_are_quoted_and_unquoted_as_urllib_does() {
        assert_eq!(quote("my ref#1?.fasta"), "my%20ref%231%3F.fasta");
        assert_eq!(quote("año.bam"), "a%C3%B1o.bam");
        assert_eq!(unquote("my%20ref%231%3F.fasta"), "my ref#1?.fasta");
        assert_eq!(unquote("100%"), "100%");
        assert_eq!(unquote("%zz%4"), "%zz%4");
        assert_eq!(unquote("..%2F..%2Fx"), "../../x");
    }

    #[test]
    fn a_kept_build_of_a_file_that_differs_only_in_inode_is_not_used() {
        // Another file at the VCF's path with the same device, size, mtime
        // and ctime: only the inode tells them apart, so a build kept for it
        // must not be used for the VCF. No call sets a ctime, and a rename
        // moves it, so two real files never share one here: the kept build
        // is planted under the VCF's own key with the inode of another file
        // of the same size.
        let dir = std::env::temp_dir().join(format!("og-live-inode-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let (vcf, other) = (dir.join("S.vcf.gz"), dir.join("other.vcf.gz"));
        let text = b"not a VCF, so no index can be built for it";
        fs::write(&vcf, text).unwrap();
        fs::write(&other, vec![b'x'; text.len()]).unwrap();
        let o = open_vcf(&vcf).unwrap();
        let theirs = fs::metadata(&other).unwrap();
        assert_ne!(o.file.metadata().unwrap().ino(), theirs.ino());
        let plant = |k: Key| {
            let planted = Arc::new(Build {
                generation: "planted".into(),
                digests: Vec::new(),
                index: Index::Built(Arc::new(b"the index of another file".to_vec())),
            });
            let mut builds = BUILDS.lock().unwrap_or_else(PoisonError::into_inner);
            builds.retain(|(p, _, _)| p != &vcf);
            builds.insert(0, (vcf.clone(), k, planted.clone()));
            planted
        };
        let used = |planted: &Arc<Build>| Arc::ptr_eq(&build_of_open(&vcf, &o), planted);
        let mut only_inode = o.key;
        only_inode.0[1] = key(&theirs).0[1];
        let planted = plant(only_inode);
        assert!(
            !used(&planted),
            "a build kept for a file that differs from the VCF only in inode was used"
        );
        // The control: planted under the VCF's own key, it is used.
        let planted = plant(o.key);
        assert!(
            used(&planted),
            "a build kept under the VCF's own key was not used"
        );
        BUILDS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .retain(|(p, _, _)| p != &vcf);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_host_port_is_stripped_before_the_allow_list() {
        assert_eq!(host_name("127.0.0.1:8765"), "127.0.0.1");
        assert_eq!(host_name("[::1]:8765"), "[::1]");
        assert_eq!(host_name("[::1]"), "[::1]");
        assert_eq!(host_name("localhost"), "localhost");
        assert_eq!(host_name("evil.example:80"), "evil.example");
    }

    #[test]
    fn build_config_within_refuses_outside_vcf_symlink_and_admits_inside_vcf() {
        use std::os::unix::fs::symlink;
        let base = og_io::scratch::ScratchDir::new("og-live-vcf-confined");
        let root = base.join("gd");
        let run = root.join("S");
        let out = base.join("out");
        fs::create_dir_all(run.join("vcf")).unwrap();
        fs::create_dir_all(root.join("reference")).unwrap();
        fs::create_dir_all(&out).unwrap();

        let contigs = vec![("chr1".to_owned(), "ACGT".repeat(50))];
        let fa = root.join("reference/ref.fa");
        og_browser::synthetic::write_fasta(&fa, &contigs);
        let outside_vcf = out.join("outside.vcf.gz");
        let variants = vec![("chr1", 10i64, "A".to_owned(), "G".to_owned(), "0/1")];
        og_browser::synthetic::write_vcf(&outside_vcf, &contigs, &variants, false);
        let vcf_link = run.join("vcf/outside.vcf.gz");
        symlink(&outside_vcf, &vcf_link).unwrap();

        let cfg_out = build_config_within(
            "S",
            &fa,
            None,
            Some(&vcf_link),
            None,
            None,
            true,
            &[&root, &run],
        )
        .unwrap();
        let out_tracks = match &cfg_out.json {
            Value::Object(m) => match m.get("tracks") {
                Some(Value::Array(a)) => a.len(),
                _ => 0,
            },
            _ => 0,
        };
        assert_eq!(out_tracks, 0, "outside VCF symlink produced a track");
        assert!(
            cfg_out.notes.iter().any(|n| n.contains("cannot be read")),
            "expected refusal note, got {:?}",
            cfg_out.notes
        );

        // Positive control: the exact same VCF inside the run is admitted.
        let inside_vcf = run.join("vcf/inside.vcf.gz");
        fs::copy(&outside_vcf, &inside_vcf).unwrap();
        let cfg_in = build_config_within(
            "S",
            &fa,
            None,
            Some(&inside_vcf),
            None,
            None,
            true,
            &[&root, &run],
        )
        .unwrap();
        let in_tracks = match &cfg_in.json {
            Value::Object(m) => match m.get("tracks") {
                Some(Value::Array(a)) => a.len(),
                _ => 0,
            },
            _ => 0,
        };
        assert_eq!(in_tracks, 1, "inside VCF control did not produce a track");
    }
}
