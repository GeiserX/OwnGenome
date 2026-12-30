//! Reading and writing files the way OwnGenome's Python tools do.
//!
//! - [`open`]: a path or `-` (stdin), plain or gzip, sniffed by its magic
//!   bytes. Multi-member gzip, BGZF included, is read to the end, and NUL
//!   padding after a member is skipped, as Python's `gzip` does.
//! - [`Lines`]: Python's text mode with `newline=None`: `\n`, `\r\n` and a
//!   lone `\r` each end a line and read as `\n`; UTF-8 strict or `replace`.
//! - [`AtomicFile`]: written beside the target and renamed over it on
//!   [`AtomicFile::commit`], so a reader never sees half a file. What it
//!   writes is owner-only (0600) whatever the umask.
//! - [`bgzf`]: the same reading with BGZF inflated on many cores, and a
//!   BGZF writer that compresses on many cores.
//! - [`confined`]: a file opened once and checked on its descriptor: a
//!   regular file, and inside the folders it must lie in.
//! - [`tabix`]: the lines of a region of a bgzipped file, through its
//!   `.tbi` or `.csi` index, as `tabix FILE seq:beg-end` prints them.
//! - [`owned_index`]: the only way og reads a VCF through an index: one og
//!   built for that very file, proven by the marker it wrote beside it.
//! - [`tabix_write`]: `og vcf index`, the `.tbi` htslib 1.24 writes for a
//!   BGZF VCF.
//! - [`zip`]: a zip read as Python's `zipfile` reads it, each member
//!   streamed out with its CRC-32 checked.

pub mod assets;
pub mod bgzf;
pub mod confined;
pub mod owned_index;
pub mod scratch;
pub mod tabix;
pub mod tabix_write;
pub mod zip;

use flate2::bufread::GzDecoder;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Lowercase hex SHA-256 digest of the raw bytes of `path`.
pub fn sha256_file(path: impl AsRef<Path>) -> io::Result<String> {
    use sha2::{Digest, Sha256};
    let mut f = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = [0u8; 1 << 16];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(hex(&h.finalize()))
}

/// Lowercase hex SHA-256 digest of `bytes`.
pub fn sha256(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    hex(&Sha256::digest(bytes))
}

fn hex(digest: &[u8]) -> String {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(2 * digest.len());
    for b in digest {
        let _ = write!(out, "{b:02x}");
    }
    out
}

/// Opens `path` for reading (`-` is stdin), decompressing gzip and BGZF.
pub fn open(path: impl AsRef<Path>) -> io::Result<Box<dyn BufRead>> {
    let path = path.as_ref();
    let inner: Box<dyn Read> = if path == Path::new("-") {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(path)?)
    };
    reader(inner)
}

/// Wraps any reader: gzip when it starts with the gzip magic, plain otherwise.
pub fn reader(mut inner: impl Read + 'static) -> io::Result<Box<dyn BufRead>> {
    // Read the magic byte by byte: a pipe may hand over one byte at a time.
    let mut head = Vec::with_capacity(2);
    let mut byte = [0u8; 1];
    while head.len() < 2 {
        match inner.read(&mut byte) {
            Ok(0) => break,
            Ok(_) => head.push(byte[0]),
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    let gz = head == GZIP_MAGIC;
    let buf = BufReader::with_capacity(1 << 16, io::Cursor::new(head).chain(inner));
    Ok(if gz {
        Box::new(BufReader::with_capacity(
            1 << 16,
            Members {
                dec: GzDecoder::new(ReaderSlot(Some(buf))),
                eof: false,
            },
        ))
    } else {
        Box::new(buf)
    })
}

/// Holder allowing [`Members`] to pass its buffered reader back to
/// [`GzDecoder::reset`] without reallocating the inflate state on each member.
struct ReaderSlot<R>(Option<R>);

impl<R: Read> Read for ReaderSlot<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.0.as_mut().expect("reader present").read(buf)
    }
}

impl<R: BufRead> BufRead for ReaderSlot<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.0.as_mut().expect("reader present").fill_buf()
    }

    fn consume(&mut self, amt: usize) {
        self.0.as_mut().expect("reader present").consume(amt);
    }
}

/// Gzip members one after another, as Python's `gzip` reads them: NUL bytes
/// between or after members are padding, and the stream may end in them.
///
/// Reuses [`GzDecoder`] via [`GzDecoder::reset`] across members so CRC-32 and
/// ISIZE verification stay active on every member without reallocating the
/// inflate state per BGZF block.
struct Members<R: BufRead> {
    dec: GzDecoder<ReaderSlot<R>>,
    eof: bool,
}

impl<R: BufRead> Read for Members<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.eof || buf.is_empty() {
            return Ok(0);
        }
        loop {
            let n = self.dec.read(buf)?;
            if n > 0 {
                return Ok(n);
            }
            // This member has ended (CRC-32 and ISIZE verified): skip NUL
            // padding, then reset the decoder on the same reader for the next.
            {
                let inner = self.dec.get_mut();
                loop {
                    let rest = inner.fill_buf()?;
                    if rest.is_empty() {
                        self.eof = true;
                        return Ok(0);
                    }
                    let zeros = rest.iter().take_while(|&&c| c == 0).count();
                    let more = zeros < rest.len();
                    inner.consume(zeros);
                    if more {
                        break;
                    }
                }
            }
            let inner = self.dec.get_mut().0.take().expect("reader present");
            self.dec.reset(ReaderSlot(Some(inner)));
        }
    }
}

/// How invalid UTF-8 is read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Utf8 {
    /// `errors="strict"`: an error.
    Strict,
    /// `errors="replace"`: U+FFFD for each invalid sequence.
    Replace,
}

/// Python's universal-newline text reader over any [`BufRead`].
pub struct Lines<R> {
    inner: R,
    raw: Vec<u8>,
    skip_lf: bool,
    utf8: Utf8,
}

impl<R: BufRead> Lines<R> {
    pub fn new(inner: R, utf8: Utf8) -> Self {
        Lines {
            inner,
            raw: Vec::new(),
            skip_lf: false,
            utf8,
        }
    }

    /// Python's `readline()`: the next line with its ending turned into
    /// `\n` (none on a last line without one), or `false` at the end.
    pub fn read_line(&mut self, out: &mut String) -> io::Result<bool> {
        out.clear();
        self.raw.clear();
        // A CR ends this record immediately. Consume a following LF on the
        // next call, including when CR is the last byte of a buffer.
        if self.skip_lf {
            if self.inner.fill_buf()?.first() == Some(&b'\n') {
                self.inner.consume(1);
            }
            self.skip_lf = false;
        }
        let ended = loop {
            let bytes = self.inner.fill_buf()?;
            if bytes.is_empty() {
                if self.raw.is_empty() {
                    return Ok(false);
                }
                break false;
            }
            if let Some(k) = memchr::memchr2(b'\r', b'\n', bytes) {
                self.raw.extend_from_slice(&bytes[..k]);
                self.skip_lf = bytes[k] == b'\r';
                self.inner.consume(k + 1);
                break true;
            }
            let n = bytes.len();
            self.raw.extend_from_slice(bytes);
            self.inner.consume(n);
        };
        // Consume the record before decoding so a strict UTF-8 error is
        // raised only once when a caller continues with the next record.
        let body = &self.raw;
        match self.utf8 {
            Utf8::Strict => out.push_str(
                std::str::from_utf8(body)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?,
            ),
            Utf8::Replace => out.push_str(&String::from_utf8_lossy(body)),
        }
        if ended {
            out.push('\n');
        }
        Ok(true)
    }
}

impl<R: BufRead> Iterator for Lines<R> {
    type Item = io::Result<String>;

    /// Each line without its ending, as `line.rstrip("\n")` after Python's
    /// universal-newline reading.
    fn next(&mut self) -> Option<Self::Item> {
        let mut s = String::new();
        match self.read_line(&mut s) {
            Ok(true) => {
                if s.ends_with('\n') {
                    s.pop();
                }
                Some(Ok(s))
            }
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

/// A file written under a temporary name and renamed into place by
/// [`commit`](AtomicFile::commit). Dropped without a commit, the temporary
/// file is removed and the target is untouched.
///
/// The temporary file is always a new file: a file or link already at its
/// name is left alone and the next name is tried. Its name is
/// `.<target>.tmp-<pid>-<nonce>-<n>`: `<nonce>` is drawn once per process,
/// so the files that killed runs left behind never use up the names of a
/// later run with the same pid (in a container og is often pid 1 on every
/// run). A target name too long to take the whole suffix within 255 bytes
/// is cut short in the temporary name. On Unix it is created mode 0600, or
/// with the mode of the target it replaces when that is a regular file with
/// a stricter mode, so the umask never makes an output readable by others
/// (a umask can still take bits away).
///
/// When og runs as root and `NXF_OWNER` names an owner as `uid:gid`, the
/// temporary file is handed to that owner. Nextflow sets `NXF_OWNER` to the
/// user who started the run in each docker task when `docker.fixOwnership`
/// is on, as the pipeline's docker profile does: without the hand-over that
/// user could not read an owner-only output og wrote as root. Without
/// `NXF_OWNER`, a file og writes as root stays root's.
pub struct AtomicFile {
    tmp: PathBuf,
    target: PathBuf,
    out: Option<BufWriter<File>>,
    failure: Option<io::Error>,
}

/// The number in the next temporary name, so two files open in one process
/// never share one.
static NEXT_TMP: AtomicU64 = AtomicU64::new(0);

/// How many temporary names are tried before giving up.
const TMP_TRIES: usize = 64;

/// The longest file name most file systems take (`NAME_MAX`), in bytes.
const NAME_MAX: usize = 255;

/// `.<name><suffix>`, with `<name>` cut short when the whole would be longer
/// than [`NAME_MAX`] bytes, so a target whose own name fits never fails
/// for the length of its temporary name. A name that fits keeps the
/// `.<name>.tmp-` prefix that cleanups of killed runs match.
fn tmp_name(name: &std::ffi::OsStr, suffix: &str) -> std::ffi::OsString {
    let mut tmp = std::ffi::OsString::from(".");
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        let bytes = name.as_bytes();
        let room = NAME_MAX.saturating_sub(1 + suffix.len());
        let mut cut = bytes.len().min(room);
        // Move back to the start of a split UTF-8 sequence.
        while cut > 0 && cut < bytes.len() && (bytes[cut] & 0xC0) == 0x80 {
            cut -= 1;
        }
        tmp.push(std::ffi::OsStr::from_bytes(&bytes[..cut]));
    }
    #[cfg(not(unix))]
    tmp.push(name);
    tmp.push(suffix);
    tmp
}

/// The part of every temporary name that differs from one process to the
/// next even when the pid is the same: the time the first file was opened,
/// hashed with the random keys the standard library draws for each process.
fn tmp_nonce() -> u64 {
    static NONCE: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *NONCE.get_or_init(|| {
        use std::hash::{BuildHasher, Hasher};
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos());
        let mut h = std::collections::hash_map::RandomState::new().build_hasher();
        h.write_u128(nanos);
        h.write_u32(std::process::id());
        h.finish()
    })
}

/// Writes `body` atomically to `path` through [`AtomicFile`].
pub fn write_atomic(path: impl AsRef<Path>, body: &[u8]) -> io::Result<()> {
    let mut f = AtomicFile::create(path)?;
    f.write_all(body)?;
    f.commit()
}

impl AtomicFile {
    pub fn create(target: impl AsRef<Path>) -> io::Result<Self> {
        let target = target.as_ref().to_path_buf();
        let name = target
            .file_name()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "no file name"))?;
        let mode = temp_mode(&target);
        let pid = std::process::id();
        let nonce = tmp_nonce();
        let mut taken = None;
        for _ in 0..TMP_TRIES {
            let n = NEXT_TMP.fetch_add(1, Ordering::Relaxed);
            let tmp =
                target.with_file_name(tmp_name(name, &format!(".tmp-{pid}-{nonce:016x}-{n}")));
            match new_file(&tmp, mode) {
                Ok(f) => {
                    give_to_nxf_owner(&f);
                    return Ok(AtomicFile {
                        tmp,
                        target,
                        out: Some(BufWriter::new(f)),
                        failure: None,
                    });
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => taken = Some(e),
                Err(e) => return Err(e),
            }
        }
        Err(taken.expect("at least one name was tried"))
    }

    // A failed direct write leaves nothing in BufWriter for commit to flush.
    // Interrupted writes are retried by write_all and need not abort the file.
    fn record_error(&mut self, error: &io::Error) {
        if error.kind() != io::ErrorKind::Interrupted && self.failure.is_none() {
            self.failure = Some(match error.raw_os_error() {
                Some(code) => io::Error::from_raw_os_error(code),
                None => io::Error::new(error.kind(), error.to_string()),
            });
        }
    }

    /// Flushes and renames over the target. On an error, including a prior
    /// write or flush failure other than `Interrupted`, the temporary file
    /// is removed and the target is untouched.
    pub fn commit(mut self) -> io::Result<()> {
        if let Some(error) = self.failure.take() {
            return Err(error);
        }
        let out = self.out.take().expect("committed once");
        let done = out
            .into_inner()
            .map_err(io::IntoInnerError::into_error)
            .and_then(|f| {
                drop(f);
                fs::rename(&self.tmp, &self.target)
            });
        if done.is_err() {
            let _ = fs::remove_file(&self.tmp);
        }
        done
    }
}

/// The mode of a new temporary file: 0600, less any owner bit the target
/// it replaces lacks (a 0400 target stays 0400). Only a regular file at the
/// target's path counts: a link there is replaced, not written through, so
/// the mode of what it points to does not (a link to a 0200 file gives
/// 0600).
#[cfg(unix)]
fn temp_mode(target: &Path) -> u32 {
    use std::os::unix::fs::PermissionsExt;
    match fs::symlink_metadata(target) {
        Ok(m) if m.is_file() => 0o600 & m.permissions().mode(),
        _ => 0o600,
    }
}

#[cfg(not(unix))]
fn temp_mode(_target: &Path) -> u32 {
    0
}

/// Hands a file og created as root to the owner `NXF_OWNER` names
/// (`uid:gid`, both numbers), the user who started the Nextflow run. Nothing
/// changes when og is not root or `NXF_OWNER` is unset or not `uid:gid`.
/// Best effort: when the change fails, the file stays root's and og prints
/// one warning.
#[cfg(unix)]
fn give_to_nxf_owner(file: &File) {
    use std::os::unix::fs::MetadataExt;
    if !file.metadata().is_ok_and(|m| m.uid() == 0) {
        return;
    }
    let Some((uid, gid)) = std::env::var("NXF_OWNER")
        .ok()
        .and_then(|v| parse_owner(&v))
    else {
        return;
    };
    if let Err(e) = std::os::unix::fs::fchown(file, Some(uid), Some(gid)) {
        static WARNED: std::sync::Once = std::sync::Once::new();
        WARNED.call_once(|| {
            eprintln!("WARNING: could not give og's output to NXF_OWNER {uid}:{gid}: {e}");
        });
    }
}

#[cfg(not(unix))]
fn give_to_nxf_owner(_file: &File) {}

/// `uid:gid` as two numbers, the form Nextflow writes `NXF_OWNER` in
/// (`$(id -u):$(id -g)`); anything else is none.
#[cfg(unix)]
fn parse_owner(value: &str) -> Option<(u32, u32)> {
    let (uid, gid) = value.split_once(':')?;
    let number = |s: &str| {
        if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        s.parse::<u32>().ok()
    };
    Some((number(uid)?, number(gid)?))
}

/// Creates `path`, failing with `AlreadyExists` when anything is there,
/// a link included (`O_CREAT | O_EXCL`).
fn new_file(path: &Path, mode: u32) -> io::Result<File> {
    let mut options = fs::OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    std::os::unix::fs::OpenOptionsExt::mode(&mut options, mode);
    #[cfg(not(unix))]
    let _ = mode;
    options.open(path)
}

impl Write for AtomicFile {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let result = match self.out.as_mut().expect("not committed").write(buf) {
            Ok(0) if !buf.is_empty() => Err(io::ErrorKind::WriteZero.into()),
            result => result,
        };
        result.inspect_err(|e| self.record_error(e))
    }
    fn flush(&mut self) -> io::Result<()> {
        self.out
            .as_mut()
            .expect("not committed")
            .flush()
            .inspect_err(|e| self.record_error(e))
    }
}

impl Drop for AtomicFile {
    fn drop(&mut self) {
        if self.out.take().is_some() {
            let _ = fs::remove_file(&self.tmp);
        }
    }
}

/// GRCh38's pseudoautosomal regions, 1-based and inclusive, as in
/// `assets/par_grch38.bed`.
const PAR_X: [(u64, u64); 2] = [(10_001, 2_781_479), (155_701_383, 156_030_895)];
const PAR_Y: [(u64, u64); 2] = [(10_001, 2_781_479), (56_887_903, 57_217_415)];

/// True where a caller may write one copy: chrX and chrY outside the
/// pseudoautosomal regions, and mitochondrial contigs (chrM/MT).
pub fn one_copy(chrom: &[u8], pos: u64) -> bool {
    let par = match chrom.strip_prefix(b"chr").unwrap_or(chrom) {
        b"X" => &PAR_X,
        b"Y" => &PAR_Y,
        b"M" | b"MT" => return true,
        _ => return false,
    };
    !par.iter().any(|&(a, b)| (a..=b).contains(&pos))
}

/// How many copies of the bases `lo` to `hi` (1-based, inclusive) a person
/// carries: 2 off chrX and chrY, and inside one pseudoautosomal region; 1
/// on a man's chrX or chrY with no base in one. `None` when that does not
/// follow: a span that crosses a PAR boundary, an empty span, a sex
/// chromosome of a person of unknown sex outside the PARs, or a woman's
/// chrY.
pub fn copies(chrom: &[u8], lo: u64, hi: u64, male: Option<bool>) -> Option<u8> {
    let par = match chrom.strip_prefix(b"chr").unwrap_or(chrom) {
        b"X" => &PAR_X,
        b"Y" => &PAR_Y,
        _ => return Some(2),
    };
    if lo == 0 || hi < lo {
        return None;
    }
    if par.iter().any(|&(a, b)| a <= lo && hi <= b) {
        return Some(2);
    }
    if par.iter().any(|&(a, b)| a <= hi && lo <= b) {
        return None;
    }
    match (male, chrom.ends_with(b"X")) {
        (Some(true), _) => Some(1),
        (Some(false), true) => Some(2),
        _ => None,
    }
}

/// What a structural variant caller's GT supports over the affected span.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SvGenotype {
    NotCalled,
    NoAlt,
    Single,
    Partial,
    Hemizygous,
    Homozygous,
    Heterozygous,
    DifferentAlts,
    Unresolved,
}

/// Diploid callers can repeat the only allele on a one-copy span. Two
/// distinct alleles there are conflicting evidence, even when both are ALT.
pub fn sv_genotype(gt: &str, copies: Option<u8>) -> SvGenotype {
    use SvGenotype::*;
    let alleles: Vec<_> = gt.trim().split(['/', '|']).collect();
    let alt = |a: &str| a.parse::<u32>().is_ok_and(|n| n > 0);
    match alleles.as_slice() {
        _ if alleles.iter().all(|a| matches!(*a, "." | "")) => NotCalled,
        _ if !alleles.iter().any(|a| alt(a)) => NoAlt,
        [_] if copies == Some(1) => Hemizygous,
        [_] => Single,
        [a, b] if a == b && copies == Some(1) => Hemizygous,
        [a, b] if a == b && copies == Some(2) => Homozygous,
        [a, b] if copies == Some(2) && alt(a) && alt(b) => DifferentAlts,
        ["0", _] | [_, "0"] if copies == Some(2) => Heterozygous,
        [".", _] | [_, "."] if copies == Some(2) => Partial,
        _ => Unresolved,
    }
}

/// Test helper: writes an executable script via a short-lived `/bin/sh` child
/// process so the calling process never opens the target inode for writing.
///
/// On Linux, if a test thread creates an executable script with
/// `std::fs::write` while another thread forks, the forked child inherits the
/// write descriptor until it execs; executing the script in that window fails
/// with `ETXTBSY` ("Text file busy"). Creating the file in a single-threaded
/// child process and waiting for it to exit guarantees no live write
/// descriptor exists before the caller executes the script.
#[doc(hidden)]
#[cfg(unix)]
pub fn write_executable_script(path: &Path, body: &str, mode: u32) -> io::Result<()> {
    use std::os::unix::fs::PermissionsExt;
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let mut child = std::process::Command::new("/bin/sh")
        .args([
            "-eu",
            "-c",
            "umask 077 && rm -f -- \"$1\" && cat > \"$1\"",
            "write-script",
        ])
        .arg(path)
        .stdin(std::process::Stdio::piped())
        .spawn()?;
    if let Some(mut stdin) = child.stdin.take() {
        stdin.write_all(body.as_bytes())?;
    }
    let status = child.wait()?;
    if !status.success() {
        return Err(io::Error::other(format!(
            "write_executable_script({}) exited with {status}",
            path.display()
        )));
    }
    fs::set_permissions(path, fs::Permissions::from_mode(mode))
}

/// The pieces of `first..=last` (1-based, inclusive) where [`one_copy`]
/// holds, in order: all of a mitochondrial span, a chrX or chrY span minus
/// the pseudoautosomal regions, and nothing elsewhere.
pub fn one_copy_pieces(chrom: &[u8], first: u64, last: u64) -> Vec<(u64, u64)> {
    let par = match chrom.strip_prefix(b"chr").unwrap_or(chrom) {
        b"X" => &PAR_X,
        b"Y" => &PAR_Y,
        b"M" | b"MT" if first <= last => return vec![(first, last)],
        _ => return Vec::new(),
    };
    let mut out = Vec::new();
    let mut at = first;
    for &(a, b) in par {
        if at > last {
            break;
        }
        if b < at {
            continue;
        }
        if a > at {
            out.push((at, last.min(a - 1)));
        }
        at = at.max(b.saturating_add(1));
    }
    if at <= last {
        out.push((at, last));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;

    #[test]
    fn one_copy_pieces_cut_out_the_pars() {
        // A chrX span from inside PAR1 to past its end keeps the part after it.
        assert_eq!(
            one_copy_pieces(b"chrX", 2_781_000, 2_781_600),
            vec![(2_781_480, 2_781_600)]
        );
        // Across PAR2's start; and a span with PAR2 inside it.
        assert_eq!(
            one_copy_pieces(b"X", 155_701_300, 155_701_400),
            vec![(155_701_300, 155_701_382)]
        );
        assert_eq!(
            one_copy_pieces(b"chrY", 56_887_900, 57_217_420),
            vec![(56_887_900, 56_887_902), (57_217_416, 57_217_420)]
        );
        assert_eq!(one_copy_pieces(b"chrX", 10_001, 2_781_479), vec![]);
        assert_eq!(one_copy_pieces(b"chrM", 1, 16_569), vec![(1, 16_569)]);
        assert_eq!(one_copy_pieces(b"chr1", 1, 100), vec![]);
        // Every piece agrees with one_copy at its ends and just outside.
        for &(a, b) in &one_copy_pieces(b"chrX", 1, 156_040_895) {
            assert!(one_copy(b"chrX", a) && one_copy(b"chrX", b));
            assert!(a == 1 || !one_copy(b"chrX", a - 1));
            assert!(!one_copy(b"chrX", b + 1) || b == 156_040_895);
        }
    }

    #[test]
    fn copies_of_a_span() {
        let man = Some(true);
        assert_eq!(copies(b"chr1", 5, 9, man), Some(2));
        assert_eq!(copies(b"chrX", 100_000_000, 100_001_000, man), Some(1));
        assert_eq!(
            copies(b"chrX", 100_000_000, 100_001_000, Some(false)),
            Some(2)
        );
        assert_eq!(copies(b"chrX", 100_000_000, 100_001_000, None), None);
        assert_eq!(copies(b"chrY", 20_000_000, 20_001_000, Some(false)), None);
        // inside PAR2, across its first base, and ending just before it
        assert_eq!(copies(b"chrX", 155_701_383, 155_702_000, man), Some(2));
        assert_eq!(copies(b"chrX", 155_700_001, 155_703_000, man), None);
        assert_eq!(copies(b"chrX", 155_700_001, 155_701_382, man), Some(1));
        // PAR1's last base, then the first base past it
        assert_eq!(copies(b"chrX", 2_781_000, 2_781_479, None), Some(2));
        assert_eq!(copies(b"chrX", 2_781_479, 2_781_479, man), Some(2));
        assert_eq!(copies(b"chrX", 2_781_480, 2_790_000, man), Some(1));
        assert_eq!(copies(b"chrX", 9, 3, man), None);
        assert_eq!(copies(b"chrX", 0, 3, man), None);
    }

    fn lines(bytes: &[u8], utf8: Utf8) -> Vec<String> {
        let mut l = Lines::new(io::Cursor::new(bytes.to_vec()), utf8);
        let mut out = Vec::new();
        let mut s = String::new();
        while l.read_line(&mut s).unwrap() {
            out.push(s.clone());
        }
        out
    }

    #[test]
    fn universal_newlines() {
        assert_eq!(
            lines(b"a\r\nb\rc\n\rd", Utf8::Strict),
            ["a\n", "b\n", "c\n", "\n", "d"]
        );
        assert_eq!(lines(b"x\r", Utf8::Strict), ["x\n"]);
        assert_eq!(lines(b"", Utf8::Strict), Vec::<String>::new());
        assert_eq!(
            lines(b"\xff\xe2\x82\n", Utf8::Replace),
            ["\u{fffd}\u{fffd}\n"]
        );
        // A strict error on one line is raised once; reading goes on after it.
        let mut l = Lines::new(io::Cursor::new(b"\xff\nok\n".to_vec()), Utf8::Strict);
        let mut s = String::new();
        assert!(l.read_line(&mut s).is_err());
        assert!(l.read_line(&mut s).unwrap());
        assert_eq!(s, "ok\n");
        assert!(!l.read_line(&mut s).unwrap());
        let it: Vec<String> = Lines::new(io::Cursor::new(b"a\r\nb".to_vec()), Utf8::Strict)
            .map(Result::unwrap)
            .collect();
        assert_eq!(it, ["a", "b"]);
    }

    fn gz(data: &[u8]) -> Vec<u8> {
        let mut e = GzEncoder::new(Vec::new(), Compression::default());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    #[test]
    fn reads_plain_gzip_and_multi_member() {
        let mut two = gz(b"one\n");
        two.extend(gz(b"two\n"));
        // NUL padding between and after members, as Python's gzip skips it.
        let mut padded = gz(b"one\n");
        padded.extend([0u8; 16]);
        padded.extend(gz(b""));
        padded.extend(gz(b"two\n"));
        padded.extend([0u8; 12]);
        for (input, want) in [
            (b"plain\n".to_vec(), "plain\n"),
            (gz(b"zipped\n"), "zipped\n"),
            (two, "one\ntwo\n"),
            (padded, "one\ntwo\n"),
            (vec![0x1f], "\u{1f}"),
        ] {
            let mut s = String::new();
            reader(io::Cursor::new(input))
                .unwrap()
                .read_to_string(&mut s)
                .unwrap();
            assert_eq!(s, want);
        }
        // Anything else after a member is an error, as in Python.
        let mut junk = gz(b"one\n");
        junk.extend(b"\0\0junk");
        let mut s = String::new();
        let mut r = reader(io::Cursor::new(junk)).unwrap();
        assert!(r.read_to_string(&mut s).is_err());

        // Reusing GzDecoder via reset must still verify CRC-32 and ISIZE on
        // subsequent members (unlike raw deflate reuse).
        let first = gz(b"first-member\n");
        let second = gz(b"second-member\n");
        let mut bad_crc = first.clone();
        let mut second_bad_crc = second.clone();
        let len = second_bad_crc.len();
        second_bad_crc[len - 6] ^= 0xff;
        bad_crc.extend(second_bad_crc);
        let mut out = String::new();
        assert!(
            reader(io::Cursor::new(bad_crc))
                .unwrap()
                .read_to_string(&mut out)
                .is_err(),
            "corrupted CRC-32 in second member must fail"
        );

        let mut bad_isize = first;
        let mut second_bad_isize = second;
        let len = second_bad_isize.len();
        second_bad_isize[len - 1] ^= 0x01;
        bad_isize.extend(second_bad_isize);
        let mut out = String::new();
        assert!(
            reader(io::Cursor::new(bad_isize))
                .unwrap()
                .read_to_string(&mut out)
                .is_err(),
            "corrupted ISIZE in second member must fail"
        );
    }

    #[test]
    fn atomic_commit_rejects_prior_write_and_flush_errors() {
        let dir = scratch::new_dir("og-io-failure");
        let target = dir.join("out");
        fs::write(&target, b"old").unwrap();
        for capacity in [0, 64] {
            let mut f = AtomicFile::create(&target).unwrap();
            f.write_all(b"prefix").unwrap();
            f.flush().unwrap();

            // Force a direct write or a buffered flush to fail, then restore
            // the working handle so commit alone would succeed.
            let read_only = File::open(&target).unwrap();
            let working = f.out.replace(BufWriter::with_capacity(capacity, read_only));
            let error = if capacity == 0 {
                f.write_all(b"suffix").unwrap_err()
            } else {
                f.write_all(b"suffix").unwrap();
                f.flush().unwrap_err()
            };
            f.out = working;

            assert_eq!(f.commit().unwrap_err().kind(), error.kind());
            assert_eq!(fs::read(&target).unwrap(), b"old");
            assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn atomic_write() {
        let dir = scratch::new_dir("og-io-test");
        let target = dir.join("out.tsv");
        fs::write(&target, "old").unwrap();
        {
            let mut f = AtomicFile::create(&target).unwrap();
            f.write_all(b"half").unwrap();
        }
        assert_eq!(fs::read_to_string(&target).unwrap(), "old");
        let mut f = AtomicFile::create(&target).unwrap();
        f.write_all(b"new").unwrap();
        f.commit().unwrap();
        assert_eq!(fs::read_to_string(&target).unwrap(), "new");
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
        // A rename that fails (the target is a directory that is not empty)
        // leaves no temporary file behind.
        let busy = dir.join("busy");
        fs::create_dir_all(busy.join("x")).unwrap();
        let mut f = AtomicFile::create(&busy).unwrap();
        f.write_all(b"data").unwrap();
        assert!(f.commit().is_err());
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 2);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn tmp_name_truncates_multibyte_utf8_on_char_boundary() {
        use std::os::unix::ffi::OsStrExt;

        let name = format!("{}.tsv", "中".repeat(80));
        assert_eq!(name.len(), 244);
        for suffix in [
            ".tmp-1234-0123456789abcdef-0",
            ".tmp-12345-0123456789abcdef-0",
            ".tmp-123456-0123456789abcdef-0",
        ] {
            let tmp = tmp_name(std::ffi::OsStr::new(&name), suffix);
            assert!(
                tmp.as_bytes().len() <= NAME_MAX,
                "tmp name too long ({} > {NAME_MAX}) for suffix {suffix}",
                tmp.as_bytes().len()
            );
            let s = tmp
                .to_str()
                .expect("truncated tmp name must remain valid UTF-8");
            assert!(s.starts_with('.'));
            assert!(s.ends_with(suffix));
        }
    }
}

#[cfg(all(test, unix))]
mod owner_tests {
    use super::parse_owner;

    #[test]
    fn nxf_owner_is_two_numbers() {
        assert_eq!(parse_owner("1001:118"), Some((1001, 118)));
        assert_eq!(parse_owner("0:0"), Some((0, 0)));
        assert_eq!(parse_owner("4294967295:1"), Some((u32::MAX, 1)));
    }

    #[test]
    fn anything_else_names_no_owner() {
        for value in [
            "",
            ":",
            "1001",
            "1001:",
            ":118",
            "1001:118:1",
            "alice:users",
            " 1001:118",
            "1001:118 ",
            "+1001:118",
            "-1:118",
            "4294967296:1",
            "1001;118",
        ] {
            assert_eq!(parse_owner(value), None, "{value:?}");
        }
    }
}

#[cfg(test)]
mod bounded_line_tests {
    use super::*;

    #[test]
    fn all_endings_and_buffer_edges() {
        for bytes in [
            b"a\nb\n".as_slice(),
            b"a\r\nb\r\n",
            b"a\rb\r",
            b"a\r\nb\rc\nd",
            b"tail",
            b"",
        ] {
            for capacity in 1..=8 {
                let mut input = Lines::new(
                    BufReader::with_capacity(capacity, io::Cursor::new(bytes)),
                    Utf8::Strict,
                );
                let mut got = Vec::new();
                let mut line = String::new();
                while input.read_line(&mut line).unwrap() {
                    got.push(line.clone());
                }
                let normalized = String::from_utf8(bytes.to_vec())
                    .unwrap()
                    .replace("\r\n", "\n")
                    .replace('\r', "\n");
                let want: Vec<_> = normalized.split_inclusive('\n').collect();
                assert_eq!(got, want, "capacity {capacity}: {bytes:?}");
            }
        }
    }

    #[test]
    fn cr_only_storage_is_bounded_by_one_line() {
        let input = b"a,b\r".repeat(1 << 18);
        let mut input = Lines::new(
            BufReader::with_capacity(64, io::Cursor::new(input)),
            Utf8::Strict,
        );
        let mut line = String::new();
        for _ in 0..1 << 18 {
            assert!(input.read_line(&mut line).unwrap());
            assert_eq!(line, "a,b\n");
            assert!(
                input.raw.capacity() <= 64,
                "buffer grew to {} bytes",
                input.raw.capacity()
            );
        }
        assert!(!input.read_line(&mut line).unwrap());
    }

    #[cfg(unix)]
    #[test]
    fn write_executable_script_preserves_bytes_and_mode() {
        use std::os::unix::fs::PermissionsExt;

        let dir = std::env::temp_dir().join(format!("og-io-script-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let script = dir.join("sub dir").join("run.sh");
        let body = "#!/bin/sh\nprintf '%s\\n' \"-n\" \"%s\" \"$(dirname \"$0\")\"\n";
        write_executable_script(&script, body, 0o700).unwrap();
        assert_eq!(fs::read_to_string(&script).unwrap(), body);
        assert_eq!(
            fs::metadata(&script).unwrap().permissions().mode() & 0o777,
            0o700
        );
        let out = std::process::Command::new(&script).output().unwrap();
        assert!(out.status.success(), "{out:?}");
        assert_eq!(
            String::from_utf8(out.stdout).unwrap(),
            format!("-n\n%s\n{}\n", script.parent().unwrap().display())
        );
        // Overwriting an existing script replaces its contents and mode.
        write_executable_script(&script, "#!/bin/sh\necho replaced\n", 0o755).unwrap();
        assert_eq!(
            fs::metadata(&script).unwrap().permissions().mode() & 0o777,
            0o755
        );
        let out = std::process::Command::new(&script).output().unwrap();
        assert!(out.status.success(), "{out:?}");
        assert_eq!(out.stdout, b"replaced\n");
        fs::remove_dir_all(&dir).unwrap();
    }
}
