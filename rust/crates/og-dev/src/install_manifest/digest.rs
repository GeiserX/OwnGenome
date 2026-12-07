//! The content digests of `og dev install-manifest`: a file's sha256, and
//! per-format digests that ignore what a rebuild may change (gzip and BGZF
//! framing, VCF dates, Jellyfish headers, index layouts).

use super::logs::locityper_log_digest;
use super::{BGZF_MAX, HEADER_MAX, INDEX_MAX, SMALL, io_err, shown};
use flate2::bufread::GzDecoder;
use flate2::read::MultiGzDecoder;
use regex::Regex;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashSet};
use std::fmt::Write as _;
use std::fs;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::os::unix::ffi::OsStrExt;
use std::path::Path;
use std::sync::LazyLock;

fn hex(h: Sha256) -> String {
    h.finalize()
        .iter()
        .fold(String::with_capacity(64), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        })
}

pub(crate) fn sha_of(bytes: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(bytes);
    hex(h)
}

/// A full install is hundreds of GB: keep each file out of the page cache
/// once read, so a manifest taken on a busy machine does not push its
/// work into swap.
fn drop_cache(f: &fs::File) {
    #[cfg(target_os = "linux")]
    let _ = rustix::fs::fadvise(f, 0, None, rustix::fs::Advice::DontNeed);
    #[cfg(not(target_os = "linux"))]
    let _ = f;
}

/// Whether two observations of a file are the same file with the same size
/// and modification time.
fn same_file(a: &fs::Metadata, b: &fs::Metadata) -> bool {
    use std::os::unix::fs::MetadataExt;
    a.dev() == b.dev()
        && a.ino() == b.ino()
        && a.len() == b.len()
        && a.mtime() == b.mtime()
        && a.mtime_nsec() == b.mtime_nsec()
}

/// The sha256 of a file and its `digests` column. `meta` is what the walk
/// saw: a file that is not that file, or changes while it is read, is an
/// error, as its row would describe neither version.
pub(super) fn digest_file(
    path: &Path,
    meta: &fs::Metadata,
    locityper_log: bool,
) -> Result<(String, String), String> {
    let e = io_err(path);
    let len = meta.len();
    let mut f = fs::File::open(path).map_err(&e)?;
    let changed = || format!("{}: the file changed while it was read", shown(path));
    if !same_file(meta, &f.metadata().map_err(&e)?) {
        return Err(changed());
    }
    let read;
    let mut head = [0u8; 64];
    let n = read_full(&mut f, &mut head).map_err(&e)?;
    let head = &head[..n];
    f.seek(SeekFrom::Start(0)).map_err(&e)?;
    let gz = head.starts_with(&[0x1f, 0x8b]);
    let name = path.file_name().map(|n| n.as_bytes()).unwrap_or_default();
    let mut digests: Vec<(&str, String)> = Vec::new();
    let sha;
    if len <= SMALL {
        let buf = read_capped(&f, len).map_err(&e)?;
        read = buf.len() as u64;
        sha = sha_of(&buf);
        if locityper_log {
            if let Ok(log) = std::str::from_utf8(&buf) {
                digests.push(("locityper-log", locityper_log_digest(log)));
            }
        } else if gz {
            let mut hr = Hashing {
                inner: &buf[..],
                h: Sha256::new(),
                n: 0,
                walk: BgzfWalk::default(),
            };
            let d = gzip_stream_digests(Members::new(&mut hr));
            std::io::copy(&mut hr, &mut std::io::sink()).map_err(&e)?;
            digests.extend(with_container(hr.walk.kind(), d));
        } else if buf.starts_with(b"##fileformat=VCF") {
            let d = vcf_digest(&buf[..]).map_err(&e)?;
            digests.push(("vcf", format!("plain:{d}")));
        } else if let Some(d) = numeric_digest(&buf) {
            digests.push(("numeric", d));
        }
        if let Some(d) = jellyfish_digest(&buf[..]).map_err(&e)? {
            digests.push(("jellyfish", d));
        }
    } else {
        let (s, d, n) = stream_digests(BufReader::with_capacity(1 << 20, (&f).take(len + 1)), head)
            .map_err(&e)?;
        sha = s;
        read = n;
        digests.extend(d);
    }
    // An index is parsed from the same open file, so a file put in its
    // place meanwhile cannot lend it its digest; the check after it covers
    // both reads.
    if name.ends_with(b".tbi") || name.ends_with(b".csi") {
        digests.push(("index", index_digest(path, &f)));
    }
    if read != len || !same_file(meta, &f.metadata().map_err(&e)?) {
        return Err(changed());
    }
    drop_cache(&f);
    let col = if digests.is_empty() {
        "-".to_owned()
    } else {
        digests
            .iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    Ok((sha, col))
}

/// A file of `len` bytes read whole, but never more than `len + 1` bytes:
/// one byte more shows the file grew, at once, and memory stays at its
/// size whatever a writer appends meanwhile.
fn read_capped(r: impl Read, len: u64) -> std::io::Result<Vec<u8>> {
    let mut buf = Vec::with_capacity(len as usize + 1);
    r.take(len + 1).read_to_end(&mut buf)?;
    Ok(buf)
}

fn read_full(f: &mut impl Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

/// A reader that hashes every byte it hands on, so the one read a decoder
/// makes of a file also gives the file's sha256 and its container.
struct Hashing<R> {
    inner: R,
    h: Sha256,
    /// Bytes read.
    n: u64,
    walk: BgzfWalk,
}

impl<R: Read> Read for Hashing<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let k = self.inner.read(buf)?;
        self.h.update(&buf[..k]);
        self.n += k as u64;
        self.walk.update(&buf[..k]);
        Ok(k)
    }
}

/// The BSIZE of a BGZF block header, by htslib's own check (gzip, deflate,
/// FEXTRA, XLEN 6 and the BC subfield of length 2), or None.
fn bgzf_bsize(h: &[u8]) -> Option<u64> {
    (h.len() >= 18
        && h[..3] == [0x1f, 0x8b, 8]
        && h[3] & 4 != 0
        && h[10..12] == [6, 0]
        && h[12..14] == *b"BC"
        && h[14..16] == [2, 0])
    .then(|| u64::from(u16::from_le_bytes([h[16], h[17]])))
}

/// Whether a gzip file is BGZF, from its raw bytes in chunks of any size
/// and the member ends the decoder reports: every member a BGZF block,
/// each one starting where the one before ends (BSIZE + 1 bytes on), each
/// member ending where its block header says, and the last one ending the
/// file.
#[derive(Default)]
struct BgzfWalk {
    /// Bytes seen.
    pos: u64,
    /// Where the next block starts.
    next: u64,
    /// The header of the block at `next`, while it comes in.
    head: Vec<u8>,
    /// Block ends the headers declared that no member has reached yet.
    ends: std::collections::VecDeque<u64>,
    broken: bool,
}

impl BgzfWalk {
    fn update(&mut self, mut data: &[u8]) {
        while !data.is_empty() && !self.broken {
            if self.pos < self.next {
                let k =
                    usize::try_from(self.next - self.pos).map_or(data.len(), |g| g.min(data.len()));
                self.pos += k as u64;
                data = &data[k..];
                continue;
            }
            let k = (18 - self.head.len()).min(data.len());
            self.head.extend_from_slice(&data[..k]);
            self.pos += k as u64;
            data = &data[k..];
            if self.head.len() == 18 {
                match bgzf_bsize(&self.head) {
                    // A block holds its 18-byte header and 8-byte trailer.
                    Some(b) if b + 1 >= 26 => {
                        self.next += b + 1;
                        self.ends.push_back(self.next);
                    }
                    _ => self.broken = true,
                }
                self.head.clear();
            }
        }
    }

    /// The decoder read a whole member of `decoded` bytes, ending at raw
    /// offset `at`. The walk has always read that member's header by then.
    /// A BGZF block decodes to at most 64 KiB.
    fn member_end(&mut self, at: u64, decoded: u64) {
        if self.ends.pop_front() != Some(at) || decoded > BGZF_MAX {
            self.broken = true;
        }
    }

    fn kind(&self) -> &'static str {
        if !self.broken
            && self.head.is_empty()
            && self.ends.is_empty()
            && self.next > 0
            && self.pos == self.next
        {
            "bgzf"
        } else {
            "gzip"
        }
    }
}

/// The digests of a gzip file with its container in front, `bad` as it is.
fn with_container(kind: &str, digests: Vec<(&'static str, String)>) -> Vec<(&'static str, String)> {
    digests
        .into_iter()
        .map(|(k, v)| (k, if v == "bad" { v } else { format!("{kind}:{v}") }))
        .collect()
}

/// A file's digests: each compare mode's kind and value.
type Digests = Vec<(&'static str, String)>;

/// The sha256, the mode digests and the length of a large file, from one
/// read of `r`: a full install is hundreds of GB, and a second read doubles
/// the time.
fn stream_digests(r: impl Read, head: &[u8]) -> std::io::Result<(String, Digests, u64)> {
    let mut hr = Hashing {
        inner: r,
        h: Sha256::new(),
        n: 0,
        walk: BgzfWalk::default(),
    };
    let mut digests = Vec::new();
    let gz = head.starts_with(&[0x1f, 0x8b]);
    if gz {
        digests.extend(gzip_stream_digests(Members::new(&mut hr)));
    } else if head.starts_with(b"##fileformat=VCF") {
        digests.push(("vcf", format!("plain:{}", vcf_digest(&mut hr)?)));
    } else if is_jellyfish(head)
        && let Some(d) = jellyfish_digest(BufReader::with_capacity(1 << 20, &mut hr))?
    {
        digests.push(("jellyfish", d));
    }
    // Whatever a decoder left (bytes after the gzip stream, the end of a
    // file it stopped reading) still counts in the sha256.
    std::io::copy(&mut hr, &mut std::io::sink())?;
    if gz {
        digests = with_container(hr.walk.kind(), digests);
    }
    Ok((hex(hr.h), digests, hr.n))
}

/// The members of a gzip stream decoded one after another, as
/// `MultiGzDecoder` reads them, telling the BGZF walk where each one ends.
struct Members<'a, R: Read> {
    dec: Option<GzDecoder<BufReader<&'a mut Hashing<R>>>>,
    /// Bytes the current member decoded to so far.
    decoded: u64,
}

impl<'a, R: Read> Members<'a, R> {
    fn new(hr: &'a mut Hashing<R>) -> Self {
        Members {
            dec: Some(GzDecoder::new(BufReader::with_capacity(1 << 20, hr))),
            decoded: 0,
        }
    }
}

impl<R: Read> Read for Members<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        while let Some(dec) = self.dec.as_mut() {
            let k = dec.read(buf)?;
            if k > 0 || buf.is_empty() {
                self.decoded += k as u64;
                return Ok(k);
            }
            // The member and its trailer are read: what the buffer still
            // holds comes after it. A broken walk stopped counting, and the
            // file is plain gzip whatever follows.
            let mut b = self.dec.take().expect("a decoder").into_inner();
            if !b.get_ref().walk.broken {
                let at = b.get_ref().walk.pos - b.buffer().len() as u64;
                b.get_mut().walk.member_end(at, self.decoded);
            }
            self.decoded = 0;
            if !b.fill_buf()?.is_empty() {
                self.dec = Some(GzDecoder::new(b));
            }
        }
        Ok(0)
    }
}

/// The gzip and, for a VCF, the vcf digest of a gzip file, in one
/// streaming pass over its content in 1 MiB chunks.
fn gzip_stream_digests(mut r: impl Read) -> Vec<(&'static str, String)> {
    let mut raw = Sha256::new();
    let mut vcf: Option<VcfHasher> = None;
    let mut buf = vec![0u8; 1 << 20];
    let mut first = true;
    loop {
        let k = match read_full(&mut r, &mut buf) {
            Ok(0) => break,
            Ok(k) => k,
            Err(_) => return vec![("gzip", "bad".into())],
        };
        let chunk = &buf[..k];
        if first {
            first = false;
            if chunk.starts_with(b"##fileformat=VCF") {
                vcf = Some(VcfHasher::default());
            }
        }
        raw.update(chunk);
        if let Some(v) = vcf.as_mut() {
            v.update(chunk);
        }
    }
    let mut d = vec![("gzip", hex(raw))];
    if let Some(v) = vcf {
        d.push(("vcf", v.finish()));
    }
    d
}

static BCFTOOLS_DATE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^(##bcftools_\w+Command=.*; Date=).*$").expect("a valid pattern")
});

/// One VCF header line with its volatile part masked.
fn vcf_mask(line: &[u8]) -> std::borrow::Cow<'_, [u8]> {
    if line.starts_with(b"##fileDate=") {
        return std::borrow::Cow::Borrowed(b"##fileDate=<masked>\n");
    }
    if line.starts_with(b"##bcftools_") {
        let s = String::from_utf8_lossy(line);
        let t = s.trim_end_matches(['\n', '\r']);
        if let Some(c) = BCFTOOLS_DATE.captures(t) {
            return std::borrow::Cow::Owned(format!("{}<masked>\n", &c[1]).into_bytes());
        }
    }
    std::borrow::Cow::Borrowed(line)
}

/// The vcf digest, fed in chunks of any size. Each `##` header line is
/// held until its end and hashed masked; one longer than `HEADER_MAX`, its
/// newline included, is hashed unmasked, however the chunks fall. From the
/// first line that does not start with `##`, the bytes are hashed as they
/// come.
#[derive(Default)]
struct VcfHasher {
    h: Sha256,
    body: bool,
    line: Vec<u8>,
    /// The line being read passed `HEADER_MAX`: its rest is hashed as it is.
    long: bool,
}

impl VcfHasher {
    fn update(&mut self, mut data: &[u8]) {
        while !data.is_empty() {
            if self.body {
                self.h.update(data);
                return;
            }
            let end = data.iter().position(|&b| b == b'\n').map(|i| i + 1);
            let (part, rest) = data.split_at(end.unwrap_or(data.len()));
            data = rest;
            if self.long {
                self.h.update(part);
            } else {
                self.line.extend_from_slice(part);
                // Past the cap the line is hashed as it is, whether or not
                // this chunk also holds its newline.
                if self.line.len() > HEADER_MAX {
                    self.body = !self.line.starts_with(b"##");
                    self.h.update(&self.line);
                    self.line.clear();
                    self.long = true;
                }
            }
            if end.is_some() {
                if !self.long {
                    self.end_line();
                }
                self.long = false;
            }
        }
    }

    fn end_line(&mut self) {
        if self.line.starts_with(b"##") {
            self.h.update(vcf_mask(&self.line));
        } else {
            self.body = true;
            self.h.update(&self.line);
        }
        self.line.clear();
    }

    fn finish(mut self) -> String {
        if !self.line.is_empty() {
            self.end_line();
        }
        hex(self.h)
    }
}

fn vcf_digest(mut r: impl Read) -> std::io::Result<String> {
    let mut v = VcfHasher::default();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let k = r.read(&mut buf)?;
        if k == 0 {
            break;
        }
        v.update(&buf[..k]);
    }
    Ok(v.finish())
}

fn is_jellyfish(head: &[u8]) -> bool {
    head.len() > 10 && head[..9].iter().all(u8::is_ascii_digit) && head[9] == b'{'
}

static JF_VOLATILE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r#""(hostname|pwd|time)"\s*:\s*"(?:[^"\\]|\\.)*""#).expect("a valid pattern")
});

/// Streams an over-`HEADER_MAX` Jellyfish header span into a JSON validator
/// while hashing every raw byte read into `h`, stopping JSON input at the
/// first NUL padding byte and checking that only NULs follow up to the
/// declared span length.
struct JfRawHeader<'a, R> {
    inner: R,
    h: &'a mut Sha256,
    rem: usize,
    first: Option<u8>,
    in_pad: bool,
    bad_pad: bool,
    utf8_tail: [u8; 4],
    utf8_len: usize,
}

impl<R: Read> JfRawHeader<'_, R> {
    fn check_utf8(&mut self, mut bytes: &[u8]) {
        if self.bad_pad || bytes.is_empty() {
            return;
        }
        if self.utf8_len > 0 {
            while self.utf8_len < 4 && !bytes.is_empty() {
                self.utf8_tail[self.utf8_len] = bytes[0];
                self.utf8_len += 1;
                bytes = &bytes[1..];
                match std::str::from_utf8(&self.utf8_tail[..self.utf8_len]) {
                    Ok(_) => {
                        self.utf8_len = 0;
                        break;
                    }
                    Err(e) if e.error_len().is_none() => {}
                    Err(_) => {
                        self.bad_pad = true;
                        return;
                    }
                }
            }
            if self.utf8_len > 0 {
                if self.utf8_len == 4 {
                    self.bad_pad = true;
                }
                return;
            }
        }
        match std::str::from_utf8(bytes) {
            Ok(_) => {}
            Err(e) if e.error_len().is_none() => {
                let tail = &bytes[e.valid_up_to()..];
                self.utf8_tail[..tail.len()].copy_from_slice(tail);
                self.utf8_len = tail.len();
            }
            Err(_) => self.bad_pad = true,
        }
    }

    fn finish(mut self) -> std::io::Result<bool> {
        if self.bad_pad || self.utf8_len != 0 {
            return Ok(false);
        }
        let mut buf = [0u8; 64 << 10];
        while self.rem > 0 {
            let want = buf.len().min(self.rem);
            let k = self.inner.read(&mut buf[..want])?;
            if k == 0 {
                return Ok(false);
            }
            self.h.update(&buf[..k]);
            self.rem -= k;
            if buf[..k].iter().any(|&b| b != 0) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl<R: Read> Read for JfRawHeader<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if buf.is_empty() || self.in_pad {
            return Ok(0);
        }
        if let Some(b) = self.first.take() {
            buf[0] = b;
            return Ok(1);
        }
        if self.rem == 0 {
            return Ok(0);
        }
        let want = buf.len().min(self.rem);
        let k = self.inner.read(&mut buf[..want])?;
        if k == 0 {
            return Ok(0);
        }
        self.h.update(&buf[..k]);
        self.rem -= k;
        if let Some(nul) = buf[..k].iter().position(|&b| b == 0) {
            self.in_pad = true;
            self.check_utf8(&buf[..nul]);
            if buf[nul..k].iter().any(|&b| b != 0) {
                self.bad_pad = true;
            }
            return Ok(nul);
        }
        self.check_utf8(&buf[..k]);
        Ok(k)
    }
}

/// The digest of a jellyfish file: for a header up to `HEADER_MAX`, its JSON
/// header with the host, folder and time masked, then its counts; for a
/// header over `HEADER_MAX`, the header is still validated as JSON in bounded
/// memory and hashed unmasked (byte for byte) with the counts. Returns None
/// when the file is not a valid jellyfish file. Jellyfish 2 pads the header
/// with NUL bytes to its `alignment` inside the 9-digit length, so the counts
/// start right after that length and the NULs are not hashed in masked mode:
/// a longer host name needs fewer of them.
fn jellyfish_digest(mut r: impl Read) -> std::io::Result<Option<String>> {
    let mut len = [0u8; 10];
    if read_full(&mut r, &mut len)? < 10 || !is_jellyfish(&[&len[..], b"x"].concat()) {
        return Ok(None);
    }
    let n: usize = std::str::from_utf8(&len[..9])
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(0);
    if n == 0 {
        return Ok(None);
    }
    let mut h = Sha256::new();
    if n > HEADER_MAX {
        h.update(b"raw\n");
        h.update(len);
        let mut hdr = JfRawHeader {
            inner: &mut r,
            h: &mut h,
            rem: n - 1,
            first: Some(len[9]),
            in_pad: false,
            bad_pad: false,
            utf8_tail: [0; 4],
            utf8_len: 0,
        };
        let valid_json = {
            let mut br = BufReader::with_capacity(64 << 10, &mut hdr);
            serde_json::from_reader::<_, serde::de::IgnoredAny>(&mut br).is_ok()
        };
        if !valid_json || !hdr.finish()? {
            return Ok(None);
        }
    } else {
        let mut json = vec![0u8; n];
        json[0] = len[9];
        if read_full(&mut r, &mut json[1..])? != n - 1 {
            return Ok(None);
        }
        json.truncate(json.iter().rposition(|&b| b != 0).map_or(0, |i| i + 1));
        let Ok(json) = std::str::from_utf8(&json) else {
            return Ok(None);
        };
        if serde_json::from_str::<serde::de::IgnoredAny>(json).is_err() {
            return Ok(None);
        }
        let header = JF_VOLATILE.replace_all(json, r#""$1":"<masked>""#);
        h.update(format!("{}\n", header.len()));
        h.update(header.as_bytes());
    }
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let k = r.read(&mut buf)?;
        if k == 0 {
            break;
        }
        h.update(&buf[..k]);
    }
    Ok(Some(hex(h)))
}

/// The numeric digest of a small text file with a decimal number in it.
fn numeric_digest(buf: &[u8]) -> Option<String> {
    let text = std::str::from_utf8(buf).ok()?;
    if text.contains('\0') {
        return None;
    }
    let mut out = String::with_capacity(text.len());
    let mut any = false;
    for line in text.lines() {
        let mut first = true;
        for w in line.split_whitespace() {
            if !first {
                out.push(' ');
            }
            first = false;
            let decimal = w.contains(['.', 'e', 'E']) && w.bytes().any(|b| b.is_ascii_digit());
            match w.parse::<f64>() {
                Ok(v) if decimal && v.is_finite() => {
                    any = true;
                    let v = if v == 0.0 { 0.0 } else { v };
                    let _ = write!(out, "{v:.3e}");
                }
                _ => out.push_str(w),
            }
        }
        out.push('\n');
    }
    any.then(|| sha_of(out.as_bytes()))
}

/// The `index` digest of a .tbi or .csi: its header and names, or
/// `invalid` when it does not fit the data file beside it.
fn index_digest(path: &Path, f: &fs::File) -> String {
    match read_index(path, f) {
        Ok(Some(d)) => d,
        _ => "invalid".into(),
    }
}

struct Cursor<'a>(&'a [u8]);

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let s: &'a [u8] = self.0;
        if s.len() < n {
            return None;
        }
        let (a, b) = s.split_at(n);
        self.0 = b;
        Some(a)
    }
    fn i32(&mut self) -> Option<i32> {
        Some(i32::from_le_bytes(self.take(4)?.try_into().ok()?))
    }
    fn u64(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }
    fn count(&mut self) -> Option<usize> {
        usize::try_from(self.i32()?).ok()
    }
}

/// The index digest of the open index file `f` at `path`, read from its
/// start; the data file is `path` less `.tbi` or `.csi`.
fn read_index(path: &Path, mut f: &fs::File) -> std::io::Result<Option<String>> {
    let s = path.as_os_str().as_bytes();
    let data = Path::new(std::ffi::OsStr::from_bytes(&s[..s.len() - 4]));
    if f.metadata()?.len() > INDEX_MAX {
        return Ok(None);
    }
    f.seek(SeekFrom::Start(0))?;
    let mut plain = Vec::new();
    MultiGzDecoder::new(BufReader::new(f))
        .take(INDEX_MAX + 1)
        .read_to_end(&mut plain)?;
    if plain.len() as u64 > INDEX_MAX {
        return Ok(None);
    }
    let mut c = Cursor(&plain);
    let mut h = Sha256::new();
    // Chunk starts and ends, and the lookup offsets (CSI lower offsets,
    // TBI linear offsets) where a reader starts to look for records.
    let mut offsets = Vec::new();
    let mut lookups = Vec::new();
    let Some(magic) = c.take(4) else {
        return Ok(None);
    };
    h.update(magic);
    let csi = match magic {
        b"TBI\x01" => false,
        b"CSI\x01" => true,
        _ => return Ok(None),
    };
    let n_ref;
    // htslib's pseudo-bin: its two "chunks" hold offsets and record counts.
    let mut meta_bin = 37450u32;
    if csi {
        let (Some(shift), Some(depth), Some(l_aux)) = (c.take(4), c.take(4), c.count()) else {
            return Ok(None);
        };
        h.update(shift);
        h.update(depth);
        let shift = i64::from(i32::from_le_bytes(shift.try_into().unwrap_or_default()));
        let depth = i64::from(i32::from_le_bytes(depth.try_into().unwrap_or_default()));
        // hts_bin_maxpos shifts a signed 64-bit 1; keep the result positive:
        // https://github.com/samtools/htslib/blob/1.22/htslib/hts.h#L1547-L1551
        // Upstream idx_read rejects depth > 9:
        // https://github.com/samtools/htslib/blob/eb1e527c34/hts.c#L3107-L3117
        // Pinned htslib 1.19 and 1.22 tools still write depth 10 for -m 1..3
        // (tabix and bcftools 1.16..1.25 read it cleanly), whereas depth > 10
        // overflows 1 << (3 * l) in reg2bins_narrow:
        // https://github.com/samtools/htslib/blob/1.25/hts.c#L3252-L3256
        // causing downstream tabix/bcftools to hang (depth 11) or return no
        // records (depths 12..=20).
        let max_shift = i64::from(i64::BITS - 2);
        if shift < 0 || !(0..=10).contains(&depth) || shift + 3 * depth > max_shift {
            return Ok(None);
        }
        // hts_idx_init computes n_bins with a signed 32-bit shift:
        // https://github.com/samtools/htslib/blob/1.19/hts.c#L2298-L2306
        // On x86-64 and arm64 the 5-bit shift mask gives n_bins = 0 at depth 10,
        // so META_BIN(idx) = n_bins + 1 = 1.
        meta_bin = if depth == 10 {
            1
        } else {
            (((1u32 << (3 * depth + 3)) - 1) / 7) + 1
        };
        let Some(aux) = c.take(l_aux) else {
            return Ok(None);
        };
        h.update(aux);
        let Some(n) = c.count() else { return Ok(None) };
        n_ref = n;
    } else {
        let Some(n) = c.count() else { return Ok(None) };
        n_ref = n;
        let Some(fields) = c.take(24) else {
            return Ok(None);
        };
        h.update(fields);
        let Some(l_nm) = c.count() else {
            return Ok(None);
        };
        let Some(names) = c.take(l_nm) else {
            return Ok(None);
        };
        h.update(names);
    }
    h.update((n_ref as u64).to_le_bytes());
    for _ in 0..n_ref {
        let Some(n_bin) = c.count() else {
            return Ok(None);
        };
        // The pseudo-bin's record counts (mapped, unmapped), when present.
        let mut counts: Option<(u64, u64)> = None;
        // htslib refuses duplicate bin numbers within a reference:
        // https://github.com/samtools/htslib/blob/1.25/hts.c#L3045-L3047
        let mut seen_bins = HashSet::new();
        for _ in 0..n_bin {
            let Some(bin) = c
                .take(4)
                .map(|b| u32::from_le_bytes(b.try_into().unwrap_or_default()))
            else {
                return Ok(None);
            };
            if !seen_bins.insert(bin) {
                return Ok(None);
            }
            if csi {
                let Some(lower) = c.u64() else {
                    return Ok(None);
                };
                if bin != meta_bin {
                    lookups.push(lower);
                }
            }
            let Some(n_chunk) = c.count() else {
                return Ok(None);
            };
            if bin == meta_bin {
                // hts_idx_finish writes exactly two chunks to META_BIN:
                // chunk 0 holds (off_beg, off_end) and chunk 1 holds
                // (n_mapped, n_unmapped):
                // https://github.com/samtools/htslib/blob/1.25/hts.c#L2620-L2624
                if n_chunk != 2 {
                    return Ok(None);
                }
                let (Some(b0), Some(e0), Some(mapped), Some(unmapped)) =
                    (c.u64(), c.u64(), c.u64(), c.u64())
                else {
                    return Ok(None);
                };
                if b0 > e0 {
                    return Ok(None);
                }
                offsets.extend([b0, e0]);
                counts = Some((mapped, unmapped));
                continue;
            }
            for _ in 0..n_chunk {
                let (Some(b), Some(e)) = (c.u64(), c.u64()) else {
                    return Ok(None);
                };
                if b > e {
                    return Ok(None);
                }
                offsets.extend([b, e]);
            }
        }
        match counts {
            Some((mapped, unmapped)) => {
                h.update([1]);
                h.update(mapped.to_le_bytes());
                h.update(unmapped.to_le_bytes());
            }
            None => h.update([0]),
        }
        if !csi {
            let Some(n_intv) = c.count() else {
                return Ok(None);
            };
            // How many 16 kb windows the linear index spans: where the
            // last record ends, whatever the offsets.
            h.update((n_intv as u64).to_le_bytes());
            let Some(linear) = n_intv.checked_mul(8).and_then(|n| c.take(n)) else {
                return Ok(None);
            };
            lookups.extend(
                linear
                    .chunks_exact(8)
                    .map(|b| u64::from_le_bytes(b.try_into().expect("an eight-byte offset"))),
            );
        }
    }
    // The records with no position, which htslib writes after the last
    // sequence: the count, or nothing, and no other bytes.
    match c.0.len() {
        0 => h.update([0]),
        8 => {
            h.update([1]);
            h.update(c.0);
        }
        _ => return Ok(None),
    }
    // Valid for the data file: a regular file, not a link (the manifest
    // compares a link's text, never its target's bytes, and a FIFO would
    // block the read). Every chunk offset points into a BGZF block or to
    // byte 0 at the end of the file. Every lookup offset but htslib's 0
    // has data at or after it, including across empty blocks.
    if !fs::symlink_metadata(data).is_ok_and(|m| m.is_file()) {
        return Ok(None);
    }
    let Ok(d) = fs::File::open(data) else {
        return Ok(None);
    };
    let size = d.metadata()?.len();
    // Each block once, with the furthest offset into it, in file order.
    let mut blocks: BTreeMap<u64, u64> = BTreeMap::new();
    for v in offsets {
        let at = v >> 16;
        let within = v & 0xffff;
        if at > size || (at == size && within != 0) {
            return Ok(None);
        }
        let w = blocks.entry(at).or_default();
        *w = (*w).max(within);
    }
    for (&at, &within) in &blocks {
        if !in_block(&d, size, at, within)? {
            return Ok(None);
        }
    }
    let mut starts: BTreeMap<u64, u64> = BTreeMap::new();
    for v in lookups.into_iter().filter(|&v| v != 0) {
        let w = starts.entry(v >> 16).or_default();
        *w = (*w).max(v & 0xffff);
    }
    let mut checked = HashSet::new();
    for (&at, &within) in &starts {
        let Some((len, mut next)) = bgzf_block(&d, size, at)? else {
            return Ok(None);
        };
        if within > len {
            return Ok(None);
        }
        if within == len {
            // Joined bgzip members can put several empty blocks here.
            // Reuse the walk when other lookups start in the same run.
            while checked.insert(next) {
                let Some((len, after)) = bgzf_block(&d, size, next)? else {
                    return Ok(None);
                };
                if len > 0 {
                    break;
                }
                next = after;
            }
        }
    }
    drop_cache(&d);
    Ok(Some(hex(h)))
}

/// Whether offset `within` of the BGZF block at file offset `at` exists:
/// up to the block's decoded length (its end counts), or 0 at the end of
/// the file. The block must decode as one whole gzip member, its CRC and
/// ISIZE matching what it decodes to.
fn in_block(d: &fs::File, size: u64, at: u64, within: u64) -> std::io::Result<bool> {
    if at == size {
        return Ok(within == 0);
    }
    Ok(bgzf_block(d, size, at)?.is_some_and(|(len, _)| within <= len))
}

/// The BGZF block at file offset `at`: its decoded length and where the
/// next block starts; None at the end of the file or when it is not one
/// whole gzip member, CRC and ISIZE matching, decoding to at most 64 KiB.
fn bgzf_block(d: &fs::File, size: u64, at: u64) -> std::io::Result<Option<(u64, u64)>> {
    use std::os::unix::fs::FileExt;
    let read = |buf: &mut [u8], off: u64| match d.read_exact_at(buf, off) {
        Ok(()) => Ok(true),
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => Ok(false),
        Err(e) => Err(e),
    };
    if at >= size {
        return Ok(None);
    }
    let mut b = [0u8; 18];
    if !read(&mut b, at)? {
        return Ok(None);
    }
    let Some(bsize) = bgzf_bsize(&b) else {
        return Ok(None);
    };
    // BSIZE is the block's length less one: the 18-byte header (XLEN 6),
    // the deflate data, then the CRC and ISIZE.
    let end = at + bsize + 1;
    if end > size || end < at + 26 {
        return Ok(None);
    }
    let mut block = vec![0u8; (bsize + 1) as usize];
    if !read(&mut block, at)? {
        return Ok(None);
    }
    // The decoder checks the CRC and ISIZE; the member must use the whole
    // block, no more and no less, and decode to at most 64 KiB.
    let mut dec = GzDecoder::new(&block[..]);
    let mut plain = Vec::new();
    if (&mut dec)
        .take(BGZF_MAX + 1)
        .read_to_end(&mut plain)
        .is_err()
        || plain.len() as u64 > BGZF_MAX
        || !dec.into_inner().is_empty()
    {
        return Ok(None);
    }
    Ok(Some((plain.len() as u64, end)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn a_small_file_read_stops_one_byte_past_its_size() {
        // A writer that keeps appending while the file is read: the read
        // stops one byte past the size the walk saw.
        let got = read_capped(std::io::repeat(7).take(1 << 20), 10).unwrap();
        assert_eq!(got.len(), 11);
    }

    /// The vcf digest line by line, all in memory: what VcfHasher must give
    /// for any chunking.
    fn vcf_lines(bytes: &[u8]) -> String {
        let mut h = Sha256::new();
        let mut header = true;
        for line in bytes.split_inclusive(|&b| b == b'\n') {
            header = header && line.starts_with(b"##");
            h.update(if header { vcf_mask(line) } else { line.into() });
        }
        hex(h)
    }

    #[test]
    fn the_vcf_digest_is_the_same_in_any_chunks() {
        let cases: [&[u8]; 6] = [
            b"##fileformat=VCFv4.2\n##fileDate=20261126\n##bcftools_viewCommand=view x; Date=Thu Nov 26 2026\n#CHROM\tPOS\n1\t5\n##not header\n",
            b"##fileformat=VCFv4.2\r\n##fileDate=1\r\n#CHROM\r\n",
            b"##fileformat=VCFv4.2\n##fileDate=20261126",
            b"##fileformat=VCFv4.2\n",
            b"",
            b"##fileformat=VCFv4.2\n#CHROM\n1\t5",
        ];
        for bytes in cases {
            for size in [1, 2, 3, 7, 64, bytes.len().max(1)] {
                let mut v = VcfHasher::default();
                for c in bytes.chunks(size) {
                    v.update(c);
                }
                assert_eq!(v.finish(), vcf_lines(bytes), "{size}: {bytes:?}");
            }
            assert_eq!(vcf_digest(bytes).unwrap(), vcf_lines(bytes));
        }
    }

    #[test]
    fn a_header_line_past_the_limit_is_not_held() {
        let mut v = VcfHasher::default();
        let mut whole = Sha256::new();
        let chunk = vec![b'a'; 1 << 20];
        v.update(b"##fileDate=");
        whole.update(b"##fileDate=");
        for _ in 0..((2 * HEADER_MAX) >> 20) {
            v.update(&chunk);
            whole.update(&chunk);
            assert!(v.line.len() <= HEADER_MAX, "{} bytes held", v.line.len());
        }
        assert!(v.long);
        let rest = b"\n##fileDate=1\n#CHROM\n1\t5\n";
        v.update(rest);
        // The long line is hashed as it is; the lines after it are masked.
        whole.update(b"\n##fileDate=<masked>\n#CHROM\n1\t5\n");
        assert_eq!(v.finish(), hex(whole));
    }

    /// One header line `##fileDate=` padded to `len` bytes with its
    /// newline, then a record line.
    fn date_line(len: usize) -> Vec<u8> {
        let mut v = b"##fileDate=".to_vec();
        v.resize(len - 1, b'7');
        v.extend_from_slice(b"\n#CHROM\n1\t5\n");
        v
    }

    #[test]
    fn the_header_cap_holds_wherever_the_newline_falls() {
        for (len, masked) in [(HEADER_MAX, true), (HEADER_MAX + 1, false)] {
            let bytes = date_line(len);
            let mut want = Sha256::new();
            if masked {
                want.update(b"##fileDate=<masked>\n");
            } else {
                want.update(&bytes[..len]);
            }
            want.update(b"#CHROM\n1\t5\n");
            let want = hex(want);
            // The line whole in one chunk, then split just before its
            // newline, so the cap is crossed in the chunk with the newline
            // or the one before it.
            for cut in [bytes.len(), len - 1, len - 2] {
                let mut v = VcfHasher::default();
                v.update(&bytes[..cut]);
                v.update(&bytes[cut..]);
                assert_eq!(v.finish(), want, "line of {len} bytes, cut at {cut}");
            }
        }
    }

    #[test]
    fn bgzf_is_told_from_plain_gzip() {
        let body = b"a\tb\n".repeat(40_000);
        let mut w =
            og_io::bgzf::Writer::new(Vec::new(), std::num::NonZero::new(1).unwrap()).unwrap();
        w.write_all(&body).unwrap();
        let bgzf = w.finish().unwrap();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(&body).unwrap();
        let gz = gz.finish().unwrap();
        /// Hands its bytes on `step` at a time.
        struct Steps<'a>(&'a [u8], usize);
        impl Read for Steps<'_> {
            fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
                let k = self.0.len().min(self.1).min(buf.len());
                buf[..k].copy_from_slice(&self.0[..k]);
                self.0 = &self.0[k..];
                Ok(k)
            }
        }
        let kind = |bytes: &[u8], step: usize| {
            let mut hr = Hashing {
                inner: Steps(bytes, step),
                h: Sha256::new(),
                n: 0,
                walk: BgzfWalk::default(),
            };
            let _ = gzip_stream_digests(Members::new(&mut hr));
            std::io::copy(&mut hr, &mut std::io::sink()).unwrap();
            hr.walk.kind()
        };
        for step in [1, 7, 4096, usize::MAX] {
            assert_eq!(kind(&bgzf, step), "bgzf", "{step}");
            assert_eq!(kind(&gz, step), "gzip", "{step}");
        }
        // BGZF with gzip after it, or cut short, is not BGZF.
        assert_eq!(kind(&[&bgzf[..], &gz[..]].concat(), 4096), "gzip");
        assert_eq!(kind(&bgzf[..bgzf.len() - 1], 4096), "gzip");
        assert_eq!(kind(b"", 1), "gzip");
        // The first block's BSIZE spans the second block too: the headers
        // still chain to the end, but the first member ends before.
        let first = bgzf_bsize(&bgzf).unwrap() as usize + 1;
        let second = bgzf_bsize(&bgzf[first..]).unwrap() as usize + 1;
        let mut forged = bgzf.clone();
        forged[16..18].copy_from_slice(&((first + second - 1) as u16).to_le_bytes());
        for step in [1, 4096, usize::MAX] {
            assert_eq!(kind(&forged, step), "gzip", "{step}");
        }
    }

    #[test]
    fn a_jellyfish_header_past_the_limit_streams_in_bounded_memory() {
        // Declared 1 GiB header that ends early: rejected without allocating 1 GiB.
        let truncated = b"999999999{\"alignment\":8}";
        assert_eq!(jellyfish_digest(&truncated[..]).unwrap(), None);

        // Declared 1 GiB header with invalid JSON early stops at the first buffer.
        let mut bad = b"999999999{\"bad\\q\":1}".to_vec();
        bad.resize(bad.len() + (1 << 20), b' ');
        let mut r = &bad[..];
        assert_eq!(jellyfish_digest(&mut r).unwrap(), None);
        assert!(r.len() > (512 << 10), "stopped well before reading 1 MiB");

        // Valid >HEADER_MAX header (with multi-byte UTF-8) streams and hashes unmasked.
        let make = |host: &str, extra: &[u8]| {
            let mut hdr = format!("{{\"hostname\":\"{host}\",\"pad\":\"").into_bytes();
            hdr.resize(hdr.len() + HEADER_MAX, b'a');
            hdr.extend_from_slice(extra);
            hdr.extend_from_slice(b"\"}");
            while (9 + hdr.len()) % 8 != 0 {
                hdr.push(0);
            }
            let mut v = format!("{:09}", hdr.len()).into_bytes();
            v.extend_from_slice(&hdr);
            v.extend_from_slice(b"counts");
            v
        };
        let utf8_a = make("host-a", "€".as_bytes());
        let utf8_b = make("host-b", "€".as_bytes());
        let d_a = jellyfish_digest(&utf8_a[..])
            .unwrap()
            .expect("valid >16 MiB header");
        let d_a2 = jellyfish_digest(&utf8_a[..]).unwrap().expect("repeatable");
        let d_b = jellyfish_digest(&utf8_b[..])
            .unwrap()
            .expect("valid >16 MiB header");
        assert_eq!(d_a, d_a2);
        assert_ne!(d_a, d_b, ">16 MiB header is compared unmasked");

        // Invalid UTF-8 inside a >HEADER_MAX string is rejected just like <=HEADER_MAX.
        let bad_utf8 = make("host-a", &[0xff]);
        assert_eq!(jellyfish_digest(&bad_utf8[..]).unwrap(), None);
    }

    #[test]
    fn numeric_rounds_decimals_only() {
        let a = numeric_digest(b"id1 Pop 0.123456 -0.000001234\n12345678 x\n").unwrap();
        let b = numeric_digest(b"id1  Pop 0.1234561 -0.0000012341\n12345678 x\n").unwrap();
        assert_eq!(a, b);
        let c = numeric_digest(b"id1 Pop 0.123456 -0.000001234\n12345679 x\n").unwrap();
        assert_ne!(a, c, "an integer word is compared exactly");
        let d = numeric_digest(b"id1 Pop 0.1236 -0.000001234\n12345678 x\n").unwrap();
        assert_ne!(a, d, "a change in the fourth digit counts");
        assert!(numeric_digest(b"no numbers 12 here\n").is_none());
    }

    /// The digests a small file of plain gzip, or a plain VCF, gets in
    /// memory.
    fn small(bytes: &[u8]) -> (String, Vec<(&'static str, String)>) {
        let mut d = Vec::new();
        if bytes.starts_with(&[0x1f, 0x8b]) {
            let mut plain = Vec::new();
            MultiGzDecoder::new(bytes).read_to_end(&mut plain).unwrap();
            d.push(("gzip", format!("gzip:{}", sha_of(&plain))));
            d.push(("vcf", format!("gzip:{}", vcf_digest(&plain[..]).unwrap())));
        } else {
            d.push(("vcf", format!("plain:{}", vcf_digest(bytes).unwrap())));
        }
        (sha_of(bytes), d)
    }

    #[test]
    fn a_large_file_is_read_once_for_all_its_digests() {
        // A reader that hands out each byte once and cannot go back.
        struct Once<'a>(&'a [u8], usize);
        impl Read for Once<'_> {
            fn read(&mut self, b: &mut [u8]) -> std::io::Result<usize> {
                let k = b.len().min(self.0.len() - self.1).min(7);
                b[..k].copy_from_slice(&self.0[self.1..self.1 + k]);
                self.1 += k;
                Ok(k)
            }
        }
        let vcf =
            b"##fileformat=VCFv4.2\n##fileDate=20261126\n#CHROM\tPOS\n1\t5\n1\t9\n".repeat(50);
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        std::io::Write::write_all(&mut gz, &vcf).unwrap();
        let gz = gz.finish().unwrap();
        for bytes in [&vcf[..], &gz[..]] {
            let mut r = Once(bytes, 0);
            let (sha, digests, n) = stream_digests(&mut r, &bytes[..64]).unwrap();
            assert_eq!((sha, digests), small(bytes));
            assert_eq!(n, bytes.len() as u64);
            assert_eq!(r.1, bytes.len());
        }
        // The same content as BGZF: the same digests, with its container.
        let mut w =
            og_io::bgzf::Writer::new(Vec::new(), std::num::NonZero::new(1).unwrap()).unwrap();
        w.write_all(&vcf).unwrap();
        let bg = w.finish().unwrap();
        let (_, got, _) = stream_digests(&mut Once(&bg, 0), &bg[..64]).unwrap();
        let (_, plain) = small(&gz);
        let want: Vec<_> = plain
            .into_iter()
            .map(|(k, v)| (k, v.replacen("gzip:", "bgzf:", 1)))
            .collect();
        assert_eq!(got, want);
        // Bytes after the gzip stream end the decoding; they still count in the sha.
        let mut bad = gz.clone();
        bad.extend_from_slice(b"not gzip at all");
        let mut r = Once(&bad, 0);
        let (sha, _, n) = stream_digests(&mut r, &bad[..64]).unwrap();
        assert_eq!(sha, sha_of(&bad));
        assert_eq!(n, bad.len() as u64);
        assert_eq!(r.1, bad.len());
    }
}
