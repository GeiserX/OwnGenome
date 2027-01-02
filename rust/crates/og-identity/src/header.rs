//! The header text of an input and what its bytes are, read without
//! htslib: a VCF's `#` lines (plain, gzip or BGZF), a BAM's SAM header
//! text (BGZF), and a CRAM's SAM header from its first container (CRAM 2
//! and 3, the header block raw or gzip, as the CRAM specification allows).
//!
//! Every fact comes from the bytes, never from what the caller declared:
//! somalier and htslib pick their reader and its index by the bytes
//! (`file_type`, `hts_detect_format`). A role that the bytes contradict is
//! refused, and a CRAM header given beside the file (`samtools view -H`) is
//! a claim checked against the CRAM's own header, never read in its place
//! ([`of`]).

use std::cell::RefCell;
use std::fs::File;
use std::io::{self, BufRead, Read};
use std::path::Path;
use std::rc::Rc;

use sha2::{Digest, Sha256};

use crate::label::Role;
use crate::record::{self, Stamp};
use crate::{At, IdentityError, Refusal};

/// A header longer than this is refused: no real BAM or VCF header comes
/// near it, and the check reads the header into memory.
pub const MAX_HEADER: usize = 256 << 20;

/// What an input's bytes are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Bam,
    Cram,
    /// A VCF with no gVCF reference blocks.
    Vcf,
    /// A VCF with reference blocks: a record whose ALT is `<*>`, `<NON_REF>`
    /// or `.` and whose INFO has `END=` (the rule `GVCF_PRECHECK` applies),
    /// anywhere in the file: one can open with any number of calls. Only
    /// records count: a
    /// `##GVCFBlock` header line is a claim a file can keep after its
    /// blocks were removed, so it never makes a file a gVCF here. (The
    /// PharmCAT check in `VCF_PRECHECK` still reads it, as a hint that
    /// refuses; it never gives a file a coverage it lacks.)
    Gvcf,
}

impl Format {
    pub fn as_str(self) -> &'static str {
        match self {
            Format::Bam => "BAM",
            Format::Cram => "CRAM",
            Format::Vcf => "VCF",
            Format::Gvcf => "gVCF",
        }
    }

    /// The format a role claims.
    pub fn of_role(role: Role) -> Format {
        match role {
            Role::Bam => Format::Bam,
            Role::Cram => Format::Cram,
            Role::Vcf => Format::Vcf,
            Role::Gvcf => Format::Gvcf,
        }
    }

    pub fn is_alignment(self) -> bool {
        matches!(self, Format::Bam | Format::Cram)
    }
}

/// A file whose header cannot be read. The message names no path: a file
/// name is often the sample's name. A header og reads but refuses gives
/// its fixed reason ([`Unreadable`]); any other failure gives its kind.
fn cannot(_path: &Path) -> impl Fn(io::Error) -> IdentityError {
    move |e| {
        let refusal = match e.get_ref().and_then(|x| x.downcast_ref::<Unreadable>()) {
            Some(Unreadable(why)) => Refusal::new(why),
            None => Refusal::new("cannot read the file's header").cause(&e),
        };
        IdentityError::Failed(refusal)
    }
}

/// Why a header og read is refused: text fixed in the code.
#[derive(Debug)]
struct Unreadable(&'static str);

impl std::fmt::Display for Unreadable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.0)
    }
}

impl std::error::Error for Unreadable {}

/// What the first bytes of a file are, as htslib tells its formats apart
/// (`hts_detect_format`): a CRAM starts with `CRAM`, a BAM is BGZF holding
/// `BAM\1`, anything else may be a VCF.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Magic {
    Cram,
    Bam,
    Other,
}

/// [`Magic`] of `path`, without reading its header. [`detect`] and the
/// index lookup ([`crate::evidence::index_of`]) both ask it, so they cannot
/// tell a file apart in two ways.
pub fn magic(path: &Path) -> io::Result<Magic> {
    let mut head = Vec::with_capacity(4);
    std::fs::File::open(path)?.take(4).read_to_end(&mut head)?;
    if head == b"CRAM" {
        return Ok(Magic::Cram);
    }
    let mut r = og_io::open(path)?;
    Ok(if r.fill_buf()?.starts_with(b"BAM\x01") {
        Magic::Bam
    } else {
        Magic::Other
    })
}

/// What `path`'s bytes are, and its header text. Not a BAM, CRAM or VCF:
/// refused.
pub fn detect(path: &Path) -> Result<(Format, String), IdentityError> {
    let fail = cannot(path);
    let m = magic(path).map_err(&fail)?;
    detect_in(m, File::open(path).map_err(&fail)?, &fail)
}

/// A file whose bytes are hashed as they are read, in order. Its clones
/// share the file and the hash, so what one reader leaves, another reads on.
#[derive(Clone)]
struct Hashed(Rc<RefCell<(File, Sha256, u64)>>);

impl Read for Hashed {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let (file, sha, size) = &mut *self.0.borrow_mut();
        let n = file.read(buf)?;
        sha.update(&buf[..n]);
        *size += n as u64;
        Ok(n)
    }
}

/// [`detect`] and the file's [`Stamp`], in one read of the file: a VCF is
/// read to its first reference block or its end either way.
pub fn detect_stamped(path: &Path) -> Result<(Format, String, Stamp), IdentityError> {
    let fail = cannot(path);
    let m = magic(path).map_err(&fail)?;
    let file = File::open(path).map_err(&fail)?;
    let mut all = Hashed(Rc::new(RefCell::new((file, Sha256::new(), 0))));
    let (format, text) = detect_in(m, all.clone(), &fail)?;
    // What detection left: the hash covers every byte.
    let mut buf = vec![0u8; 1 << 20];
    loop {
        match all.read(&mut buf) {
            Ok(0) => break,
            Ok(_) => {}
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(fail(e)),
        }
    }
    let (_, sha, size) = &*all.0.borrow();
    let stamp = Stamp {
        size: *size,
        header_sha256: record::sha256_hex(text.as_bytes()),
        content_sha256: record::hex(&sha.clone().finalize()),
    };
    Ok((format, text, stamp))
}

/// [`detect`] on the bytes of `raw`, whose magic is `m`.
fn detect_in(
    m: Magic,
    raw: impl Read + 'static,
    fail: &impl Fn(io::Error) -> IdentityError,
) -> Result<(Format, String), IdentityError> {
    if m == Magic::Cram {
        let mut f = io::BufReader::new(raw);
        return Ok((Format::Cram, cram(&mut f, MAX_HEADER).map_err(fail)?));
    }
    let mut r = og_io::reader(raw).map_err(fail)?;
    if m == Magic::Bam {
        return Ok((Format::Bam, bam(&mut r).map_err(fail)?));
    }
    let head = r.fill_buf().map_err(fail)?;
    if head.starts_with(b"#") {
        let text = vcf(&mut r, MAX_HEADER).map_err(fail)?;
        let f = if reference_blocks(&mut r).map_err(fail)? {
            Format::Gvcf
        } else {
            Format::Vcf
        };
        return Ok((f, text));
    }
    Err(IdentityError::Failed(Refusal::new(
        "the file's bytes are not a BAM, a CRAM or a VCF",
    )))
}

/// A gVCF reference block among the records left in `r`: read to the first
/// one, or to the end of the file. A variants-only VCF is read whole; a gVCF
/// stops at once. Only the first eight columns are looked at, as bytes.
fn reference_blocks(r: &mut dyn BufRead) -> io::Result<bool> {
    let mut line = Vec::new();
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            return Ok(false);
        }
        let mut f = line.trim_ascii_end().split(|c| *c == b'\t');
        let (Some(alt), Some(info)) = (f.nth(4), f.nth(2)) else {
            continue;
        };
        if matches!(alt, b"<*>" | b"<NON_REF>" | b".")
            && info.split(|c| *c == b';').any(|kv| {
                kv.strip_prefix(b"END=")
                    .and_then(|v| std::str::from_utf8(v).ok())
                    .is_some_and(|v| v.parse::<u64>().is_ok())
            })
        {
            return Ok(true);
        }
    }
}

/// The header text of `path`, given as `role`, read from its bytes
/// ([`detect`]): a role the bytes contradict is refused. `cram_header`: a
/// CRAM header its caller gave (`samtools view -H`). It is a claim: for a
/// CRAM, its read groups must name the samples the CRAM's own header names,
/// or it is refused as stale; for any other file it is refused. Either way
/// the header returned is the file's own.
pub fn of(
    at: &At,
    path: &Path,
    role: Role,
    cram_header: Option<&str>,
) -> Result<(Format, String), IdentityError> {
    let (format, text) = detect(path)?;
    checked(at, role, cram_header, format, text)
}

/// [`of`] and the file's [`Stamp`], in one read of the file.
pub fn of_stamped(
    at: &At,
    path: &Path,
    role: Role,
    cram_header: Option<&str>,
) -> Result<(Format, String, Stamp), IdentityError> {
    let (format, text, stamp) = detect_stamped(path)?;
    let (format, text) = checked(at, role, cram_header, format, text)?;
    Ok((format, text, stamp))
}

/// The claims `role` and `cram_header`, checked against what the file is.
fn checked(
    at: &At,
    role: Role,
    cram_header: Option<&str>,
    format: Format,
    text: String,
) -> Result<(Format, String), IdentityError> {
    if format != Format::of_role(role) {
        return Err(IdentityError::WrongFormat {
            at: at.clone(),
            given: Format::of_role(role).as_str(),
            found: format.as_str(),
        });
    }
    match cram_header {
        Some(_) if format != Format::Cram => Err(IdentityError::Failed(
            Refusal::new("--header is read for a CRAM only; og reads the header of any other file itself").at(at),
        )),
        Some(h) if read_groups(h) != read_groups(&text) => Err(IdentityError::Failed(
            Refusal::new("the --header given for this CRAM names other read-group samples than the CRAM's own header; nothing was bound. og reads a CRAM's header itself: leave --header out, or make it again with samtools view -H").at(at),
        )),
        _ => Ok((format, text)),
    }
}

/// The sample each `@RG` line names (`None`: no SM), sorted: what the
/// labels are read from ([`crate::label::alignment_label`]).
fn read_groups(header: &str) -> Vec<Option<&str>> {
    let mut v: Vec<Option<&str>> = crate::label::read_group_samples(header).collect();
    v.sort_unstable();
    v
}

fn bad(what: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, Unreadable(what))
}

fn byte(r: &mut dyn Read) -> io::Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

/// CRAM's ITF8: a 32-bit integer in 1 to 5 bytes, the count of leading
/// ones of the first byte giving the bytes that follow.
fn itf8(r: &mut dyn Read) -> io::Result<u32> {
    let b0 = u32::from(byte(r)?);
    let n = (b0 as u8).leading_ones().min(4) as usize;
    let mut v = if n == 4 {
        b0 & 0x0f
    } else {
        b0 & (0xff >> (n + 1))
    };
    for i in 0..n {
        let b = u32::from(byte(r)?);
        v = if n == 4 && i == 3 {
            (v << 4) | (b & 0x0f)
        } else {
            (v << 8) | b
        };
    }
    Ok(v)
}

/// CRAM's LTF8: a 64-bit integer in 1 to 9 bytes, read past.
fn ltf8(r: &mut dyn Read) -> io::Result<()> {
    let n = byte(r)?.leading_ones() as usize;
    for _ in 0..n {
        byte(r)?;
    }
    Ok(())
}

/// The SAM header text of a CRAM 2 or 3 file: the first block of its first
/// container, of content type FILE_HEADER, raw or gzip, holding a 32-bit
/// length and the text (CRAM specification 3.1, sections 6 to 8). The sizes
/// the block declares and the bytes it unpacks to are each at most `max`.
fn cram(r: &mut dyn Read, max: usize) -> io::Result<String> {
    let mut def = [0u8; 26];
    r.read_exact(&mut def)?;
    let major = def[4];
    if !(2..=3).contains(&major) {
        return Err(bad(
            "a CRAM version og does not read; og reads the header of CRAM 2 and 3",
        ));
    }
    // The container header: its length, then reference, start, span and
    // record count (ITF8), record counter and bases (LTF8), block count and
    // landmarks (ITF8), and in CRAM 3 a CRC32.
    let mut len = [0u8; 4];
    r.read_exact(&mut len)?;
    for _ in 0..4 {
        itf8(r)?;
    }
    ltf8(r)?;
    ltf8(r)?;
    itf8(r)?;
    for _ in 0..itf8(r)? {
        itf8(r)?;
    }
    if major >= 3 {
        r.read_exact(&mut len)?;
    }
    // The block: method, content type, content id, sizes, data.
    let method = byte(r)?;
    if byte(r)? != 0 {
        return Err(bad("the first CRAM block is not the file header"));
    }
    itf8(r)?;
    let size = itf8(r)? as usize;
    let raw = itf8(r)? as usize;
    if size > max || raw > max {
        return Err(bad("the header is too long"));
    }
    let mut data = vec![0u8; size];
    r.read_exact(&mut data)?;
    let body = match method {
        0 => data,
        1 => {
            let mut out = Vec::with_capacity(raw);
            og_io::reader(io::Cursor::new(data))?
                .take(max as u64 + 1)
                .read_to_end(&mut out)?;
            if out.len() > max {
                return Err(bad("the header is too long"));
            }
            out
        }
        _ => {
            return Err(bad(
                "the CRAM's header block is compressed with a method og does not read; og reads raw and gzip",
            ));
        }
    };
    let n = body
        .get(..4)
        .map(|b| i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
        .ok_or_else(|| bad("a short CRAM header block"))?;
    let text = usize::try_from(n)
        .ok()
        .and_then(|n| body.get(4..4 + n))
        .ok_or_else(|| bad("a short CRAM header block"))?;
    let end = text.iter().position(|&b| b == 0).unwrap_or(text.len());
    Ok(String::from_utf8_lossy(&text[..end]).into_owned())
}

/// Every line up to and including `#CHROM`, at most `max` bytes: no line is
/// read past that.
fn vcf(r: &mut dyn BufRead, max: usize) -> io::Result<String> {
    let mut out = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        let left = (max - out.len()) as u64 + 1;
        if (&mut *r).take(left).read_until(b'\n', &mut line)? == 0 {
            return Err(bad("no #CHROM header line"));
        }
        if !line.starts_with(b"#") {
            return Err(bad("a record before the #CHROM header line"));
        }
        out.extend_from_slice(&line);
        if out.len() > max {
            return Err(bad("the header is too long"));
        }
        if line.starts_with(b"#CHROM") {
            if !out.ends_with(b"\n") {
                out.push(b'\n');
            }
            return Ok(String::from_utf8_lossy(&out).replace("\r\n", "\n"));
        }
    }
}

/// The SAM text of a BAM: the magic `BAM\1`, a 32-bit length, the text.
fn bam(r: &mut dyn BufRead) -> io::Result<String> {
    let mut head = [0u8; 8];
    r.read_exact(&mut head)?;
    if &head[..4] != b"BAM\x01" {
        return Err(bad("not a BAM file"));
    }
    let n = u32::from_le_bytes([head[4], head[5], head[6], head[7]]) as usize;
    if n > MAX_HEADER {
        return Err(bad("the header is too long"));
    }
    let mut text = vec![0u8; n];
    r.read_exact(&mut text)?;
    // The text may be padded with NULs.
    let end = text.iter().position(|&b| b == 0).unwrap_or(text.len());
    Ok(String::from_utf8_lossy(&text[..end]).into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn gz(bytes: &[u8]) -> Vec<u8> {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(bytes).unwrap();
        e.finish().unwrap()
    }

    fn tmp(name: &str, body: &[u8]) -> std::path::PathBuf {
        let p =
            std::env::temp_dir().join(format!("og-identity-header-{}-{name}", std::process::id()));
        std::fs::write(&p, body).unwrap();
        p
    }

    #[test]
    fn a_gzipped_vcf_header_stops_at_chrom() {
        let text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKIT1\nchr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n";
        let p = tmp("a.vcf.gz", &gz(text.as_bytes()));
        let (f, h) = of(&At::default(), &p, Role::Vcf, None).unwrap();
        assert_eq!(f, Format::Vcf);
        assert_eq!(
            h,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKIT1\n"
        );
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn a_bam_header_is_its_sam_text() {
        let sam = "@HD\tVN:1.6\n@RG\tID:a\tSM:KIT1\n";
        let mut raw = b"BAM\x01".to_vec();
        raw.extend_from_slice(&((sam.len() + 2) as u32).to_le_bytes());
        raw.extend_from_slice(sam.as_bytes());
        raw.extend_from_slice(&[0, 0]);
        raw.extend_from_slice(&0u32.to_le_bytes());
        let p = tmp("a.bam", &gz(&raw));
        assert_eq!(
            of(&At::default(), &p, Role::Bam, None).unwrap(),
            (Format::Bam, sam.to_owned())
        );
        let not_bam = tmp("b.bam", &gz(b"##fileformat=VCFv4.2\n#CHROM\n"));
        assert!(matches!(
            of(&At::default(), &not_bam, Role::Bam, None),
            Err(IdentityError::WrongFormat { found: "VCF", .. })
        ));
        let _ = std::fs::remove_file(p);
        let _ = std::fs::remove_file(not_bam);
    }

    /// A CRAM samtools 1.25 wrote (`tests/fixtures/identity-index`): its
    /// header block is gzip. A CRAM 3.0 with a raw block, as the tests
    /// write one, reads the same.
    #[test]
    fn a_cram_header_is_read_from_its_bytes() {
        let real = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../../tests/fixtures/identity-index/s.cram");
        let (f, h) = detect(&real).unwrap();
        assert_eq!(f, Format::Cram);
        assert!(h.contains("@RG\tID:rg\tSM:S"), "{h}");
        assert!(h.contains("@SQ\tSN:chr1\tLN:2000"), "{h}");
        let sam = "@HD\tVN:1.6\n@RG\tID:a\tSM:KIT1\n";
        let p = tmp("raw.cram", &cram_bytes(sam));
        assert_eq!(detect(&p).unwrap(), (Format::Cram, sam.to_owned()));
        let stamp = Stamp::of(&p, sam.as_bytes()).unwrap();
        assert_eq!(
            detect_stamped(&p).unwrap(),
            (Format::Cram, sam.to_owned(), stamp)
        );
        // A sidecar is checked against the bytes: the same read groups
        // pass (an added @PG line, as samtools view -H writes, is no
        // read group), others are refused as stale.
        let pg = format!("{sam}@PG\tID:samtools\n");
        assert_eq!(
            of(&At::default(), &p, Role::Cram, Some(&pg)).unwrap().1,
            sam
        );
        let stale = "@HD\tVN:1.6\n@RG\tID:a\tSM:OTHER\n";
        let e = of(&At::default(), &p, Role::Cram, Some(stale))
            .unwrap_err()
            .to_string();
        assert!(e.contains("names other read-group samples"), "{e}");
        // ITF8 at each length.
        for (bytes, want) in [
            (&[0x05][..], 5u32),
            (&[0x80, 0xfe], 254),
            (&[0xc1, 0x02, 0x03], 0x10203),
            (&[0xe1, 0x02, 0x03, 0x04], 0x1020304),
            (&[0xff, 0xff, 0xff, 0xff, 0x0f], u32::MAX),
        ] {
            assert_eq!(itf8(&mut &bytes[..]).unwrap(), want, "{bytes:?}");
        }
        let _ = std::fs::remove_file(p);
    }

    /// No read goes past the limit, whatever the file holds or declares.
    #[test]
    fn a_header_past_the_limit_is_refused_before_it_is_read_whole() {
        let refused = |r: io::Result<String>| {
            let e = r.unwrap_err();
            let why = e.get_ref().unwrap().to_string();
            assert!(why.contains("the header is too long"), "{why}");
        };
        // A header line with no end: only a bounded read ever returns.
        refused(vcf(&mut io::BufReader::new(io::repeat(b'#')), 1000));
        // The limit itself passes, one byte less does not.
        let text = "##fileformat=VCFv4.2\n#CHROM\tPOS\n";
        assert_eq!(vcf(&mut text.as_bytes(), text.len()).unwrap(), text);
        refused(vcf(&mut text.as_bytes(), text.len() - 1));
        // A gzip block that unpacks to more than it declares.
        let sam = "@HD\tVN:1.6\n".repeat(500);
        let mut text = (sam.len() as u32).to_le_bytes().to_vec();
        text.extend_from_slice(sam.as_bytes());
        let c = cram_block(1, &gz(&text), 16);
        refused(cram(&mut &c[..], 1000));
        assert_eq!(cram(&mut &c[..], text.len()).unwrap(), sam);
        refused(cram(&mut &c[..], text.len() - 1));
    }

    /// A CRAM 3.0 file definition and a header container whose one block
    /// holds `sam` raw (the CRCs are not read).
    fn cram_bytes(sam: &str) -> Vec<u8> {
        let mut block = (sam.len() as u32).to_le_bytes().to_vec();
        block.extend_from_slice(sam.as_bytes());
        cram_block(0, &block, block.len())
    }

    /// The same around `block`, packed with `method`, which declares that
    /// it unpacks to `raw` bytes.
    fn cram_block(method: u8, block: &[u8], raw: usize) -> Vec<u8> {
        let itf8 = |n: usize| -> Vec<u8> {
            assert!(n < 0x4000);
            if n < 0x80 {
                vec![n as u8]
            } else {
                vec![0x80 | (n >> 8) as u8, n as u8]
            }
        };
        let mut b = b"CRAM\x03\x00".to_vec();
        b.extend_from_slice(&[0u8; 20]);
        b.extend_from_slice(&0u32.to_le_bytes());
        b.extend_from_slice(&[0, 0, 0, 0, 0, 0, 1, 1, 0]);
        b.extend_from_slice(&[0u8; 4]);
        b.extend_from_slice(&[method, 0, 0]);
        b.extend(itf8(block.len()));
        b.extend(itf8(raw));
        b.extend_from_slice(block);
        b.extend_from_slice(&[0u8; 4]);
        b
    }

    #[test]
    fn a_gvcf_is_known_by_its_reference_blocks() {
        let head =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let block = "chr1\t1\t.\tA\t<*>\t.\t.\tEND=9\tGT\t0/0\n";
        let call = "chr1\t10\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n";
        let kind = |name: &str, body: String| {
            let p = tmp(name, &gz(body.as_bytes()));
            let (f, text) = detect(&p).unwrap();
            // The one read that also hashes agrees, wherever detection stops.
            let stamp = Stamp::of(&p, text.as_bytes()).unwrap();
            assert_eq!(detect_stamped(&p).unwrap(), (f, text, stamp));
            let _ = std::fs::remove_file(p);
            f
        };
        assert_eq!(kind("plain.vcf.gz", format!("{head}{call}")), Format::Vcf);
        assert_eq!(
            kind("block.vcf.gz", format!("{head}{call}{block}")),
            Format::Gvcf
        );
        // A ##GVCFBlock header line with no block record is a claim, not a
        // block: the file is a variants-only VCF.
        let named = head.replacen("#CHROM", "##GVCFBlock0-1=minGQ=0\n#CHROM", 1);
        assert_eq!(kind("named.vcf.gz", format!("{named}{call}")), Format::Vcf);
        assert_eq!(
            kind("named-block.vcf.gz", format!("{named}{call}{block}")),
            Format::Gvcf
        );
        // A block with no END is a call, not a block.
        let no_end = block.replace("END=9", ".");
        assert_eq!(kind("noend.vcf.gz", format!("{head}{no_end}")), Format::Vcf);
        // A first block after any number of calls still makes a gVCF: here a
        // sorted file whose block follows 2,500 calls.
        let calls: String = (1..=2500)
            .map(|p| format!("chr1\t{}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n", p * 10))
            .collect();
        let end = "chr1\t25010\t.\tA\t<NON_REF>\t.\t.\tEND=25900\tGT\t0/0\n";
        assert_eq!(
            kind("late.vcf.gz", format!("{head}{calls}{end}")),
            Format::Gvcf
        );
        assert_eq!(kind("calls.vcf.gz", format!("{head}{calls}")), Format::Vcf);
        // Neither a BAM, a CRAM nor a VCF.
        let p = tmp("junk", b"junk");
        assert!(
            detect(&p)
                .unwrap_err()
                .to_string()
                .contains("not a BAM, a CRAM or a VCF")
        );
        let _ = std::fs::remove_file(p);
    }
}
