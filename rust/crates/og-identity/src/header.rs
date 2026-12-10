//! The header text of an input, read without htslib: a VCF's `#` lines (plain,
//! gzip or BGZF) and a BAM's SAM header text (BGZF). A CRAM's header needs
//! `samtools view -H`, so the caller gives it as a file.

use std::io::{self, BufRead};
use std::path::Path;

use crate::IdentityError;
use crate::label::Role;

/// A header longer than this is refused: no real BAM or VCF header comes
/// near it, and the check reads the header into memory.
pub const MAX_HEADER: usize = 256 << 20;

/// The header text of `path`, read as `role`.
pub fn read(path: &Path, role: Role) -> Result<String, IdentityError> {
    let fail = |e: io::Error| {
        IdentityError::Io(format!("cannot read the header of {}: {e}", path.display()))
    };
    let mut r = og_io::open(path).map_err(fail)?;
    match role {
        Role::Vcf | Role::Gvcf => vcf(&mut r).map_err(fail),
        Role::Bam => bam(&mut r).map_err(fail),
        Role::Cram => Err(IdentityError::Io(format!(
            "{}: a CRAM header needs samtools; give it with --header (samtools view -H)",
            path.display()
        ))),
    }
}

/// Every line up to and including `#CHROM`.
fn vcf(r: &mut dyn BufRead) -> io::Result<String> {
    let mut out = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "no #CHROM header line",
            ));
        }
        if !line.starts_with(b"#") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "a record before the #CHROM header line",
            ));
        }
        out.extend_from_slice(&line);
        if out.len() > MAX_HEADER {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "the header is too long",
            ));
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
        return Err(io::Error::new(io::ErrorKind::InvalidData, "not a BAM file"));
    }
    let n = u32::from_le_bytes([head[4], head[5], head[6], head[7]]) as usize;
    if n > MAX_HEADER {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "the header is too long",
        ));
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
        let h = read(&p, Role::Vcf).unwrap();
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
        assert_eq!(read(&p, Role::Bam).unwrap(), sam);
        let not_bam = tmp("b.bam", &gz(b"##fileformat=VCFv4.2\n"));
        assert!(read(&not_bam, Role::Bam).is_err());
        assert!(
            read(&p, Role::Cram)
                .unwrap_err()
                .to_string()
                .contains("--header")
        );
        let _ = std::fs::remove_file(p);
        let _ = std::fs::remove_file(not_bam);
    }
}
