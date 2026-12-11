//! `og clinvar ref-check`: is a ClinVar file on the run's reference build?
//!
//! Step 06 matches the sample's records to ClinVar's by CHROM, POS, REF and
//! ALT. That proves the same allele only when both files are on the same
//! assembly. NCBI ships ClinVar for GRCh37 and for GRCh38; a GRCh37 file
//! renamed to chr names shares every contig name with a GRCh38 sample and
//! reference, so the contig check passes. Its true hits are then missed, and
//! a REF/ALT that happens to match at an unrelated GRCh38 locus becomes a
//! false hit. Two checks stop such a file:
//!
//! - its `##reference=` header line names another build (GRCh37, hg19, b37,
//!   hs37d5, NCBI37): refused, whatever the bases say;
//! - `bcftools norm -c w` against the run's reference warned `REF_MISMATCH`
//!   for more than 1 in 100 of its records: refused. A ClinVar file on the
//!   run's build gives almost none; one on another build gives most.
//!
//! A file with no records passes: nothing in it can match.

use std::fmt;
use std::io::{self, BufRead};

/// The share of records whose REF may differ from the reference before the
/// file is refused: more than 1 in [`MISMATCH_LIMIT`].
pub const MISMATCH_LIMIT: u64 = 100;

/// What [`read`] found in a normalised ClinVar VCF and its norm log.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Check {
    /// Records in the VCF.
    pub records: u64,
    /// `REF_MISMATCH` lines in the norm log.
    pub mismatches: u64,
    /// The value of the first `##reference=` header line, if any.
    pub reference: Option<String>,
}

/// Why a ClinVar file was refused.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refused {
    /// The header names another build.
    OtherBuild(String),
    /// Too many records have a REF the reference does not have there.
    Mismatches { mismatches: u64, records: u64 },
}

impl fmt::Display for Refused {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Refused::OtherBuild(r) => write!(
                f,
                "its header says ##reference={r}, another build than the GRCh38 reference of this run"
            ),
            Refused::Mismatches {
                mismatches,
                records,
            } => write!(
                f,
                "{mismatches} of its {records} records have a REF the reference does not have at that position \
                 (more than 1 in {MISMATCH_LIMIT}): it is not on this run's reference build"
            ),
        }
    }
}

/// The build a `##reference=` value names when it is not GRCh38: GRCh37 and
/// its other names. `None` for GRCh38, hg38 or a value that names no build.
///
/// Only the file name counts, never a folder: `/refs/hg19-and-hg38/GRCh38.fa`
/// is GRCh38. A word of that name that starts with a build name counts
/// (`hg19.fa`, `hg19full.fa`, `hs37d5.fa`, `GRCh37d5.fa`,
/// `human_g1k_v37.fasta`, `Homo_sapiens.GRCh37.dna.fa`).
pub fn other_build(value: &str) -> Option<&'static str> {
    let v = value.to_ascii_lowercase();
    let name = v.rsplit(['/', '\\']).next().unwrap_or(&v);
    let words: Vec<&str> = name
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|w| !w.is_empty())
        .collect();
    let word = |p: &str| words.iter().any(|w| w.starts_with(p));
    if word("grch37") || word("ncbi37") {
        Some("GRCh37")
    } else if word("hg19")
        || word("hs37")
        || word("b37")
        || words.windows(2).any(|p| p == ["g1k", "v37"])
    {
        Some("GRCh37 (hg19)")
    } else {
        None
    }
}

/// Counts the records and reads the `##reference=` line of `vcf`, and counts
/// the `REF_MISMATCH` lines of `log` (bcftools norm's standard error).
pub fn read(vcf: impl BufRead, log: impl BufRead) -> io::Result<Check> {
    let mut c = Check {
        records: 0,
        mismatches: 0,
        reference: None,
    };
    for line in vcf.split(b'\n') {
        let line = line?;
        if line.starts_with(b"##") {
            if let (None, Some(v)) = (&c.reference, line.strip_prefix(b"##reference=")) {
                let v = String::from_utf8_lossy(v);
                c.reference = Some(v.trim_end_matches('\r').to_owned());
            }
        } else if !line.starts_with(b"#") && !line.is_empty() && line != b"\r" {
            c.records += 1;
        }
    }
    for line in log.split(b'\n') {
        if line?.starts_with(b"REF_MISMATCH") {
            c.mismatches += 1;
        }
    }
    Ok(c)
}

/// Whether the file may be used.
pub fn verdict(c: &Check) -> Result<(), Refused> {
    if let Some(r) = c.reference.as_ref().filter(|r| other_build(r).is_some()) {
        return Err(Refused::OtherBuild(r.clone()));
    }
    if c.mismatches.saturating_mul(MISMATCH_LIMIT) > c.records {
        return Err(Refused::Mismatches {
            mismatches: c.mismatches,
            records: c.records,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "##fileformat=VCFv4.1\n##contig=<ID=chr1>\n";
    const COLS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn vcf(reference: Option<&str>, n: usize) -> String {
        let mut s = HEAD.to_owned();
        if let Some(r) = reference {
            s.push_str(&format!("##reference={r}\n"));
        }
        s.push_str(COLS);
        for i in 0..n {
            s.push_str(&format!("chr1\t{}\t{i}\tA\tG\t.\t.\t.\n", 1000 + i));
        }
        s
    }

    fn log(n: usize) -> String {
        let mut s = String::new();
        for i in 0..n {
            s.push_str(&format!("REF_MISMATCH\tchr1\t{}\tA\tC\n", 1000 + i));
        }
        s.push_str("Lines   total/split/joined/realigned/skipped:\t200/0/0/0/0\n");
        s
    }

    fn check(reference: Option<&str>, records: usize, mismatches: usize) -> Result<(), Refused> {
        let c = read(
            vcf(reference, records).as_bytes(),
            log(mismatches).as_bytes(),
        )
        .unwrap();
        assert_eq!(c.records, records as u64);
        assert_eq!(c.mismatches, mismatches as u64);
        verdict(&c)
    }

    #[test]
    fn a_header_that_names_grch37_or_hg19_is_refused() {
        for r in [
            "GRCh37",
            "grch37",
            "file:///ref/hg19.fa",
            "hs37d5",
            "file:///data/human_g1k_v37.fasta",
            "b37",
            "NCBI37",
        ] {
            assert!(
                matches!(check(Some(r), 200, 0), Err(Refused::OtherBuild(_))),
                "{r} was not refused"
            );
        }
    }

    #[test]
    fn a_grch37_file_name_is_refused_in_any_folder() {
        for r in [
            "file:///refs/grch38/hg19.fa",
            "file:///refs/Homo_sapiens.GRCh37.dna.primary_assembly.fa",
            "/data/GRCh37.p13.fa",
            "C:\\refs\\hs37d5.fa",
            "human_b37.fasta",
            // Names that glue a suffix to the build name.
            "file:///refs/GRCh37d5.fa",
            "/refs/hg19full.fa",
            "/refs/hg19canon.fa",
        ] {
            assert!(
                matches!(check(Some(r), 200, 0), Err(Refused::OtherBuild(_))),
                "{r} was not refused"
            );
        }
    }

    #[test]
    fn a_grch37_folder_name_does_not_refuse_a_grch38_file() {
        for r in [
            "file:///refs/hg19-and-hg38/GRCh38.fa",
            "/data/grch37_backup/GRCh38_no_alt_analysis_set.fasta",
            "/old/hs37d5/b37/hg38.fa",
        ] {
            assert_eq!(check(Some(r), 200, 0), Ok(()), "{r} was refused");
        }
    }

    #[test]
    fn a_grch38_header_or_none_passes() {
        for r in [
            Some("GRCh38"),
            Some("file:///genome/reference/GRCh38_no_alt_analysis_set.fasta"),
            Some("hg38"),
            None,
        ] {
            assert_eq!(check(r, 200, 0), Ok(()), "{r:?} was refused");
        }
    }

    #[test]
    fn more_than_one_in_a_hundred_ref_mismatches_is_refused() {
        // A GRCh37 file renamed to chr names, without a build line: most REFs
        // differ from the GRCh38 bases.
        assert_eq!(
            check(None, 200, 150),
            Err(Refused::Mismatches {
                mismatches: 150,
                records: 200
            })
        );
        assert_eq!(
            check(None, 200, 3),
            Err(Refused::Mismatches {
                mismatches: 3,
                records: 200
            })
        );
        // Up to 1 in 100 passes: a few records at masked or patched bases.
        assert_eq!(check(None, 200, 2), Ok(()));
        assert_eq!(check(Some("GRCh38"), 200, 0), Ok(()));
    }

    #[test]
    fn an_empty_file_passes_and_any_mismatch_without_records_does_not() {
        assert_eq!(check(None, 0, 0), Ok(()));
        assert!(check(None, 0, 1).is_err());
    }

    #[test]
    fn the_refusal_says_why() {
        let e = check(Some("GRCh37"), 10, 0).unwrap_err().to_string();
        assert!(e.contains("##reference=GRCh37"), "{e}");
        let e = check(None, 200, 150).unwrap_err().to_string();
        assert!(e.contains("150 of its 200 records"), "{e}");
    }
}
