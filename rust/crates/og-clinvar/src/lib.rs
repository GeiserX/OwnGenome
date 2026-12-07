//! Step 06's ClinVar screen: what OwnGenome itself decides about a hit.
//!
//! - [`ReviewStatus`]: ClinVar's review status and the one table that
//!   turns it into stars (4 practice guideline, 3 expert panel, 2 multiple
//!   submitters with no conflict, 1 single submitter or conflicting
//!   classifications, 0 anything else).
//! - [`zygosity`], [`combined_note`] and [`CallFloor`]: how a hit's genotype,
//!   its combined-allele tags and its call quality are worded.
//! - [`hap`]: the haplotype signature that says two records can be one
//!   allele.
//! - [`join`]: the combined allele of two neighbouring records
//!   (`og clinvar join-adjacent`).
//! - [`hits`]: one row per hit (`og clinvar hits`).
//! - [`sites`]: the always-report list (`og clinvar deep-intronic`).
//! - [`conflicting`]: the conflicting records some labs call pathogenic
//!   (`og clinvar conflicting-subset`, `og clinvar conflicting-hits`).

use og_vcf::Gt;

pub mod cli;
pub mod conflicting;
pub mod hap;
pub mod hits;
pub mod join;
pub mod sites;
pub mod text;

/// ClinVar's review status of a record (INFO/CLNREVSTAT).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReviewStatus {
    PracticeGuideline,
    ExpertPanel,
    MultipleNoConflict,
    SingleSubmitter,
    /// Conflicting classifications (ClinVar's name since 2024) or
    /// interpretations (the older name).
    Conflicting,
    /// No assertion criteria, no classification, or a status this table
    /// does not know.
    Other,
}

impl ReviewStatus {
    /// Reads CLNREVSTAT as ClinVar writes it (`_` for spaces).
    pub fn parse(raw: &[u8]) -> ReviewStatus {
        match raw {
            b"practice_guideline" => ReviewStatus::PracticeGuideline,
            b"reviewed_by_expert_panel" => ReviewStatus::ExpertPanel,
            b"criteria_provided,_multiple_submitters,_no_conflicts" => {
                ReviewStatus::MultipleNoConflict
            }
            b"criteria_provided,_single_submitter" => ReviewStatus::SingleSubmitter,
            b"criteria_provided,_conflicting_classifications"
            | b"criteria_provided,_conflicting_interpretations" => ReviewStatus::Conflicting,
            _ => ReviewStatus::Other,
        }
    }

    /// ClinVar's review stars.
    pub fn stars(self) -> u8 {
        match self {
            ReviewStatus::PracticeGuideline => 4,
            ReviewStatus::ExpertPanel => 3,
            ReviewStatus::MultipleNoConflict => 2,
            ReviewStatus::SingleSubmitter | ReviewStatus::Conflicting => 1,
            ReviewStatus::Other => 0,
        }
    }
}

/// Alternate-copy count for a complete diploid biallelic genotype.
/// The separator describes phase and does not change the dosage.
pub fn biallelic_diploid_alt_copies(gt: &[u8]) -> Option<u8> {
    Gt::parse(gt)?.biallelic_diploid_alt_copies()
}

/// A hit's GT in words: `het`, `hom`, `one copy, other copy not called ref
/// (GT)` for one alt allele beside a missing one (the half of a split
/// multiallelic call, never het, which would say the other copy is the
/// reference), or the GT as written.
pub fn zygosity(gt: &[u8]) -> Vec<u8> {
    match biallelic_diploid_alt_copies(gt) {
        Some(1) => b"het".to_vec(),
        Some(2) => b"hom".to_vec(),
        _ if half_call(gt) => [b"one copy, other copy not called ref (", gt, b")"].concat(),
        _ => gt.to_vec(),
    }
}

/// True on chrX or chrY outside the pseudoautosomal regions, where an XY
/// sample has one copy. Never chrM: a mitochondrial call has no diploid
/// copy count.
pub fn sex_chrom_one_copy(chrom: &[u8], pos: u64) -> bool {
    matches!(chrom.strip_prefix(b"chr").unwrap_or(chrom), b"X" | b"Y")
        && og_io::one_copy(chrom, pos)
}

/// [`zygosity`] at a locus: a haploid call with an alt allele (`1`, `|1`)
/// on chrX or chrY outside the pseudoautosomal regions is `hemizygous`,
/// the caller's own statement that there is one copy. Anywhere else the
/// GT is worded as [`zygosity`] words it.
pub fn zygosity_at(chrom: &[u8], pos: &[u8], gt: &[u8]) -> Vec<u8> {
    let haploid_alt =
        Gt::parse(gt).is_some_and(|g| matches!(g.alleles.as_slice(), [Some(a)] if *a > 0));
    match text::whole(pos) {
        Some(p) if haploid_alt && sex_chrom_one_copy(chrom, p) => b"hemizygous".to_vec(),
        _ => zygosity(gt),
    }
}

/// What is known of a sample's X copies, for the wording of its calls on
/// chrX and chrY outside the pseudoautosomal regions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SexCopies {
    /// One X: a call with no reference allele there is the only copy.
    One,
    /// Two X: a call with no reference allele there is two copies.
    Two,
    /// Not known, or the measured and declared sex disagree.
    Unknown,
}

impl SexCopies {
    /// From the measured X copy number (when there is one, within `tol`
    /// of a whole number) and the declared sex. A sample declared male is
    /// called with haploid chrX and chrY, so its `1/1` there is one copy;
    /// on a measured second X that encoding no longer says how many
    /// copies carry the allele, and the count is not known.
    pub fn of(measured_x: Option<f64>, declared: Option<&str>, tol: f64) -> SexCopies {
        let male = declared.is_some_and(|s| s.eq_ignore_ascii_case("male"));
        let female = declared.is_some_and(|s| s.eq_ignore_ascii_case("female"));
        match measured_x {
            Some(x) if (x - 1.0).abs() <= tol => SexCopies::One,
            Some(x) if (x - 2.0).abs() <= tol && !male => SexCopies::Two,
            Some(_) => SexCopies::Unknown,
            None if male => SexCopies::One,
            None if female => SexCopies::Two,
            None => SexCopies::Unknown,
        }
    }
}

/// A genotype word (`hom`, from [`zygosity`]) for a call on chrX or chrY
/// outside the pseudoautosomal regions, given the sample's X copies:
/// `hemizygous` on one X (a diploid-encoded `1/1`, as DeepVariant writes a
/// haploid call), `hom` on two, and no copy count when that is not known.
/// Any other word or locus comes back as given.
pub fn sex_chrom_words(chrom: &[u8], pos: u64, word: &[u8], copies: SexCopies) -> Vec<u8> {
    if word != b"hom" || !sex_chrom_one_copy(chrom, pos) {
        return word.to_vec();
    }
    match copies {
        SexCopies::One => b"hemizygous".to_vec(),
        SexCopies::Two => b"hom".to_vec(),
        SexCopies::Unknown => b"no reference allele called (X and Y copies not known)".to_vec(),
    }
}

/// One alternate allele and one missing allele: `1/.`, `./1`, `1|.`.
pub fn half_call(gt: &[u8]) -> bool {
    Gt::parse(gt).is_some_and(
        |g| matches!(g.alleles.as_slice(), [Some(a), None] | [None, Some(a)] if *a > 0),
    )
}

/// The note on a hit from step 06's combined-allele tags: a combined
/// record, a part of one, or one that may be one allele with another hit;
/// `.` when none. On an unphased het (`0/1`) the first two say the parts
/// may sit on different haplotypes.
pub fn combined_note(joined: &[u8], part_of: &[u8], one: &[u8], gt: &[u8]) -> Vec<u8> {
    let phase: &[u8] = match gt.iter().position(|&c| c == b'/') {
        Some(i)
            if text::is_digits(&gt[..i])
                && text::is_digits(&gt[i + 1..])
                && text::cmp_digits(&gt[..i], &gt[i + 1..]).is_ne() =>
        {
            b"; unphased, so the parts may sit on different haplotypes"
        }
        _ => b"",
    };
    if !joined.is_empty() {
        [b"combined allele of ", &variants(joined, b" + ")[..], phase].concat()
    } else if !part_of.is_empty() {
        [
            b"part of a combined allele: ",
            &variants(part_of, b", ")[..],
            phase,
        ]
        .concat()
    } else if !one.is_empty() {
        [
            b"possibly one allele with ",
            &variants(one, b", ")[..],
            b": check ClinVar for a combined record",
        ]
        .concat()
    } else {
        b".".to_vec()
    }
}

/// `chr1:10:C:T|chr1:15:G:A` as `chr1:10 C>T<sep>chr1:15 G>A`.
fn variants(v: &[u8], sep: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, x) in text::split(v, b'|').into_iter().enumerate() {
        if i > 0 {
            out.extend_from_slice(sep);
        }
        let f = text::split(x, b':');
        let g = |k| text::nth(&f, k);
        out.extend([g(1), b":", g(2), b" ", g(3), b">", g(4)].concat());
    }
    out
}

/// Source set by OwnGenome's chip-to-VCF converter, including older
/// files that retained only bcftools' converter command line.
pub fn array_source(header: &str) -> bool {
    matches!(
        header,
        "##source=OwnGenome-chip-to-vcf" | "##PGP_SOURCE=genotyping_array"
    ) || (header.starts_with("##bcftools_convertCommand=convert --tsv2vcf ")
        && header.contains("/raw/")
        && header.contains("_tsv2vcf.tsv"))
}

pub const ARRAY_REVIEW: &str = "Genotyping array call. Confirm with clinical testing";
pub const MISSING_READ_QUALITY: &str =
    "No genotype quality or read depth. Confirm with clinical testing";

/// A reason to keep a genotype available for review without counting it
/// as a read-supported clinical finding.
pub fn unverified_call(array: bool, has_gq: bool, has_dp: bool) -> Option<&'static str> {
    if array {
        Some(ARRAY_REVIEW)
    } else if !has_gq && !has_dp {
        Some(MISSING_READ_QUALITY)
    } else {
        None
    }
}

/// Step 06's call floor: a call with a GQ or DP below it is low confidence.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CallFloor {
    pub gq: f64,
    pub dp: f64,
}

impl Default for CallFloor {
    fn default() -> Self {
        CallFloor { gq: 30.0, dp: 10.0 }
    }
}

impl CallFloor {
    /// Takes the `GQ=` and `DP=` of a `##PGP_CALL_FLOOR=` header line (the
    /// first of each followed by digits); a value the line lacks stays.
    pub fn read_line(&mut self, line: &[u8]) {
        if let Some(v) = first_number(line, b"GQ=") {
            self.gq = v;
        }
        if let Some(v) = first_number(line, b"DP=") {
            self.dp = v;
        }
    }

    /// True when the GQ or the DP (digits, when the call has one) is below
    /// the floor.
    pub fn low(&self, gq: Option<&[u8]>, dp: Option<&[u8]>) -> bool {
        let below =
            |v: Option<&[u8]>, floor: f64| v.and_then(text::number).is_some_and(|x| x < floor);
        below(gq, self.gq) || below(dp, self.dp)
    }
}

/// The digits after the first `key` that has any.
fn first_number(line: &[u8], key: &[u8]) -> Option<f64> {
    memchr::memmem::find_iter(line, key).find_map(|at| {
        let rest = &line[at + key.len()..];
        let n = rest.iter().take_while(|c| c.is_ascii_digit()).count();
        (n > 0).then(|| text::number(&rest[..n])).flatten()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_review_status_has_its_stars() {
        let table: [(&[u8], u8); 9] = [
            (b"practice_guideline", 4),
            (b"reviewed_by_expert_panel", 3),
            (b"criteria_provided,_multiple_submitters,_no_conflicts", 2),
            (b"criteria_provided,_single_submitter", 1),
            (b"criteria_provided,_conflicting_classifications", 1),
            (b"criteria_provided,_conflicting_interpretations", 1),
            (b"no_assertion_criteria_provided", 0),
            (b"no_classification_provided", 0),
            (b"", 0),
        ];
        for (raw, stars) in table {
            assert_eq!(
                ReviewStatus::parse(raw).stars(),
                stars,
                "{}",
                String::from_utf8_lossy(raw)
            );
        }
    }

    #[test]
    fn genotypes_in_words() {
        assert_eq!(zygosity(b"1|0"), b"het");
        assert_eq!(zygosity(b"1/1"), b"hom");
        assert_eq!(
            zygosity(b"./1"),
            b"one copy, other copy not called ref (./1)"
        );
        assert_eq!(
            zygosity(b"1|."),
            b"one copy, other copy not called ref (1|.)"
        );
        assert_eq!(zygosity(b"0/."), b"0/.");
        assert_eq!(zygosity(b"1/2"), b"1/2");
    }

    #[test]
    fn a_haploid_call_on_one_copy_x_or_y_is_hemizygous() {
        // chrX and chrY outside the pseudoautosomal regions.
        assert_eq!(zygosity_at(b"chrX", b"101399747", b"1"), b"hemizygous");
        assert_eq!(zygosity_at(b"chrX", b"101399747", b"|1"), b"hemizygous");
        assert_eq!(zygosity_at(b"chrY", b"12000000", b"1"), b"hemizygous");
        // A reference or diploid call keeps its words; a diploid 1/1 needs
        // the sample's X copies (sex_chrom_words).
        assert_eq!(zygosity_at(b"chrX", b"101399747", b"0"), b"0");
        assert_eq!(zygosity_at(b"chrX", b"101399747", b"0/1"), b"het");
        assert_eq!(zygosity_at(b"chrX", b"101399747", b"1/1"), b"hom");
        // Inside a PAR, on chrM and on an autosome the GT is as written.
        assert_eq!(zygosity_at(b"chrX", b"100000", b"1"), b"1");
        assert_eq!(zygosity_at(b"chrM", b"3243", b"1"), b"1");
        assert_eq!(zygosity_at(b"chr1", b"100", b"1"), b"1");
    }

    #[test]
    fn a_hom_call_on_one_copy_x_or_y_follows_the_sample_x_copies() {
        let x = |pos, word: &[u8], c| sex_chrom_words(b"chrX", pos, word, c);
        assert_eq!(x(101_399_747, b"hom", SexCopies::One), b"hemizygous");
        assert_eq!(
            sex_chrom_words(b"chrY", 12_000_000, b"hom", SexCopies::One),
            b"hemizygous"
        );
        assert_eq!(x(101_399_747, b"hom", SexCopies::Two), b"hom");
        assert_eq!(
            x(101_399_747, b"hom", SexCopies::Unknown),
            b"no reference allele called (X and Y copies not known)"
        );
        assert_eq!(x(101_399_747, b"het", SexCopies::One), b"het");
        // A PAR, chrM and an autosome keep hom.
        assert_eq!(x(100_000, b"hom", SexCopies::One), b"hom");
        assert_eq!(
            sex_chrom_words(b"chrM", 3243, b"hom", SexCopies::One),
            b"hom"
        );
        assert_eq!(
            sex_chrom_words(b"chr1", 100, b"hom", SexCopies::One),
            b"hom"
        );
    }

    #[test]
    fn the_sample_x_copies_come_from_the_measure_then_the_declared_sex() {
        let of = |x, d| SexCopies::of(x, d, 0.3);
        assert_eq!(of(None, Some("male")), SexCopies::One);
        assert_eq!(of(None, Some("female")), SexCopies::Two);
        assert_eq!(of(None, None), SexCopies::Unknown);
        assert_eq!(of(Some(1.05), None), SexCopies::One);
        assert_eq!(of(Some(0.95), Some("female")), SexCopies::One);
        assert_eq!(of(Some(1.98), Some("female")), SexCopies::Two);
        // A sample called with haploid X but measured with two X.
        assert_eq!(of(Some(1.98), Some("male")), SexCopies::Unknown);
        assert_eq!(of(Some(1.5), Some("male")), SexCopies::Unknown);
    }

    #[test]
    fn notes_say_when_an_unphased_het_may_be_two_haplotypes() {
        let j = b"chr1:10:C:T|chr1:15:G:A";
        assert_eq!(
            combined_note(j, b"", b"", b"0/1"),
            b"combined allele of chr1:10 C>T + chr1:15 G>A; unphased, so the parts may sit on different haplotypes"
        );
        assert_eq!(
            combined_note(j, b"", b"", b"0|1"),
            b"combined allele of chr1:10 C>T + chr1:15 G>A"
        );
        assert_eq!(
            combined_note(b"", j, b"", b"01/1"),
            b"part of a combined allele: chr1:10 C>T, chr1:15 G>A"
        );
        assert_eq!(
            combined_note(b"", b"", b"x", b"0/1"),
            b"possibly one allele with x: >: check ClinVar for a combined record"
        );
        assert_eq!(combined_note(b"", b"", b"", b"0/1"), b".");
    }

    #[test]
    fn the_floor_line_and_low_confidence() {
        let mut f = CallFloor::default();
        f.read_line(b"##PGP_CALL_FLOOR=GQ=x,GQ=20,DP=8,HET_AB=0.2-0.8");
        assert_eq!(f, CallFloor { gq: 20.0, dp: 8.0 });
        assert!(f.low(Some(b"19"), None));
        assert!(!f.low(Some(b"20"), Some(b"8")));
        assert!(f.low(None, Some(b"7")));
        assert!(!f.low(None, None));
    }
}
