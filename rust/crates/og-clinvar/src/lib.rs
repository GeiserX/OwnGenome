//! Step 06's ClinVar screen: what OwnGenome itself decides about a hit.
//!
//! - [`ReviewStatus`]: ClinVar's review status and the one table that
//!   turns it into stars (4 practice guideline, 3 expert panel, 2 multiple
//!   submitters with no conflict, 1 single submitter or conflicting
//!   classifications, 0 anything else).
//! - [`zygosity`], [`combined_note`] and [`CallFloor`]: how a hit's genotype,
//!   its combined-allele tags and its call quality are worded.
//! - [`alt_reads`]: a call's alt reads from FORMAT/AD, with a caveat when
//!   their fraction is unlike an inherited call of its genotype.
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

/// The alt-read fraction step 23 expects of a heterozygous call (its
/// `HET_AB` default) and the least it expects of a homozygous one (`HOM_AB`).
pub const HET_AB: (f64, f64) = (0.2, 0.8);
pub const HOM_AB: f64 = 0.8;

/// The reads of a call from its FORMAT/AD: the reads of the ALT alleles and
/// of all alleles, and the caveat when the fraction is unlike an inherited
/// call of its genotype.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AltReads {
    pub alt: u64,
    pub total: u64,
    /// `None` when the fraction fits the genotype or the genotype is not a
    /// diploid het or hom.
    pub caveat: Option<String>,
}

/// The reads of a call with genotype `gt` and FORMAT/AD `ad`. `None` when
/// AD is absent, not all whole numbers, has no ALT value or sums to 0. A het
/// (one ALT copy) outside [`HET_AB`] or a hom (two) below [`HOM_AB`] gets a
/// caveat, the bounds step 23 applies to its own calls. The caveat never
/// says the call is acquired: the reads alone cannot tell a clone, a mosaic
/// and an artefact apart.
pub fn alt_reads(gt: &[u8], ad: &[u8]) -> Option<AltReads> {
    let depths: Vec<u64> = split_ad(ad)?;
    let total: u64 = depths.iter().sum();
    if total == 0 {
        return None;
    }
    let alt: u64 = depths[1..].iter().sum();
    let ab = alt as f64 / total as f64;
    let pct = (ab * 100.0).round() as u64;
    let caveat = match biallelic_diploid_alt_copies(gt) {
        Some(1) if ab < HET_AB.0 => Some(format!(
            "alt reads {alt} of {total} ({pct}%), fewer than the about half an inherited heterozygous variant gives: in blood or saliva DNA this can be a clone acquired with age (clonal haematopoiesis), mosaicism or a calling artefact; confirm in another tissue before reading it as inherited"
        )),
        Some(1) if ab > HET_AB.1 => Some(format!(
            "alt reads {alt} of {total} ({pct}%), more than the about half an inherited heterozygous variant gives: the call may be homozygous or an artefact; confirm with clinical testing"
        )),
        Some(2) if ab < HOM_AB => Some(format!(
            "alt reads {alt} of {total} ({pct}%), fewer than the nearly all an inherited homozygous variant gives: the call may be heterozygous, mosaic or an artefact; confirm with clinical testing"
        )),
        _ => None,
    };
    Some(AltReads { alt, total, caveat })
}

/// AD's values when there are two or more and all are whole numbers.
fn split_ad(ad: &[u8]) -> Option<Vec<u64>> {
    let parts: Vec<&[u8]> = ad.split(|&c| c == b',').collect();
    if parts.len() < 2 {
        return None;
    }
    parts
        .into_iter()
        .map(|p| {
            if text::is_digits(p) {
                std::str::from_utf8(p).ok()?.parse().ok()
            } else {
                None
            }
        })
        .collect()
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
    fn alt_reads_flag_a_fraction_unlike_the_genotype() {
        let caveat = |gt: &str, ad: &str| alt_reads(gt.as_bytes(), ad.as_bytes()).unwrap().caveat;
        // A het at 12% (a blood clone's fraction) is flagged, with the counts.
        let low = caveat("0/1", "88,12").unwrap();
        assert!(
            low.starts_with("alt reads 12 of 100 (12%), fewer than"),
            "{low}"
        );
        assert!(low.contains("clonal haematopoiesis"), "{low}");
        assert!(low.contains("confirm in another tissue"), "{low}");
        // A balanced het is not, phased or not; the bounds are inclusive.
        assert_eq!(caveat("0/1", "50,48"), None);
        assert_eq!(caveat("1|0", "20,20"), None);
        assert_eq!(caveat("0/1", "80,20"), None);
        assert_eq!(caveat("0/1", "20,80"), None);
        assert!(caveat("0/1", "81,19").is_some());
        assert!(caveat("0/1", "5,95").unwrap().contains("may be homozygous"));
        // A hom below 0.8 is flagged; at or above it is not.
        let hom = caveat("1/1", "30,10").unwrap();
        assert!(
            hom.starts_with("alt reads 10 of 40 (25%), fewer than"),
            "{hom}"
        );
        assert_eq!(caveat("1/1", "2,38"), None);
        // Other genotypes get the counts and no caveat.
        assert_eq!(caveat("1", "10,2"), None);
        assert_eq!(caveat("1/.", "10,2"), None);
        let r = alt_reads(b"0/1", b"88,12").unwrap();
        assert_eq!((r.alt, r.total), (12, 100));
    }

    #[test]
    fn alt_reads_need_a_readable_ad() {
        for ad in ["", ".", "12", "88,.", "0,0", "a,b", "-1,3"] {
            assert_eq!(alt_reads(b"0/1", ad.as_bytes()), None, "{ad}");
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
