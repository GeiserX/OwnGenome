//! SNVs in one codon, read together.
//!
//! VEP annotates each record alone, against the reference codon. This module
//! reads a VEP VCF, groups codons that hold two or more called SNVs, and
//! computes what applying only the listed substitutions to the reference codon
//! would spell beside the raw genotypes, caller phase sets, and fragment counts.
//! It never asserts which protein the person makes and never changes a VEP
//! annotation.
//!
//! VEP's `Codons` field gives the reference and alternate codon in transcript
//! direction (`aGc/aTc`), so codons on either strand or split across exons work
//! without external transcript sequences. Mitochondrial contigs, unsupported
//! reference `TGA` interpretations, and codons with two or more changes at the
//! same genomic base emit an explicit `not_read` row with empty amino-acid
//! fields.

use std::collections::HashMap;
use std::io::{BufRead, Write};

use crate::rank::{is_frequency, number};
use crate::{Gt, Header, Lines, Record, csq_field};

/// Fixed limit header comment written at the top of `<sample>_same_codon.tsv`.
pub const LIMIT_COMMENT: &str = "# Limit: missing calls, other changes in this codon, nearby insertions or deletions, and earlier frameshifts in the gene are not checked. Confirm before use.";

/// Prefix for an unavailable table header line (for example, when CSQ lacks `Codons`).
pub const UNAVAILABLE_PREFIX: &str = "#unavailable: ";

/// The 21 columns shared by writer (`og-bam`) and reader (`og-summary`).
pub const COLUMNS: [&str; 21] = [
    "SAMPLE",
    "GENE",
    "TRANSCRIPT",
    "CODON_POS",
    "REF_CODON",
    "REF_AA",
    "VARIANTS",
    "GENOTYPES",
    "PHASE_SETS",
    "CALLER_PHASE",
    "READ_COUNTS",
    "READS_NOTE",
    "COMBINED_CODON",
    "COMBINED_AA",
    "EFFECT",
    "EXCLUDED_IN_CODON",
    "LOWEST_AF",
    "FREQ_TIER",
    "IN_FILE_NOTE",
    "STATUS",
    "READING",
];

/// Fixed `READING` messages for `not_read` rows.
pub const NOT_READ_MITO: &str = "Not read: mitochondrial genetic code.";
pub const NOT_READ_TGA: &str = "Not read: unsupported reference TGA interpretation.";
pub const NOT_READ_SAME_BASE: &str = "Not read: two or more changes sit at the same base.";

/// Fixed `IN_FILE_NOTE` values when the VEP VCF itself holds another event in the codon.
pub const IN_FILE_INDEL: &str = "indel in codon in VCF";
pub const IN_FILE_MNV: &str = "multi-base substitution in codon in VCF";
pub const IN_FILE_MISSING: &str = "missing call in codon in VCF";
pub const IN_FILE_INDEL_MNV: &str = "indel and multi-base substitution in codon in VCF";
pub const IN_FILE_BOTH: &str = "indel and missing call in codon in VCF";
pub const IN_FILE_MNV_MISSING: &str = "multi-base substitution and missing call in codon in VCF";
pub const IN_FILE_ALL: &str = "indel, multi-base substitution and missing call in codon in VCF";

/// One called SNV that changes a codon.
#[derive(Debug, Clone, PartialEq)]
pub struct Snv {
    pub chrom: String,
    pub pos: i64,
    pub ref_: String,
    pub alt: String,
    pub gt: String,
    pub gt_parsed: Gt,
    pub ps: Option<String>,
    /// The highest population frequency over the record's entries, with the
    /// fields `og vcf csq-rank` uses.
    pub af: Option<f64>,
}

/// One SNV's change of the codon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Member {
    /// The place in [`Scan::snvs`].
    pub snv: usize,
    /// The base of the codon it changes, 0 to 2.
    pub at: usize,
    /// The new base, in the direction of the transcript.
    pub base: u8,
    pub consequence: String,
}

/// The transcript set a codon is read on, the preferred one first: the rule
/// of `og vcf csq-rank`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum TxSet {
    Mane,
    Canonical,
    Any,
}

impl TxSet {
    pub fn as_str(self) -> &'static str {
        match self {
            TxSet::Mane => "MANE",
            TxSet::Canonical => "CANONICAL",
            TxSet::Any => "ANY",
        }
    }
}

/// A codon of one transcript with two or more called SNVs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Group {
    pub gene: String,
    pub gene_key: String,
    pub transcript: String,
    pub set: TxSet,
    pub protein_position: u64,
    pub codon: [u8; 3],
    /// In the order of the VCF.
    pub members: Vec<Member>,
    /// Whether the VEP VCF itself carried an indel touching this codon.
    pub has_indel_in_vcf: bool,
    /// Whether the VEP VCF itself carried a same-length multi-base substitution touching this codon.
    pub has_mnv_in_vcf: bool,
    /// Whether the VEP VCF itself carried a missing/partial call in this codon.
    pub has_missing_in_vcf: bool,
}

/// What a VCF holds.
#[derive(Debug, Clone, PartialEq)]
pub struct Scan {
    pub snvs: Vec<Snv>,
    pub groups: Vec<Group>,
    /// Whether the CSQ has a frequency field at all.
    pub has_frequency: bool,
}

/// What the SNVs of a codon do together, against what VEP says of each.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Effect {
    /// The codon reads as one of the SNVs alone does.
    AsAlone,
    /// The reference amino acid, though an SNV alone changes it.
    AminoAcidRestored,
    /// An amino acid none of the SNVs gives alone.
    OtherAminoAcid,
    /// The reference stop stays a stop, though an SNV alone removes it.
    StopLossRemoved,
    /// An amino acid, though an SNV alone gives a stop.
    StopRemoved,
    /// The reference stop is lost, though no SNV alone removes it.
    StopLost,
    /// A stop none of the SNVs gives alone.
    StopGained,
}

impl Effect {
    pub fn as_str(self) -> &'static str {
        match self {
            Effect::AsAlone => "as_alone",
            Effect::AminoAcidRestored => "amino_acid_restored",
            Effect::OtherAminoAcid => "other_amino_acid",
            Effect::StopLossRemoved => "stop_loss_removed",
            Effect::StopRemoved => "stop_removed",
            Effect::StopLost => "stop_lost",
            Effect::StopGained => "stop_gained",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "as_alone" => Some(Self::AsAlone),
            "amino_acid_restored" => Some(Self::AminoAcidRestored),
            "other_amino_acid" => Some(Self::OtherAminoAcid),
            "stop_loss_removed" => Some(Self::StopLossRemoved),
            "stop_removed" => Some(Self::StopRemoved),
            "stop_lost" => Some(Self::StopLost),
            "stop_gained" => Some(Self::StopGained),
            _ => None,
        }
    }
}

/// Why a codon is emitted as `not_read` before any phase or translation step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NotReadReason {
    Mitochondrial,
    UnsupportedTga,
    SameCodonPosition,
}

impl NotReadReason {
    pub fn reading(self) -> &'static str {
        match self {
            Self::Mitochondrial => NOT_READ_MITO,
            Self::UnsupportedTga => NOT_READ_TGA,
            Self::SameCodonPosition => NOT_READ_SAME_BASE,
        }
    }

    pub fn parse_reading(s: &str) -> Option<Self> {
        match s {
            NOT_READ_MITO => Some(Self::Mitochondrial),
            NOT_READ_TGA => Some(Self::UnsupportedTga),
            NOT_READ_SAME_BASE => Some(Self::SameCodonPosition),
            _ => None,
        }
    }
}

/// Row status in `<sample>_same_codon.tsv`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Conditional,
    NotRead,
}

impl Status {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Conditional => "conditional",
            Self::NotRead => "not_read",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "conditional" => Some(Self::Conditional),
            "not_read" => Some(Self::NotRead),
            _ => None,
        }
    }
}

/// Classification of one called SNV's genotype.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AlleleCall {
    /// Single recorded alternate allele (`1`, `|1`, `/1`): copy count unresolved.
    LoneAlt,
    /// Complete diploid homozygous alternate (`1/1`, `1|1`).
    HomAlt,
    /// Complete diploid heterozygous (`0/1`, `1/0`, `0|1`, `1|0`).
    HetAlt { phased: bool, hap: Option<usize> },
    /// Half-called or other incomplete/non-diploid call containing ALT (`1/.`, `1|.`, `1/2`, ...).
    Incomplete { phased: bool, hap: Option<usize> },
}

fn classify_gt(gt: &Gt) -> Option<AlleleCall> {
    if !gt.alleles.contains(&Some(1)) {
        return None;
    }
    match gt.alleles.as_slice() {
        [Some(1)] => Some(AlleleCall::LoneAlt),
        [Some(1), Some(1)] => Some(AlleleCall::HomAlt),
        [Some(1), Some(0)] => Some(AlleleCall::HetAlt {
            phased: gt.phased,
            hap: gt.phased.then_some(0),
        }),
        [Some(0), Some(1)] => Some(AlleleCall::HetAlt {
            phased: gt.phased,
            hap: gt.phased.then_some(1),
        }),
        [Some(1), _] => Some(AlleleCall::Incomplete {
            phased: gt.phased,
            hap: gt.phased.then_some(0),
        }),
        [_, Some(1)] => Some(AlleleCall::Incomplete {
            phased: gt.phased,
            hap: gt.phased.then_some(1),
        }),
        _ => Some(AlleleCall::Incomplete {
            phased: false,
            hap: None,
        }),
    }
}

/// Whether `gt` is diploid homozygous alternate (`1/1` or `1|1`).
/// A lone `1` does NOT satisfy this predicate.
pub fn is_diploid_hom_alt(gt: &Gt) -> bool {
    matches!(gt.alleles.as_slice(), [Some(1), Some(1)])
}

/// Closed-vocabulary caller genotype/phase description for one pair of SNVs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairPhase {
    LoneBoth,
    LoneFirstSecondBoth,
    FirstBothLoneSecond,
    LoneFirstSecondOne,
    FirstOneLoneSecond,
    LoneFirstSecondIncomplete,
    FirstIncompleteLoneSecond,
    BothOnBoth,
    FirstBothSecondOne,
    FirstOneSecondBoth,
    FirstBothSecondIncomplete,
    FirstIncompleteSecondBoth,
    FirstIncompleteSamePhasedCopy,
    SecondIncompleteSamePhasedCopy,
    BothIncompleteSamePhasedCopy,
    FirstIncomplete,
    SecondIncomplete,
    BothIncomplete,
    SameCopy,
    OppositeCopies,
    NoSharedPhaseSet,
    Unphased,
}

impl PairPhase {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::LoneBoth => "lone_both",
            Self::LoneFirstSecondBoth => "lone_first_second_both",
            Self::FirstBothLoneSecond => "first_both_lone_second",
            Self::LoneFirstSecondOne => "lone_first_second_one",
            Self::FirstOneLoneSecond => "first_one_lone_second",
            Self::LoneFirstSecondIncomplete => "lone_first_second_incomplete",
            Self::FirstIncompleteLoneSecond => "first_incomplete_lone_second",
            Self::BothOnBoth => "both_on_both",
            Self::FirstBothSecondOne => "first_both_second_one",
            Self::FirstOneSecondBoth => "first_one_second_both",
            Self::FirstBothSecondIncomplete => "first_both_second_incomplete",
            Self::FirstIncompleteSecondBoth => "first_incomplete_second_both",
            Self::FirstIncompleteSamePhasedCopy => "first_incomplete_same_phased_copy",
            Self::SecondIncompleteSamePhasedCopy => "second_incomplete_same_phased_copy",
            Self::BothIncompleteSamePhasedCopy => "both_incomplete_same_phased_copy",
            Self::FirstIncomplete => "first_incomplete",
            Self::SecondIncomplete => "second_incomplete",
            Self::BothIncomplete => "both_incomplete",
            Self::SameCopy => "same_copy",
            Self::OppositeCopies => "opposite_copies",
            Self::NoSharedPhaseSet => "no_shared_phase_set",
            Self::Unphased => "unphased",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "lone_both" => Some(Self::LoneBoth),
            "lone_first_second_both" => Some(Self::LoneFirstSecondBoth),
            "first_both_lone_second" => Some(Self::FirstBothLoneSecond),
            "lone_first_second_one" => Some(Self::LoneFirstSecondOne),
            "first_one_lone_second" => Some(Self::FirstOneLoneSecond),
            "lone_first_second_incomplete" => Some(Self::LoneFirstSecondIncomplete),
            "first_incomplete_lone_second" => Some(Self::FirstIncompleteLoneSecond),
            "both_on_both" => Some(Self::BothOnBoth),
            "first_both_second_one" => Some(Self::FirstBothSecondOne),
            "first_one_second_both" => Some(Self::FirstOneSecondBoth),
            "first_both_second_incomplete" => Some(Self::FirstBothSecondIncomplete),
            "first_incomplete_second_both" => Some(Self::FirstIncompleteSecondBoth),
            "first_incomplete_same_phased_copy" => Some(Self::FirstIncompleteSamePhasedCopy),
            "second_incomplete_same_phased_copy" => Some(Self::SecondIncompleteSamePhasedCopy),
            "both_incomplete_same_phased_copy" => Some(Self::BothIncompleteSamePhasedCopy),
            "first_incomplete" => Some(Self::FirstIncomplete),
            "second_incomplete" => Some(Self::SecondIncomplete),
            "both_incomplete" => Some(Self::BothIncomplete),
            "same_copy" => Some(Self::SameCopy),
            "opposite_copies" => Some(Self::OppositeCopies),
            "no_shared_phase_set" => Some(Self::NoSharedPhaseSet),
            "unphased" => Some(Self::Unphased),
            _ => None,
        }
    }

    /// Plain-language sentence for reports and live display.
    pub fn sentence(self, shared_ps: Option<&str>) -> String {
        let ps = shared_ps.map_or(String::new(), |p| format!(" (PS={p})"));
        match self {
            Self::LoneBoth => {
                "Each genotype records one alternate allele. The number of copies is unresolved."
                    .to_owned()
            }
            Self::LoneFirstSecondBoth => {
                "The first genotype records one alternate allele (number of copies unresolved) and the second is called on both copies."
                    .to_owned()
            }
            Self::FirstBothLoneSecond => {
                "The first change is called on both copies and the second genotype records one alternate allele (number of copies unresolved)."
                    .to_owned()
            }
            Self::LoneFirstSecondOne => {
                "The first genotype records one alternate allele (number of copies unresolved) and the second is called on one copy."
                    .to_owned()
            }
            Self::FirstOneLoneSecond => {
                "The first change is called on one copy and the second genotype records one alternate allele (number of copies unresolved)."
                    .to_owned()
            }
            Self::LoneFirstSecondIncomplete => {
                "The first genotype records one alternate allele (number of copies unresolved) and the second genotype is incomplete."
                    .to_owned()
            }
            Self::FirstIncompleteLoneSecond => {
                "The first genotype is incomplete and the second genotype records one alternate allele (number of copies unresolved)."
                    .to_owned()
            }
            Self::BothOnBoth => "Both changes are called on both copies.".to_owned(),
            Self::FirstBothSecondOne => {
                "The first change is called on both copies and the second on one.".to_owned()
            }
            Self::FirstOneSecondBoth => {
                "The first change is called on one copy and the second on both.".to_owned()
            }
            Self::FirstBothSecondIncomplete => {
                "The first change is called on both copies and the second genotype is incomplete."
                    .to_owned()
            }
            Self::FirstIncompleteSecondBoth => {
                "The first genotype is incomplete and the second change is called on both copies."
                    .to_owned()
            }
            Self::FirstIncompleteSamePhasedCopy => format!(
                "The first genotype is incomplete and both alternate alleles are recorded together on one phased copy{ps}."
            ),
            Self::SecondIncompleteSamePhasedCopy => format!(
                "The second genotype is incomplete and both alternate alleles are recorded together on one phased copy{ps}."
            ),
            Self::BothIncompleteSamePhasedCopy => format!(
                "Both genotypes are incomplete and both alternate alleles are recorded together on one phased copy{ps}."
            ),
            Self::FirstIncomplete => "The first genotype is incomplete.".to_owned(),
            Self::SecondIncomplete => "The second genotype is incomplete.".to_owned(),
            Self::BothIncomplete => "Both genotypes are incomplete.".to_owned(),
            Self::SameCopy => format!("The caller places these changes on the same copy{ps}."),
            Self::OppositeCopies => format!(
                "The caller places these changes on opposite copies{ps}, so this combination disagrees with the calls."
            ),
            Self::NoSharedPhaseSet => {
                "No shared phase set is available for this pair.".to_owned()
            }
            Self::Unphased => {
                "The caller does not say whether these changes share a copy.".to_owned()
            }
        }
    }
}

/// Classify a pair of called SNVs according to the six precedence rules and
/// lone-allele handling.
pub fn classify_pair(
    a_gt: &Gt,
    a_ps: Option<&str>,
    b_gt: &Gt,
    b_ps: Option<&str>,
) -> Option<PairPhase> {
    let a = classify_gt(a_gt)?;
    let b = classify_gt(b_gt)?;
    let shared_ps = match (a_ps, b_ps) {
        (Some(pa), Some(pb)) if pa == pb => Some(pa),
        _ => None,
    };
    use AlleleCall::*;
    Some(match (a, b) {
        // Lone allele precedence: never guess copy count.
        (LoneAlt, LoneAlt) => PairPhase::LoneBoth,
        (LoneAlt, HomAlt) => PairPhase::LoneFirstSecondBoth,
        (HomAlt, LoneAlt) => PairPhase::FirstBothLoneSecond,
        (LoneAlt, HetAlt { .. }) => PairPhase::LoneFirstSecondOne,
        (HetAlt { .. }, LoneAlt) => PairPhase::FirstOneLoneSecond,
        (LoneAlt, Incomplete { .. }) => PairPhase::LoneFirstSecondIncomplete,
        (Incomplete { .. }, LoneAlt) => PairPhase::FirstIncompleteLoneSecond,

        // Homozygous precedence (rules 1 and 5): separator and PS do not override.
        (HomAlt, HomAlt) => PairPhase::BothOnBoth,
        (HomAlt, HetAlt { .. }) => PairPhase::FirstBothSecondOne,
        (HetAlt { .. }, HomAlt) => PairPhase::FirstOneSecondBoth,
        (HomAlt, Incomplete { .. }) => PairPhase::FirstBothSecondIncomplete,
        (Incomplete { .. }, HomAlt) => PairPhase::FirstIncompleteSecondBoth,

        // Incomplete precedence (rules 2, 3, and 4).
        (
            Incomplete {
                phased: true,
                hap: Some(ha),
            },
            HetAlt {
                phased: true,
                hap: Some(hb),
            },
        ) if shared_ps.is_some() && ha == hb => PairPhase::FirstIncompleteSamePhasedCopy,
        (
            HetAlt {
                phased: true,
                hap: Some(ha),
            },
            Incomplete {
                phased: true,
                hap: Some(hb),
            },
        ) if shared_ps.is_some() && ha == hb => PairPhase::SecondIncompleteSamePhasedCopy,
        (
            Incomplete {
                phased: true,
                hap: Some(ha),
            },
            Incomplete {
                phased: true,
                hap: Some(hb),
            },
        ) if shared_ps.is_some() && ha == hb => PairPhase::BothIncompleteSamePhasedCopy,
        (Incomplete { .. }, Incomplete { .. }) => PairPhase::BothIncomplete,
        (Incomplete { .. }, _) => PairPhase::FirstIncomplete,
        (_, Incomplete { .. }) => PairPhase::SecondIncomplete,

        // Heterozygous + heterozygous (rule 6 and same/opposite/unphased).
        (
            HetAlt {
                phased: true,
                hap: Some(ha),
            },
            HetAlt {
                phased: true,
                hap: Some(hb),
            },
        ) => {
            if shared_ps.is_some() {
                if ha == hb {
                    PairPhase::SameCopy
                } else {
                    PairPhase::OppositeCopies
                }
            } else {
                PairPhase::NoSharedPhaseSet
            }
        }
        (HetAlt { .. }, HetAlt { .. }) => PairPhase::Unphased,
    })
}

/// Format the `CALLER_PHASE` TSV field for 2 or 3 SNVs.
pub fn format_caller_phase(snvs: &[(&Gt, Option<&str>)]) -> Option<String> {
    match snvs {
        [a, b] => Some(classify_pair(a.0, a.1, b.0, b.1)?.as_str().to_owned()),
        [a, b, c] => {
            let p12 = classify_pair(a.0, a.1, b.0, b.1)?;
            let p13 = classify_pair(a.0, a.1, c.0, c.1)?;
            let p23 = classify_pair(b.0, b.1, c.0, c.1)?;
            Some(format!(
                "1+2={}, 1+3={}, 2+3={}",
                p12.as_str(),
                p13.as_str(),
                p23.as_str()
            ))
        }
        _ => None,
    }
}

/// Fragment 4-tuple `(both, first_only, second_only, neither)` for one pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadQuad {
    pub both: u64,
    pub first_only: u64,
    pub second_only: u64,
    pub neither: u64,
}

impl ReadQuad {
    pub fn total(self) -> u64 {
        self.both + self.first_only + self.second_only + self.neither
    }

    pub fn format(self) -> String {
        format!(
            "{}/{}/{}/{}",
            self.both, self.first_only, self.second_only, self.neither
        )
    }

    pub fn parse(s: &str) -> Option<Self> {
        let mut parts = s.split('/');
        let both = parts.next()?.parse::<u64>().ok()?;
        let first_only = parts.next()?.parse::<u64>().ok()?;
        let second_only = parts.next()?.parse::<u64>().ok()?;
        let neither = parts.next()?.parse::<u64>().ok()?;
        if parts.next().is_some() {
            return None;
        }
        Some(Self {
            both,
            first_only,
            second_only,
            neither,
        })
    }
}

/// Parsed variant entry from `VARIANTS` or `EXCLUDED_IN_CODON`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RowVariant {
    pub chrom: String,
    pub pos: u64,
    pub ref_: u8,
    pub alt: u8,
}

impl RowVariant {
    pub fn format(&self) -> String {
        format!(
            "{}:{} {}>{}",
            self.chrom, self.pos, self.ref_ as char, self.alt as char
        )
    }

    pub fn parse(s: &str) -> Option<Self> {
        let (place, change) = s.split_once(' ')?;
        let (chrom, pos) = place.split_once(':')?;
        let (r, a) = change.split_once('>')?;
        if !is_name(chrom) {
            return None;
        }
        let pos = parse_positive(pos)?;
        let ref_ = parse_base(r)?;
        let alt = parse_base(a)?;
        if ref_ == alt {
            return None;
        }
        Some(Self {
            chrom: chrom.to_owned(),
            pos,
            ref_,
            alt,
        })
    }
}

/// Excluded third SNV recorded on a kept 2-SNV row of a 3-SNV codon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExcludedSnv {
    pub variant: RowVariant,
    pub gt: String,
}

impl ExcludedSnv {
    pub fn format(&self) -> String {
        format!("{} ({})", self.variant.format(), self.gt)
    }

    pub fn parse(s: &str) -> Option<Self> {
        let s = s.strip_suffix(')')?;
        let (var_part, gt_part) = s.rsplit_once(" (")?;
        let variant = RowVariant::parse(var_part)?;
        let gt = Gt::parse(gt_part.as_bytes()).filter(|g| gt_text(g) == gt_part)?;
        if !gt.alleles.contains(&Some(1)) || is_diploid_hom_alt(&gt) {
            return None;
        }
        Some(Self {
            variant,
            gt: gt_part.to_owned(),
        })
    }
}

/// One row of `<sample>_same_codon.tsv`, shared between writer and reader.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CodonRow {
    pub sample: String,
    pub gene: String,
    pub transcript: String,
    pub codon_pos: u64,
    pub ref_codon: [u8; 3],
    pub ref_aa: String,
    pub variants: Vec<RowVariant>,
    pub genotypes: Vec<String>,
    pub phase_sets: Vec<Option<String>>,
    pub caller_phase: String,
    pub read_counts: String,
    pub reads_note: String,
    pub combined_codon: String,
    pub combined_aa: String,
    pub effect: Option<Effect>,
    pub excluded_in_codon: Option<ExcludedSnv>,
    pub lowest_af: String,
    pub freq_tier: String,
    pub in_file_note: String,
    pub status: Status,
    pub reading: String,
}

/// Parsed content of `<sample>_same_codon.tsv`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Table {
    Unavailable(String),
    Rows(Vec<CodonRow>),
}

const BASES: &[u8; 4] = b"TCAG";
/// The standard genetic code, the bases in the order of [`BASES`].
const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

/// The amino acid (one letter, `*` for a stop) of a codon in upper case.
pub fn translate(codon: [u8; 3]) -> Option<u8> {
    codon
        .iter()
        .try_fold(0, |n, b| Some(n * 4 + BASES.iter().position(|x| x == b)?))
        .map(|n| CODE[n])
}

/// The three-letter name HGVS uses.
fn three(aa: u8) -> &'static str {
    match aa {
        b'A' => "Ala",
        b'R' => "Arg",
        b'N' => "Asn",
        b'D' => "Asp",
        b'C' => "Cys",
        b'Q' => "Gln",
        b'E' => "Glu",
        b'G' => "Gly",
        b'H' => "His",
        b'I' => "Ile",
        b'L' => "Leu",
        b'K' => "Lys",
        b'M' => "Met",
        b'F' => "Phe",
        b'P' => "Pro",
        b'S' => "Ser",
        b'T' => "Thr",
        b'W' => "Trp",
        b'Y' => "Tyr",
        b'V' => "Val",
        _ => "Ter",
    }
}

/// Plain-language amino acid name used in `REF_AA`, `COMBINED_AA`, and `READING`
/// (`stop` for `*`, standard three-letter code otherwise).
pub fn aa_name(aa: u8) -> &'static str {
    if aa == b'*' { "stop" } else { three(aa) }
}

/// Plain reference-transcript calculation sentence for 2 or 3 substitutions.
pub fn format_reading(
    n_changes: usize,
    ref_codon: [u8; 3],
    combined_codon: [u8; 3],
) -> Option<String> {
    let count_word = match n_changes {
        2 => "two",
        3 => "three",
        _ => return None,
    };
    let ref_aa = aa_name(translate(ref_codon)?);
    let comb_aa = aa_name(translate(combined_codon)?);
    let ref_s = std::str::from_utf8(&ref_codon).ok()?;
    let comb_s = std::str::from_utf8(&combined_codon).ok()?;
    Some(format!(
        "Applying only these {count_word} substitutions to the reference codon gives {comb_s} ({comb_aa}) from {ref_s} ({ref_aa})."
    ))
}

impl Group {
    /// The codon with the changes of `members`.
    pub fn with(&self, members: &[usize]) -> [u8; 3] {
        let mut codon = self.codon;
        for &m in members {
            codon[self.members[m].at] = self.members[m].base;
        }
        codon
    }

    /// Whether this codon must be emitted as a single `not_read` row before
    /// any phase or translation step.
    pub fn not_read_reason(&self, snvs: &[Snv]) -> Option<NotReadReason> {
        let first = self.members.first()?;
        if is_mitochondrial(&snvs[first.snv].chrom) {
            return Some(NotReadReason::Mitochondrial);
        }
        if self.codon == *b"TGA" {
            let all_stop = self.members.iter().all(|m| {
                m.consequence.contains("stop_lost") || m.consequence.contains("stop_retained")
            });
            if !all_stop {
                return Some(NotReadReason::UnsupportedTga);
            }
        }
        if self.members.len() > 3 {
            return Some(NotReadReason::SameCodonPosition);
        }
        let mut seen_at = [false; 3];
        for (i, m) in self.members.iter().enumerate() {
            if std::mem::replace(&mut seen_at[m.at], true) {
                return Some(NotReadReason::SameCodonPosition);
            }
            let pos_i = snvs[m.snv].pos;
            if self.members[i + 1..]
                .iter()
                .any(|o| snvs[o.snv].pos == pos_i)
            {
                return Some(NotReadReason::SameCodonPosition);
            }
        }
        None
    }

    /// Subsets to emit for a readable codon (2 or 3 distinct-base SNVs):
    /// `(included_member_indices, excluded_member_index)`.
    /// For 3 SNVs, emits the triple row plus every pair whose excluded third
    /// SNV is NOT diploid `1/1` or `1|1` (lone `1` does NOT suppress a pair).
    pub fn subsets(&self, snvs: &[Snv]) -> Vec<(Vec<usize>, Option<usize>)> {
        match self.members.len() {
            2 => vec![(vec![0, 1], None)],
            3 => {
                let mut out = Vec::with_capacity(4);
                for (pair, excl) in [([0, 1], 2usize), ([0, 2], 1), ([1, 2], 0)] {
                    let excl_snv = &snvs[self.members[excl].snv];
                    if !is_diploid_hom_alt(&excl_snv.gt_parsed) {
                        out.push((pair.to_vec(), Some(excl)));
                    }
                }
                out.push((vec![0, 1, 2], None));
                out
            }
            _ => Vec::new(),
        }
    }

    /// In-file fact note for this codon (from the VEP VCF itself).
    pub fn in_file_note(&self, snvs: &[Snv]) -> &'static str {
        let missing = self.has_missing_in_vcf
            || self
                .members
                .iter()
                .any(|m| snvs[m.snv].gt_parsed.alleles.contains(&None));
        match (self.has_indel_in_vcf, self.has_mnv_in_vcf, missing) {
            (true, true, true) => IN_FILE_ALL,
            (true, true, false) => IN_FILE_INDEL_MNV,
            (true, false, true) => IN_FILE_BOTH,
            (true, false, false) => IN_FILE_INDEL,
            (false, true, true) => IN_FILE_MNV_MISSING,
            (false, true, false) => IN_FILE_MNV,
            (false, false, true) => IN_FILE_MISSING,
            (false, false, false) => ".",
        }
    }

    /// The effect of `members` on one copy, against each of them alone.
    pub fn effect(&self, members: &[usize]) -> Option<Effect> {
        let reference = translate(self.codon)?;
        let together = translate(self.with(members))?;
        let alone: Vec<u8> = members
            .iter()
            .map(|&m| translate(self.with(&[m])))
            .collect::<Option<_>>()?;
        let says = |what: &str| {
            members
                .iter()
                .any(|&m| self.members[m].consequence.contains(what))
        };
        // Any change of a start codon loses it, alone or together.
        if says("start_lost") {
            return Some(Effect::AsAlone);
        }
        let stop = |aa: u8| aa == b'*';
        if stop(reference) {
            // TGA without stop annotations is handled as not_read before translation.
            if self.codon == *b"TGA" && !says("stop_lost") && !says("stop_retained") {
                return None;
            }
            // Lost together and by one alone is one effect, whatever amino acid
            // stands in its place.
            let lost_alone = alone.iter().any(|&a| !stop(a));
            return Some(match (lost_alone, stop(together)) {
                (true, true) => Effect::StopLossRemoved,
                (false, false) => Effect::StopLost,
                _ => Effect::AsAlone,
            });
        }
        let stop_alone = alone.iter().any(|&a| stop(a));
        Some(match (stop_alone, stop(together)) {
            (false, true) => Effect::StopGained,
            (true, false) => Effect::StopRemoved,
            (true, true) => Effect::AsAlone,
            (false, false) if together == reference => {
                if alone.iter().all(|&a| a == reference) {
                    Effect::AsAlone
                } else {
                    Effect::AminoAcidRestored
                }
            }
            (false, false) if alone.contains(&together) => Effect::AsAlone,
            (false, false) => Effect::OtherAminoAcid,
        })
    }

    /// All distinct-base pairs in this codon that need fragment counts when a
    /// BAM is provided (includes homozygous pairs too).
    pub fn all_pairs(&self, snvs: &[Snv]) -> Vec<(usize, usize)> {
        if self.not_read_reason(snvs).is_some() {
            return Vec::new();
        }
        let mut out = Vec::new();
        for i in 0..self.members.len() {
            for j in i + 1..self.members.len() {
                out.push((i, j));
            }
        }
        out
    }
}

impl CodonRow {
    pub fn chrom(&self) -> &str {
        self.variants.first().map_or("", |v| v.chrom.as_str())
    }

    pub fn variants_text(&self) -> String {
        self.variants
            .iter()
            .map(RowVariant::format)
            .collect::<Vec<_>>()
            .join(" + ")
    }

    pub fn genotypes_text(&self) -> String {
        self.genotypes.join(" + ")
    }

    pub fn phase_sets_text(&self) -> String {
        self.phase_sets
            .iter()
            .map(|p| p.as_deref().unwrap_or("."))
            .collect::<Vec<_>>()
            .join(" + ")
    }

    pub fn ref_codon_text(&self) -> String {
        String::from_utf8_lossy(&self.ref_codon).into_owned()
    }

    /// Plain-language genotype and caller-phase sentences for reports and live display.
    pub fn caller_phase_sentences(&self) -> String {
        if self.status != Status::Conditional {
            return String::new();
        }
        let shared = |i: usize, j: usize| -> Option<&str> {
            match (
                self.phase_sets.get(i).and_then(Option::as_deref),
                self.phase_sets.get(j).and_then(Option::as_deref),
            ) {
                (Some(a), Some(b)) if a == b => Some(a),
                _ => None,
            }
        };
        match self.variants.len() {
            2 => PairPhase::parse(&self.caller_phase)
                .map(|p| p.sentence(shared(0, 1)))
                .unwrap_or_default(),
            3 => {
                let mut out = Vec::with_capacity(3);
                for ((part, (i, j)), label) in self
                    .caller_phase
                    .split(", ")
                    .zip([(0, 1), (0, 2), (1, 2)])
                    .zip(["1+2", "1+3", "2+3"])
                {
                    if let Some(code) = part.strip_prefix(&format!("{label}="))
                        && let Some(p) = PairPhase::parse(code)
                    {
                        out.push(format!("Pair {label}: {}", p.sentence(shared(i, j))));
                    }
                }
                out.join(" ")
            }
            _ => String::new(),
        }
    }

    /// Plain-language fragment display distinguishing `0/0/0/0` from no BAM.
    /// Never echoes arbitrary `READS_NOTE` text into reports.
    pub fn read_display(&self) -> String {
        if self.status != Status::Conditional {
            return ".".to_owned();
        }
        if self.read_counts == "." {
            if self.reads_note.starts_with("no BAM") {
                "not checked (no BAM)".to_owned()
            } else if self.reads_note.starts_with("the BAM has no contig ") {
                "not checked (contig absent in BAM)".to_owned()
            } else {
                "not checked (reads skipped)".to_owned()
            }
        } else if self.is_zero_qualifying_reads() {
            format!("{} (0 qualifying fragments)", self.read_counts)
        } else {
            self.read_counts.clone()
        }
    }

    fn is_zero_qualifying_reads(&self) -> bool {
        if self.variants.len() == 2 {
            ReadQuad::parse(&self.read_counts).is_some_and(|q| q.total() == 0)
        } else if self.variants.len() == 3 {
            self.read_counts
                .split(", ")
                .filter_map(|p| p.split_once('=').map(|(_, v)| v))
                .all(|v| ReadQuad::parse(v).is_some_and(|q| q.total() == 0))
        } else {
            false
        }
    }

    pub fn cells(&self) -> [String; 21] {
        [
            self.sample.clone(),
            self.gene.clone(),
            self.transcript.clone(),
            self.codon_pos.to_string(),
            self.ref_codon_text(),
            self.ref_aa.clone(),
            self.variants_text(),
            self.genotypes_text(),
            self.phase_sets_text(),
            self.caller_phase.clone(),
            self.read_counts.clone(),
            self.reads_note.clone(),
            self.combined_codon.clone(),
            self.combined_aa.clone(),
            self.effect
                .map_or(".".to_owned(), |e| e.as_str().to_owned()),
            self.excluded_in_codon
                .as_ref()
                .map_or(".".to_owned(), ExcludedSnv::format),
            self.lowest_af.clone(),
            self.freq_tier.clone(),
            self.in_file_note.clone(),
            self.status.as_str().to_owned(),
            self.reading.clone(),
        ]
    }

    pub fn format_line(&self) -> String {
        self.cells().join("\t")
    }

    /// Parse and strictly validate one TSV row.
    pub fn parse_line(line: &str) -> Result<Self, String> {
        if line.chars().any(|c| c != '\t' && c.is_control()) {
            return Err("control character in row".to_owned());
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != COLUMNS.len() {
            return Err(format!("{} columns instead of {}", f.len(), COLUMNS.len()));
        }
        let sample = f[0];
        let gene = f[1];
        let transcript = f[2];
        if sample.is_empty() || !is_name(gene) || !is_name(transcript) {
            return Err("empty sample, gene or transcript".to_owned());
        }
        let codon_pos =
            parse_positive(f[3]).ok_or_else(|| "a non-numeric codon position".to_owned())?;
        let ref_codon = parse_codon(f[4]).ok_or_else(|| "an invalid reference codon".to_owned())?;
        let status = Status::parse(f[19]).ok_or_else(|| "an unknown status".to_owned())?;

        // Parse VARIANTS, GENOTYPES, PHASE_SETS.
        let mut variants = Vec::new();
        let mut genotypes = Vec::new();
        let mut gts = Vec::new();
        let mut phase_sets = Vec::new();
        let mut var_it = f[6].split(" + ");
        let mut gt_it = f[7].split(" + ");
        let mut ps_it = f[8].split(" + ");
        for v_str in &mut var_it {
            let v = RowVariant::parse(v_str).ok_or_else(|| "an unreadable variant".to_owned())?;
            let g_str = gt_it
                .next()
                .ok_or_else(|| "fewer genotypes than variants".to_owned())?;
            let gt = Gt::parse(g_str.as_bytes())
                .filter(|g| gt_text(g) == g_str && g.alleles.contains(&Some(1)))
                .ok_or_else(|| "an invalid genotype".to_owned())?;
            let p_str = ps_it
                .next()
                .ok_or_else(|| "fewer phase sets than variants".to_owned())?;
            if p_str.is_empty() || p_str.contains(char::is_whitespace) {
                return Err("an invalid phase set".to_owned());
            }
            if let Some(first) = variants.first()
                && first_chrom_differs(first, &v)
            {
                return Err("variants on different contigs".to_owned());
            }
            if variants
                .iter()
                .any(|o: &RowVariant| o.pos == v.pos && o.alt == v.alt)
            {
                return Err("duplicate variant in row".to_owned());
            }
            variants.push(v);
            genotypes.push(g_str.to_owned());
            gts.push(gt);
            phase_sets.push((p_str != ".").then(|| p_str.to_owned()));
        }
        if variants.len() < 2 || gt_it.next().is_some() || ps_it.next().is_some() {
            return Err("mismatched variant, genotype or phase-set count".to_owned());
        }

        // Frequency fields.
        let lowest_af = f[16];
        let freq_tier = f[17];
        if !valid_frequency(lowest_af, freq_tier) {
            return Err("invalid frequency or frequency tier".to_owned());
        }

        // In-file note.
        let in_file_note = f[18];
        if !matches!(
            in_file_note,
            "." | IN_FILE_INDEL
                | IN_FILE_MNV
                | IN_FILE_MISSING
                | IN_FILE_INDEL_MNV
                | IN_FILE_BOTH
                | IN_FILE_MNV_MISSING
                | IN_FILE_ALL
        ) {
            return Err("unknown in-file note".to_owned());
        }

        let ref_aa = f[5];
        let caller_phase = f[9];
        let read_counts = f[10];
        let reads_note = f[11];
        let combined_codon = f[12];
        let combined_aa = f[13];
        let effect_str = f[14];
        let excluded_str = f[15];
        let reading = f[20];

        let (effect, excluded_in_codon) = match status {
            Status::NotRead => {
                let reason = NotReadReason::parse_reading(reading)
                    .ok_or_else(|| "unknown not_read reading".to_owned())?;
                if ref_aa != "."
                    || caller_phase != "."
                    || read_counts != "."
                    || reads_note != "."
                    || combined_codon != "."
                    || combined_aa != "."
                    || effect_str != "."
                    || excluded_str != "."
                {
                    return Err("non-empty fields on a not_read row".to_owned());
                }
                match reason {
                    NotReadReason::Mitochondrial => {
                        if !is_mitochondrial(&variants[0].chrom) {
                            return Err("mitochondrial not_read row on nuclear contig".to_owned());
                        }
                    }
                    NotReadReason::UnsupportedTga => {
                        if ref_codon != *b"TGA" {
                            return Err("unsupported TGA not_read row on non-TGA codon".to_owned());
                        }
                    }
                    NotReadReason::SameCodonPosition => {
                        let dup_pos = variants
                            .iter()
                            .enumerate()
                            .any(|(i, a)| variants[i + 1..].iter().any(|b| b.pos == a.pos));
                        if variants.len() <= 3 && !dup_pos {
                            return Err("same-base not_read row without shared position".to_owned());
                        }
                    }
                }
                (None, None)
            }
            Status::Conditional => {
                if is_mitochondrial(&variants[0].chrom) {
                    return Err("conditional row on mitochondrial contig".to_owned());
                }
                if variants.len() != 2 && variants.len() != 3 {
                    return Err("conditional row must list 2 or 3 variants".to_owned());
                }
                for (i, a) in variants.iter().enumerate() {
                    if variants[i + 1..].iter().any(|b| b.pos == a.pos) {
                        return Err("conditional row has two variants at the same base".to_owned());
                    }
                }
                let expected_ref_aa = translate(ref_codon)
                    .map(aa_name)
                    .ok_or_else(|| "untranslatable reference codon".to_owned())?;
                if ref_aa != expected_ref_aa {
                    return Err("REF_AA does not match REF_CODON".to_owned());
                }
                let comb = parse_codon(combined_codon)
                    .ok_or_else(|| "invalid COMBINED_CODON".to_owned())?;
                let expected_comb_aa = translate(comb)
                    .map(aa_name)
                    .ok_or_else(|| "untranslatable combined codon".to_owned())?;
                if combined_aa != expected_comb_aa {
                    return Err("COMBINED_AA does not match COMBINED_CODON".to_owned());
                }
                let effect =
                    Effect::parse(effect_str).ok_or_else(|| "invalid EFFECT".to_owned())?;
                let expected_reading = format_reading(variants.len(), ref_codon, comb)
                    .ok_or_else(|| "cannot format reading".to_owned())?;
                if reading != expected_reading {
                    return Err("READING does not match codon calculation".to_owned());
                }

                // Recompute expected CALLER_PHASE from GENOTYPES + PHASE_SETS.
                let pairs_input: Vec<(&Gt, Option<&str>)> = gts
                    .iter()
                    .zip(&phase_sets)
                    .map(|(g, p)| (g, p.as_deref()))
                    .collect();
                let expected_cp = format_caller_phase(&pairs_input)
                    .ok_or_else(|| "cannot classify caller phase".to_owned())?;
                if caller_phase != expected_cp {
                    return Err("CALLER_PHASE does not match genotypes and phase sets".to_owned());
                }

                // Validate READ_COUNTS and READS_NOTE consistency.
                if read_counts == "." {
                    if reads_note.is_empty() || reads_note == "." {
                        return Err("missing READS_NOTE when READ_COUNTS is '.'".to_owned());
                    }
                } else {
                    if reads_note != "." {
                        return Err("non-empty READS_NOTE with numeric READ_COUNTS".to_owned());
                    }
                    if !valid_read_counts(read_counts, variants.len()) {
                        return Err("invalid READ_COUNTS format".to_owned());
                    }
                }

                // Validate EXCLUDED_IN_CODON.
                let excluded = if excluded_str == "." {
                    None
                } else {
                    if variants.len() != 2 {
                        return Err("EXCLUDED_IN_CODON is only valid on 2-SNV rows".to_owned());
                    }
                    let ex = ExcludedSnv::parse(excluded_str)
                        .ok_or_else(|| "invalid EXCLUDED_IN_CODON".to_owned())?;
                    if ex.variant.chrom != variants[0].chrom
                        || variants.iter().any(|v| v.pos == ex.variant.pos)
                    {
                        return Err("EXCLUDED_IN_CODON conflicts with row variants".to_owned());
                    }
                    Some(ex)
                };

                // Cross-check that VARIANTS (and EXCLUDED_IN_CODON) transform REF_CODON
                // into COMBINED_CODON and give EFFECT on forward or reverse strand.
                if !variants_match_codon(
                    codon_pos,
                    ref_codon,
                    &variants,
                    excluded.as_ref().map(|e| &e.variant),
                    comb,
                    effect,
                ) {
                    return Err(
                        "a codon, protein change or effect its variants do not give".to_owned()
                    );
                }

                (Some(effect), excluded)
            }
        };

        Ok(Self {
            sample: sample.to_owned(),
            gene: gene.to_owned(),
            transcript: transcript.to_owned(),
            codon_pos,
            ref_codon,
            ref_aa: ref_aa.to_owned(),
            variants,
            genotypes,
            phase_sets,
            caller_phase: caller_phase.to_owned(),
            read_counts: read_counts.to_owned(),
            reads_note: reads_note.to_owned(),
            combined_codon: combined_codon.to_owned(),
            combined_aa: combined_aa.to_owned(),
            effect,
            excluded_in_codon,
            lowest_af: lowest_af.to_owned(),
            freq_tier: freq_tier.to_owned(),
            in_file_note: in_file_note.to_owned(),
            status,
            reading: reading.to_owned(),
        })
    }
}

fn first_chrom_differs(a: &RowVariant, b: &RowVariant) -> bool {
    a.chrom != b.chrom
}

fn parse_positive(s: &str) -> Option<u64> {
    if s.is_empty() || s.starts_with('0') || !s.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse::<u64>().ok()
}

fn parse_base(s: &str) -> Option<u8> {
    match s.as_bytes() {
        [b] if BASES.contains(b) => Some(*b),
        _ => None,
    }
}

fn parse_codon(s: &str) -> Option<[u8; 3]> {
    let b: [u8; 3] = s.as_bytes().try_into().ok()?;
    b.iter().all(|c| BASES.contains(c)).then_some(b)
}

fn valid_read_counts(s: &str, n_variants: usize) -> bool {
    match n_variants {
        2 => ReadQuad::parse(s).is_some(),
        3 => {
            let parts: Vec<&str> = s.split(", ").collect();
            parts.len() == 3
                && parts
                    .iter()
                    .zip(["1+2=", "1+3=", "2+3="])
                    .all(|(p, prefix)| p.strip_prefix(prefix).and_then(ReadQuad::parse).is_some())
        }
        _ => false,
    }
}

fn valid_frequency(lowest_af: &str, freq_tier: &str) -> bool {
    let numeric = lowest_af
        .parse::<f64>()
        .ok()
        .is_some_and(|v| v.is_finite() && (0.0..=1.0).contains(&v));
    match freq_tier {
        "rare" | "common" => numeric,
        "unknown" => lowest_af == "." || numeric,
        "none" => lowest_af == ".",
        _ => false,
    }
}

/// Write a valid table (limit comment + header + rows) to `out`.
pub fn write_table(out: &mut dyn Write, rows: &[CodonRow]) -> std::io::Result<()> {
    writeln!(out, "{LIMIT_COMMENT}")?;
    writeln!(out, "{}", COLUMNS.join("\t"))?;
    for row in rows {
        writeln!(out, "{}", row.format_line())?;
    }
    Ok(())
}

/// Write an unavailable table (`#unavailable: <reason>` + header) to `out`.
pub fn write_unavailable(out: &mut dyn Write, reason: &str) -> std::io::Result<()> {
    writeln!(out, "{UNAVAILABLE_PREFIX}{reason}")?;
    writeln!(out, "{}", COLUMNS.join("\t"))?;
    Ok(())
}

/// Parse and validate an entire `<sample>_same_codon.tsv` file.
pub fn parse_table(lines: &[String]) -> Result<Table, String> {
    let header_line = COLUMNS.join("\t");
    let mut it = lines.iter().enumerate();
    let Some((_, first)) = it.next() else {
        return Err("empty table".to_owned());
    };
    if let Some(reason) = first.strip_prefix(UNAVAILABLE_PREFIX) {
        let reason = reason.trim();
        if !is_reason(reason) {
            return Err("an unknown reason for no result".to_owned());
        }
        let Some((_, second)) = it.next() else {
            return Err("missing header after unavailable line".to_owned());
        };
        if second != &header_line {
            return Err("not the columns og writes".to_owned());
        }
        if it.next().is_some() {
            return Err("rows after a reason for no result".to_owned());
        }
        return Ok(Table::Unavailable(reason.to_owned()));
    }
    if first != LIMIT_COMMENT {
        return Err("missing limit header comment".to_owned());
    }
    let Some((_, second)) = it.next() else {
        return Err("missing column header".to_owned());
    };
    if second != &header_line {
        return Err("not the columns og writes".to_owned());
    }
    let mut rows = Vec::new();
    for (idx, line) in it {
        if line.is_empty() {
            continue;
        }
        let row =
            CodonRow::parse_line(line).map_err(|what| format!("line {} has {what}", idx + 1))?;
        rows.push(row);
    }
    Ok(Table::Rows(rows))
}

/// The places of the CSQ fields this reads.
struct Fields {
    codons: usize,
    protein: usize,
    feature: usize,
    consequence: usize,
    symbol: Option<usize>,
    gene: Option<usize>,
    strand: Option<usize>,
    mane: Option<usize>,
    canonical: Option<usize>,
}

/// Field `i` of an entry; empty when the CSQ has no such field.
fn field(entry: &[u8], i: Option<usize>) -> &[u8] {
    i.map_or(&[], |i| csq_field(entry, i))
}

impl Fields {
    /// The gene of an entry: its ID, else its symbol, else its transcript.
    fn gene_key<'e>(&self, entry: &'e [u8]) -> &'e [u8] {
        match field(entry, self.gene) {
            b"" => match field(entry, self.symbol) {
                b"" => csq_field(entry, self.feature),
                sym => sym,
            },
            id => id,
        }
    }

    fn set(&self, entry: &[u8]) -> TxSet {
        if !field(entry, self.mane).is_empty() {
            TxSet::Mane
        } else if field(entry, self.canonical) == b"YES" {
            TxSet::Canonical
        } else {
            TxSet::Any
        }
    }
}

/// The base on the other strand.
pub fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    }
}

/// Whether the transcript runs along the genome's forward strand, read from
/// the alleles: the change of the codon is the record's own REF and ALT there,
/// and their complements on the reverse strand. `None` when it is neither, or
/// when VEP's STRAND says otherwise.
fn forward(alleles: (u8, u8), change: (u8, u8), strand: &[u8]) -> Option<bool> {
    let forward = if alleles == change {
        true
    } else if (complement(alleles.0), complement(alleles.1)) == change {
        false
    } else {
        return None;
    };
    match strand {
        b"1" if !forward => None,
        b"-1" if forward => None,
        _ => Some(forward),
    }
}

/// Whether `variants` (and optional `excluded` third SNV) fit `ref_codon` on
/// either the forward or reverse strand, transform it into `combined`, and
/// produce `effect`.
fn variants_match_codon(
    codon_pos: u64,
    ref_codon: [u8; 3],
    variants: &[RowVariant],
    excluded: Option<&RowVariant>,
    combined: [u8; 3],
    effect: Effect,
) -> bool {
    let mut all_vars: Vec<&RowVariant> = variants.iter().collect();
    if let Some(ex) = excluded {
        all_vars.push(ex);
    }
    if all_vars.len() < 2 || all_vars.len() > 3 {
        return false;
    }
    let mut places: Vec<u64> = all_vars.iter().map(|v| v.pos).collect();
    places.sort_unstable();
    places.dedup();
    if places.len() != all_vars.len() {
        return false;
    }
    let all_idx: Vec<usize> = (0..variants.len()).collect();

    let fits = |is_forward: bool, bases: &[usize]| -> bool {
        let strand = |b: u8| if is_forward { b } else { complement(b) };
        let map_pos = |pos: u64| -> Option<usize> {
            let along = places.iter().position(|&p| p == pos)?;
            let i = if is_forward {
                along
            } else {
                bases.len() - 1 - along
            };
            Some(bases[i])
        };
        if let Some(ex) = excluded {
            let Some(ex_at) = map_pos(ex.pos) else {
                return false;
            };
            if ref_codon[ex_at] != strand(ex.ref_) {
                return false;
            }
        }
        let mut members = Vec::with_capacity(variants.len());
        for (snv, v) in variants.iter().enumerate() {
            let Some(at) = map_pos(v.pos) else {
                return false;
            };
            if ref_codon[at] != strand(v.ref_) {
                return false;
            }
            members.push(Member {
                snv,
                at,
                base: strand(v.alt),
                // Conditional rows on a reference stop codon (including TGA)
                // are only emitted when VEP annotates stop_lost / stop_retained.
                consequence: "stop_lost".to_owned(),
            });
        }
        let group = Group {
            gene: String::new(),
            gene_key: String::new(),
            transcript: String::new(),
            set: TxSet::Any,
            protein_position: codon_pos,
            codon: ref_codon,
            members,
            has_indel_in_vcf: false,
            has_mnv_in_vcf: false,
            has_missing_in_vcf: false,
        };
        let read = group.with(&all_idx);
        if read != combined {
            return false;
        }
        // A changed start codon at position 1 is always as_alone.
        let start = codon_pos == 1 && effect == Effect::AsAlone;
        start || group.effect(&all_idx) == Some(effect)
    };

    (1u8..8).any(|set| {
        let bases: Vec<usize> = (0..3).filter(|b| (set >> b) & 1 == 1).collect();
        bases.len() == places.len() && (fits(true, &bases) || fits(false, &bases))
    })
}

/// The CSQ fields [`scan_sample`] needs, in the order it names the missing ones.
const NEEDED: [&str; 4] = ["Codons", "Protein_position", "Feature", "Consequence"];
const NO_CSQ: &str = "no CSQ annotation";

fn lacks(missing: &[&str]) -> String {
    format!("no {} in the CSQ", missing.join(", "))
}

/// Whether `why` is, word for word, a reason [`scan_sample`] gives.
/// Arbitrary text in an `#unavailable:` line must not reach reports.
pub fn is_reason(why: &str) -> bool {
    why == NO_CSQ
        || (1usize..1 << NEEDED.len()).any(|set| {
            let missing: Vec<&str> = (0..NEEDED.len())
                .filter(|i| (set >> i) & 1 == 1)
                .map(|i| NEEDED[i])
                .collect();
            lacks(&missing) == why
        })
}

/// Whether `text` can name a gene, transcript, or contig in the table:
/// ASCII letters, digits, `.`, `_`, and `-`, and not empty, `.`, or `-`.
pub fn is_name(text: &str) -> bool {
    let plain = |b: u8| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-');
    !matches!(text, "" | "." | "-") && text.bytes().all(plain)
}

/// Classify non-SNV ALT alleles on a record as `(has_indel, has_mnv)`.
fn classify_non_snv(ref_: &[u8], alt: &[u8]) -> (bool, bool) {
    let mut has_indel = false;
    let mut has_mnv = false;
    for a in alt.split(|&c| c == b',') {
        if a.is_empty() || a == b"." {
            continue;
        }
        if a == b"*" || a.starts_with(b"<") || a.len() != ref_.len() {
            has_indel = true;
        } else if a.len() > 1 {
            has_mnv = true;
        }
    }
    (has_indel, has_mnv)
}

/// The two codons of VEP's `Codons` value of an SNV: the reference codon, the
/// changed base's place and the new base. `None` for anything but one changed
/// base of a whole codon.
fn change(codons: &[u8]) -> Option<([u8; 3], usize, u8)> {
    let slash = codons.iter().position(|&c| c == b'/')?;
    let (r, a) = (&codons[..slash], &codons[slash + 1..]);
    let (r, a): ([u8; 3], [u8; 3]) = (r.try_into().ok()?, a.try_into().ok()?);
    let up = |c: [u8; 3]| c.map(|b| b.to_ascii_uppercase());
    let (ru, au) = (up(r), up(a));
    if !ru.iter().chain(&au).all(|b| BASES.contains(b)) {
        return None;
    }
    let mut differ = (0..3).filter(|&i| ru[i] != au[i]);
    let at = differ.next()?;
    differ.next().is_none().then_some((ru, at, au[at]))
}

/// Parse VEP `Protein_position` (`141`, `141/500`, `140-142`, `140-142/500`).
fn protein_range(raw: &[u8]) -> Option<(u64, u64)> {
    let raw = raw.split(|&c| c == b'/').next().unwrap_or(raw);
    let text = std::str::from_utf8(raw).ok()?;
    if let Some((a, b)) = text.split_once('-') {
        let lo = a.parse::<u64>().ok()?;
        let hi = b.parse::<u64>().ok()?;
        (lo > 0 && hi >= lo).then_some((lo, hi))
    } else {
        let p = text.parse::<u64>().ok()?;
        (p > 0).then_some((p, p))
    }
}

fn string(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

/// Whether `chrom` is the mitochondrial genome (`M`, `MT`, `chrM`, `chrMT`).
pub fn is_mitochondrial(chrom: &str) -> bool {
    let bare = chrom
        .strip_prefix("chr")
        .or_else(|| chrom.strip_prefix("CHR"))
        .or_else(|| chrom.strip_prefix("Chr"))
        .unwrap_or(chrom);
    bare.eq_ignore_ascii_case("M") || bare.eq_ignore_ascii_case("MT")
}

fn select_sample(header: &Header, sample: Option<&str>) -> Result<usize, String> {
    let samples: Vec<&[u8]> = header.samples().collect();
    let Some(want) = sample else {
        return Ok(0);
    };
    if let Some(i) = samples.iter().position(|s| *s == want.as_bytes()) {
        return Ok(i);
    }
    match samples.len() {
        0 | 1 => Ok(0),
        n => Err(format!("VCF has {n} samples and none named '{want}'")),
    }
}

fn ps_value(r: &Record<'_>, col: usize) -> Option<String> {
    let idx = r.format_index(b"PS")?;
    let val = r.sample_value(col, idx)?;
    if val.is_empty()
        || val == b"."
        || val
            .iter()
            .any(|&b| b.is_ascii_control() || b.is_ascii_whitespace())
    {
        return None;
    }
    Some(string(val))
}

/// Reads a VEP VCF (one ALT per record, as step 13 writes it; the first
/// sample). `Ok(Err(why))`: the VCF has no CSQ field to read codons from.
pub fn scan(input: impl BufRead) -> Result<Result<Scan, String>, String> {
    scan_sample(input, None)
}

/// Reads a VEP VCF for `sample` (or column 0 on a single-sample VCF; refuses a
/// multi-sample VCF with no matching sample).
pub fn scan_sample(
    input: impl BufRead,
    sample: Option<&str>,
) -> Result<Result<Scan, String>, String> {
    let mut lines = Lines::new(input);
    let header = Header::read(&mut lines).map_err(|e| e.to_string())?;
    let sample_col = select_sample(&header, sample)?;
    let Some(layout) = header.csq_layout() else {
        return Ok(Err(NO_CSQ.to_owned()));
    };
    let find = |name: &'static str| layout.index(name).ok_or(name);
    let fields = match (
        find("Codons"),
        find("Protein_position"),
        find("Feature"),
        find("Consequence"),
    ) {
        (Ok(codons), Ok(protein), Ok(feature), Ok(consequence)) => Fields {
            codons,
            protein,
            feature,
            consequence,
            symbol: layout.symbol,
            gene: layout.index("Gene"),
            strand: layout.index("STRAND"),
            mane: layout.mane,
            canonical: layout.canonical,
        },
        (a, b, c, d) => {
            let missing: Vec<&str> = [a, b, c, d].into_iter().filter_map(Result::err).collect();
            return Ok(Err(lacks(&missing)));
        }
    };

    let mut snvs: Vec<Snv> = Vec::new();
    // Each codon by contig, gene, transcript, strand, and place, in the order first seen.
    let mut at: HashMap<(String, String, String, bool, u64), usize> = HashMap::new();
    let mut groups: Vec<Group> = Vec::new();
    // In-file indels, MNVs, and missing calls per (chrom, gene_key, transcript) as inclusive protein-position spans.
    let mut indel_spans: HashMap<(String, String, String), Vec<(u64, u64)>> = HashMap::new();
    let mut mnv_spans: HashMap<(String, String, String), Vec<(u64, u64)>> = HashMap::new();
    let mut missing_spans: HashMap<(String, String, String), Vec<(u64, u64)>> = HashMap::new();

    while let Some(line) = lines.next_line().map_err(|e| e.to_string())? {
        if line.is_empty() || line.starts_with(b"#") {
            continue;
        }
        let r = Record::parse(line).map_err(|e| e.to_string())?;
        if !matches!(r.filter(), b"PASS" | b".") {
            continue;
        }
        let chrom = string(r.chrom());
        if !is_name(&chrom) {
            continue;
        }
        let Some(gt) = r.gt(sample_col) else { continue };
        let Some(Some(csq)) = r.info_get(b"CSQ") else {
            continue;
        };
        let entries = || csq.split(|&c| c == b',');
        let base = |s: &[u8]| s.len() == 1 && BASES.contains(&s[0].to_ascii_uppercase());
        let is_snv = base(r.ref_()) && base(r.alt());
        let calls_alt = gt.alleles.contains(&Some(1));
        let has_missing = gt.alleles.contains(&None);

        // Track in-file indels, MNVs, and uncalled missing records touching coding codons.
        if !is_snv && (calls_alt || has_missing) {
            let (is_indel, is_mnv) = classify_non_snv(r.ref_(), r.alt());
            for e in entries() {
                let feature = string(csq_field(e, fields.feature));
                if !is_name(&feature) {
                    continue;
                }
                if let Some(span) = protein_range(csq_field(e, fields.protein)) {
                    let key = (chrom.clone(), string(fields.gene_key(e)), feature);
                    if is_indel {
                        indel_spans.entry(key.clone()).or_default().push(span);
                    }
                    if is_mnv {
                        mnv_spans.entry(key.clone()).or_default().push(span);
                    }
                    if has_missing {
                        missing_spans.entry(key).or_default().push(span);
                    }
                }
            }
            continue;
        }
        if !calls_alt {
            if has_missing {
                for e in entries() {
                    let feature = string(csq_field(e, fields.feature));
                    if !is_name(&feature) {
                        continue;
                    }
                    if let Some(span) = protein_range(csq_field(e, fields.protein)) {
                        let key = (chrom.clone(), string(fields.gene_key(e)), feature);
                        missing_spans.entry(key).or_default().push(span);
                    }
                }
            }
            continue;
        }
        if entries().all(|e| csq_field(e, fields.codons).is_empty()) {
            continue;
        }
        let alleles = (
            r.ref_()[0].to_ascii_uppercase(),
            r.alt()[0].to_ascii_uppercase(),
        );
        let snv = snvs.len();
        let pos = i64::from(r.pos().map_err(|e| e.to_string())?);
        let alt_up = string(r.alt()).to_ascii_uppercase();
        let mut used = false;
        for e in entries() {
            let Some((codon, place, base)) = change(csq_field(e, fields.codons)) else {
                continue;
            };
            let Some(is_forward) = forward(alleles, (codon[place], base), field(e, fields.strand))
            else {
                continue;
            };
            // `141`, or `141/500` with --total_length.
            let protein = csq_field(e, fields.protein);
            let protein = protein.split(|&c| c == b'/').next().unwrap_or(protein);
            let Some(protein) = std::str::from_utf8(protein)
                .ok()
                .and_then(|p| p.parse::<u64>().ok())
                .filter(|&p| p > 0)
            else {
                continue;
            };
            // Without a valid transcript name, an entry names no codon.
            let feature = string(csq_field(e, fields.feature));
            if !is_name(&feature) {
                continue;
            }
            let key = fields.gene_key(e);
            // The set this transcript is of, when the gene has no better one
            // at this record: steps 23 and 31 read a gene on that set alone.
            let set = fields.set(e);
            if entries().any(|o| fields.set(o) < set && fields.gene_key(o) == key) {
                continue;
            }
            let gene_key = string(key);
            // A gene without a valid symbol or ID goes by its transcript.
            let gene = [field(e, fields.symbol), field(e, fields.gene)]
                .into_iter()
                .map(string)
                .find(|n| is_name(n))
                .unwrap_or_else(|| feature.clone());
            let slot = (
                chrom.clone(),
                gene_key.clone(),
                feature.clone(),
                is_forward,
                protein,
            );
            let g = *at.entry(slot).or_insert_with(|| {
                groups.push(Group {
                    gene,
                    gene_key,
                    transcript: feature,
                    set,
                    protein_position: protein,
                    codon,
                    members: Vec::new(),
                    has_indel_in_vcf: false,
                    has_mnv_in_vcf: false,
                    has_missing_in_vcf: false,
                });
                groups.len() - 1
            });
            let g = &mut groups[g];
            // One reference codon, no duplicate (pos, alt), and positions ordered
            // along the contig in the transcript's strand direction (allowing
            // multiple changes at the same genomic base to become same-base not_read).
            let same = |m: &Member| {
                m.snv == snv
                    || (snvs
                        .get(m.snv)
                        .is_some_and(|s| s.pos == pos && s.alt == alt_up))
            };
            let astray = |m: &Member| {
                let along = pos.cmp(&snvs[m.snv].pos);
                place.cmp(&m.at) != if is_forward { along } else { along.reverse() }
            };
            if g.codon != codon || g.members.iter().any(|m| same(m) || astray(m)) {
                continue;
            }
            g.members.push(Member {
                snv,
                at: place,
                base,
                consequence: string(csq_field(e, fields.consequence)),
            });
            used = true;
        }
        if used {
            let mut af: Option<f64> = None;
            for e in entries() {
                for &k in &layout.freq {
                    for v in csq_field(e, k).split(|&c| c == b'&') {
                        if is_frequency(v) {
                            let v = number(v);
                            if v.is_finite() && (0.0..=1.0).contains(&v) {
                                af = Some(af.map_or(v, |a| a.max(v)));
                            }
                        }
                    }
                }
            }
            let ps = ps_value(&r, sample_col);
            snvs.push(Snv {
                chrom,
                pos,
                ref_: string(r.ref_()).to_ascii_uppercase(),
                alt: alt_up,
                gt: gt_text(&gt),
                gt_parsed: gt,
                ps,
                af,
            });
        }
    }

    groups.retain(|g| g.members.len() > 1);
    for g in &mut groups {
        let chrom = snvs[g.members[0].snv].chrom.clone();
        let key = (chrom, g.gene_key.clone(), g.transcript.clone());
        let p = g.protein_position;
        if let Some(spans) = indel_spans.get(&key) {
            g.has_indel_in_vcf = spans.iter().any(|&(lo, hi)| lo <= p && p <= hi);
        }
        if let Some(spans) = mnv_spans.get(&key) {
            g.has_mnv_in_vcf = spans.iter().any(|&(lo, hi)| lo <= p && p <= hi);
        }
        if let Some(spans) = missing_spans.get(&key) {
            g.has_missing_in_vcf = spans.iter().any(|&(lo, hi)| lo <= p && p <= hi);
        }
    }
    Ok(Ok(Scan {
        groups: one_per_gene(groups),
        snvs,
        has_frequency: !layout.freq.is_empty(),
    }))
}

/// The genotype as text, so a VCF 4.4 prefix reads the same.
pub fn gt_text(gt: &Gt) -> String {
    let sep = if gt.phased { "|" } else { "/" };
    gt.alleles
        .iter()
        .map(|a| a.map_or(".".to_owned(), |a| a.to_string()))
        .collect::<Vec<_>>()
        .join(sep)
}

/// One transcript per gene and set of SNVs. MANE Select and canonical are one
/// transcript already; of a gene without either, the transcript with the
/// most severe effect, then the first.
fn one_per_gene(groups: Vec<Group>) -> Vec<Group> {
    let rank = |g: &Group| {
        let all: Vec<usize> = (0..g.members.len()).collect();
        (std::cmp::Reverse(g.set), g.effect(&all))
    };
    let mut out: Vec<Group> = Vec::new();
    for g in groups {
        let snvs = |g: &Group| g.members.iter().map(|m| m.snv).collect::<Vec<_>>();
        match out
            .iter_mut()
            .find(|o| o.gene == g.gene && snvs(o) == snvs(&g))
        {
            Some(o) if rank(&g) > rank(o) => *o = g,
            Some(_) => {}
            None => out.push(g),
        }
    }
    out
}
