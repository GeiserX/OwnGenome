//! The sample binding: the one place that decides whether an input or a
//! tool output belongs to the person a step is working for
//! (docs/design/sample-identity.md).
//!
//! - [`label`] reads the sample an input names (a BAM's `@RG SM`, a VCF's
//!   `#CHROM` columns) and decides what that name means for this sample.
//! - [`evidence`] computes what every decision rests on, in one place: a
//!   sample's labels, an input's evidence fingerprint and a decision's key.
//! - [`record`] keeps each sample's private record:
//!   `GENOME_DIR/.owngenome-identity/<sample>/binding.json`.
//! - [`genotype`] turns somalier's pairs table into same, different or
//!   inconclusive.
//! - [`bind`] applies the rules to one input and writes the record.
//! - [`cohort`] settles labels the rows of one Nextflow run share.
//! - [`header`] reads a BAM's or a VCF's header text without htslib.
//! - [`output`] checks the sample a pipeline-made file names.
//! - [`cli`] is `og identity plan|bind|cohort|compare`.
//!
//! No message here prints a genotype or a sketch: only labels, counts and
//! relatedness.

pub mod bind;
pub mod cli;
pub mod cohort;
pub mod evidence;
pub mod genotype;
pub mod header;
pub mod label;
pub mod output;
pub mod record;

use std::fmt;

/// somalier relatedness at or above this: the same person. The sample QC
/// section reads this constant (og-summary re-exports it).
pub const SAME_PERSON: f64 = 0.9;

/// Informative sites (genotyped by somalier, or shared by a pair) below
/// which identity is `uncertain`: about one in 18 of somalier's 17,766
/// sites. A whole genome at 30x genotypes most of them; a sliced, targeted
/// or very shallow BAM falls below the floor.
pub const MIN_IDENTITY_SITES: i128 = 1000;

/// Heterozygous genotypes each side of a pair must hold for the genotype
/// rule to decide. `somalier relate --unknown` gives every site a genotype,
/// so its `n` is the full site count and [`MIN_IDENTITY_SITES`] never
/// fires; it never makes a het up (relate.nim:411-416 in 0.3.7), so the
/// hets are what was observed. An empty VCF, or an exome VCF read as a
/// whole genome, falls below. A whole genome holds
/// thousands at somalier's sites: this is a floor, not a fit.
pub const MIN_IDENTITY_HETS: i128 = 500;

/// The share of the sites both inputs genotyped (`relate` without
/// `--unknown`) whose genotypes must differ for a pair to be called two
/// people, over at least [`MIN_IDENTITY_SITES`] such sites. A low score is
/// not enough: `relate --unknown` reads a site one side did not call as
/// hom-ref, so one person's files with reciprocal dropout (1,000 hets each,
/// 700 shared) score low while every site both called agrees. One person
/// differs at about 1.5% of the jointly genotyped sites (miscalls), a
/// first-degree relative at about 40% to 53% and an unrelated person at 44%
/// to 71% (tests/data, and two variants-only VCFs at allele frequency one
/// half). The same person also needs the joint sites to agree: a pair whose
/// score says one person while they differ here cannot tell.
pub const MIN_JOINT_DISCORDANCE: f64 = 0.1;

/// Why an input or an output was refused. `Display` is the message the user
/// reads: what was found, by label and count only, and what to do.
#[derive(Debug, Clone, PartialEq)]
pub enum IdentityError {
    /// A BAM or CRAM whose read groups name more than one sample.
    TwoSamples {
        sample: String,
        input: String,
        labels: Vec<String>,
    },
    /// Read groups that mix a named and an unnamed `SM`.
    MixedReadGroups { sample: String, input: String },
    /// A single-sample VCF with no or several sample columns. `names`: the
    /// first few columns' names.
    Columns {
        sample: String,
        input: String,
        count: usize,
        names: Vec<String>,
    },
    /// A single-sample VCF whose one sample column has no name.
    EmptyLabel { sample: String, input: String },
    /// Two rows of one run whose anchors are one person's genotypes, under
    /// labels they do not share.
    OneGenomeTwoRows {
        a: String,
        b: String,
        relatedness: f64,
        sites: i128,
    },
    /// A joint VCF that lacks a roster member or names one twice.
    Members {
        sample: String,
        input: String,
        member: String,
        count: usize,
    },
    /// The input names another sample's declared name.
    Transposed {
        sample: String,
        input: String,
        other: String,
    },
    /// The genotypes say the input is another person.
    NotOnePerson {
        sample: String,
        input: String,
        relatedness: f64,
        sites: i128,
    },
    /// A shared vendor label whose genotypes match the other sample.
    SameAsOther {
        sample: String,
        input: String,
        other: String,
        relatedness: f64,
        sites: i128,
    },
    /// The genotypes could not decide, and no override was given. `other`
    /// names the sample a shared label was compared with.
    Unverified {
        sample: String,
        input: String,
        other: Option<String>,
        why: Unsure,
    },
    /// A pipeline-made file that names a sample outside this sample's labels.
    ForeignOutput {
        sample: String,
        file: String,
        label: String,
    },
    /// The input, the run's sites file or an anchor changed between `plan`
    /// and `bind`: the evidence may describe other bytes.
    Changed { sample: String, input: String },
    /// A sketch or a pairs table that was not made under the current plan:
    /// it carries another plan's token or names other sketches. `what`
    /// names it (`sketch`, `pairs table for sample 'X'`).
    Stale {
        sample: String,
        input: String,
        what: String,
    },
    /// An output whose label another sample's current inputs also carry,
    /// with no record that a step of this sample wrote it.
    Unprovenanced {
        sample: String,
        file: String,
        label: String,
    },
    /// An input whose bytes are another format than the role it was given
    /// as: a BAM given as a CRAM, a VCF given as a gVCF.
    WrongFormat {
        sample: String,
        input: String,
        given: &'static str,
        found: &'static str,
    },
    /// The record or a table could not be read or written.
    Io(String),
}

impl fmt::Display for IdentityError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            IdentityError::TwoSamples {
                sample,
                input,
                labels,
            } => write!(
                f,
                "sample '{sample}': {input} has read groups for {} samples ({}). Split it with 'samtools split' and give each sample its own row or folder.",
                labels.len(),
                labels.join(", ")
            ),
            IdentityError::MixedReadGroups { sample, input } => write!(
                f,
                "sample '{sample}': some read groups of {input} name a sample (SM) and some do not, so the unnamed reads cannot be placed. Give every read group the same SM, or split the file by read group."
            ),
            IdentityError::Columns {
                sample,
                input,
                count,
                names,
            } => match names.first() {
                None => write!(
                    f,
                    "sample '{sample}': {input} has {count} sample columns; a single-sample input needs exactly 1. A sites-only VCF has no genotypes: give the sample's own VCF."
                ),
                Some(first) => {
                    let file = input.rsplit('/').next().unwrap_or(input);
                    let more = if *count > names.len() { ", ..." } else { "" };
                    write!(
                        f,
                        "sample '{sample}': {input} holds {count} samples ({}{more}); a single-sample input needs exactly 1, or the steps would mix people. Keep one with: bcftools view -s {first} -a -c 1 -Oz -o {first}.vcf.gz {file}",
                        names.join(", ")
                    )
                }
            },
            IdentityError::Members {
                sample,
                input,
                member,
                count,
            } => write!(
                f,
                "sample '{sample}': {input} names member '{member}' {count} times; a joint VCF must name each member exactly once."
            ),
            IdentityError::Transposed {
                sample,
                input,
                other,
            } => write!(
                f,
                "sample '{sample}': {input} names sample '{other}', which is another sample here. Check that the two samples' files are not swapped."
            ),
            IdentityError::NotOnePerson {
                sample,
                input,
                relatedness,
                sites,
            } => write!(
                f,
                "sample '{sample}': {input} is not the same person as the sample's first input (relatedness {relatedness:.2} over {} sites; {SAME_PERSON} needed). Give {sample}'s own file.",
                thousands(*sites)
            ),
            IdentityError::SameAsOther {
                sample,
                input,
                other,
                relatedness,
                sites,
            } => write!(
                f,
                "sample '{sample}': {input} is the same person as sample '{other}' (relatedness {relatedness:.2} over {} sites). Check that the file is not {other}'s.",
                thousands(*sites)
            ),
            IdentityError::Unverified {
                sample,
                input,
                other,
                why,
            } => {
                let whom = match other {
                    Some(o) => format!("sample '{o}', which carries the same label"),
                    None => "the sample's other input".to_owned(),
                };
                // The rows whose first input (the anchor) must be given
                // again, by name.
                // `(what, was, it, its)`: the words for one row or two.
                let again = |w: Whose| -> (String, &str, &str, &str) {
                    match (w, other) {
                        (Whose::Both, Some(o)) => (
                            format!("the first inputs of sample '{sample}' and sample '{o}'"),
                            "were",
                            "they",
                            "their rows",
                        ),
                        (Whose::Other, Some(o)) => (
                            format!("sample '{o}''s first input"),
                            "was",
                            "it",
                            "its row",
                        ),
                        _ => (
                            format!("sample '{sample}''s first input"),
                            "was",
                            "it",
                            "its row",
                        ),
                    }
                };
                match why {
                    Unsure::Sites(n) => write!(
                        f,
                        "sample '{sample}': too few shared sites ({} of {} needed) to tell whether {input} is the same person as {whom}.",
                        thousands(*n),
                        thousands(MIN_IDENTITY_SITES)
                    )?,
                    Unsure::Hets(n) => write!(
                        f,
                        "sample '{sample}': too few genotypes were read ({} heterozygous sites on one side, {} needed) to tell whether {input} is the same person as {whom}. An empty VCF, or an exome VCF in a whole-genome run, reads so; an exome run needs --model_type WES (IDENTITY_ASSAY=exome for the scripts).",
                        thousands(*n),
                        thousands(MIN_IDENTITY_HETS)
                    )?,
                    Unsure::NoAnchor => write!(
                        f,
                        "sample '{sample}': {input} carries a label of {whom}, and that sample has no genotype record to compare with (its folder is from before this check). Check that the file is not that sample's, then rename the label with 'bcftools reheader' or 'samtools reheader'."
                    )?,
                    Unsure::Sparse => write!(
                        f,
                        "sample '{sample}': {input} cannot be compared with {whom} by genotypes: an exome or chip VCF leaves out the sites it did not cover, so somalier cannot tell one person from two. Give a BAM, a gVCF or a whole-genome VCF."
                    )?,
                    Unsure::Joint { sites, .. } if i128::from(*sites) < MIN_IDENTITY_SITES => {
                        write!(
                            f,
                            "sample '{sample}': {input} and {whom} were both genotyped at only {} sites ({} needed), so a low score may come from sites one of them did not call. Give files that cover the same genome (a whole-genome BAM, gVCF or VCF).",
                            thousands((*sites).into()),
                            thousands(MIN_IDENTITY_SITES)
                        )?
                    }
                    Unsure::Joint { sites, differ } => write!(
                        f,
                        "sample '{sample}': the score and the sites both inputs genotyped disagree on whether {input} is the same person as {whom}: they differ at {} of {} such sites ({:.1}%; one person differs at under {:.0}%). Give files that cover the same genome (a whole-genome BAM, gVCF or VCF).",
                        thousands((*differ).into()),
                        thousands((*sites).into()),
                        100.0 * *differ as f64 / *sites as f64,
                        100.0 * MIN_JOINT_DISCORDANCE
                    )?,
                    Unsure::Panel(w) => {
                        let (what, was, it, row) = again(*w);
                        let is = if was == "was" { "is" } else { "are" };
                        write!(
                            f,
                            "sample '{sample}': {input} cannot be compared with {whom}: {what} {was} sketched with another somalier sites file, and somalier compares sketches site by site. Run with the sites file {it} {was} bound with, or give {what} again on {row} so {it} {is} sketched with this one."
                        )?
                    }
                    Unsure::Unsketched(w) => {
                        let (what, was, it, row) = again(*w);
                        let is = if was == "was" { "is" } else { "are" };
                        let has = if was == "was" { "it has" } else { "they have" };
                        write!(
                            f,
                            "sample '{sample}': {input} cannot be compared with {whom}: {what} {was} bound in a run without somalier's sites file, so {has} no sketch. Give {what} again on {row} in this run, so {it} {is} sketched with this run's sites file."
                        )?
                    }
                }
                f.write_str(" Or rerun with the override (--allow_unverified_identity in Nextflow, OG_IDENTITY_UNVERIFIED=accept for the scripts); every report surface then names the override.")
            }
            IdentityError::ForeignOutput {
                sample,
                file,
                label,
            } => write!(
                f,
                "sample '{sample}': {file} names sample '{label}', which is not one of this sample's labels. The file is not used."
            ),
            IdentityError::Changed { sample, input } => write!(
                f,
                "sample '{sample}': {input}, the somalier sites file or a record it is compared with changed while it was being checked; nothing was bound. Run the step again."
            ),
            IdentityError::Stale {
                sample,
                input,
                what,
            } => write!(
                f,
                "sample '{sample}': the somalier {what} given for {input} was made for another check (another input, anchor, index, reference or run); nothing was bound. Run the step again."
            ),
            IdentityError::Unprovenanced {
                sample,
                file,
                label,
            } => write!(
                f,
                "sample '{sample}': {file} names '{label}', a label another sample's files also carry, and no step of this sample is recorded as writing it, so the label cannot tell whose it is. The file is not used; produce it again."
            ),
            IdentityError::EmptyLabel { sample, input } => write!(
                f,
                "sample '{sample}': {input} has a sample column with no name, so it names no one. Name the column (bcftools reheader -s) and run again."
            ),
            IdentityError::OneGenomeTwoRows {
                a,
                b,
                relatedness,
                sites,
            } => write!(
                f,
                "samples '{a}' and '{b}': their inputs are one person's genotypes (relatedness {relatedness:.2} over {} sites), under two rows. Give each row its own person's files. Identical twins look like one person: for them, rerun with --allow_unverified_identity (OG_IDENTITY_UNVERIFIED=accept for the scripts), and both show the override.",
                thousands(*sites)
            ),
            IdentityError::WrongFormat {
                sample,
                input,
                given,
                found,
            } => write!(
                f,
                "sample '{sample}': {input} was given as a {given}, but its bytes are a {found}; nothing was bound. Give it as the {found} it is."
            ),
            IdentityError::Io(msg) => f.write_str(msg),
        }
    }
}

impl std::error::Error for IdentityError {}

/// Why the genotypes could not decide.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unsure {
    /// Fewer shared sites than [`MIN_IDENTITY_SITES`].
    Sites(i128),
    /// Fewer hets on one side than [`MIN_IDENTITY_HETS`].
    Hets(i128),
    /// An exome or chip VCF on one side.
    Sparse,
    /// The other sample has no genotype record: its folder predates the
    /// check.
    NoAnchor,
    /// The sites both inputs genotyped do not back the score: fewer than
    /// [`MIN_IDENTITY_SITES`], or a score below [`SAME_PERSON`] while under
    /// [`MIN_JOINT_DISCORDANCE`] of them differ (one person's files with
    /// dropout), or one above it while more differ. `differ` of `sites`.
    Joint { sites: i64, differ: i64 },
    /// An anchor was sketched on another somalier sites panel: somalier
    /// compares sketches site by site in panel order. Which side's.
    Panel(Whose),
    /// An anchor was bound in a run without somalier's sites file, so it
    /// has no sketch, and this run has the sites file. Which side's.
    Unsketched(Whose),
}

/// The side of a pairing a cause lies with: the sample the refusal names,
/// the other sample (or, with no other, the sample's own anchor), or both.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Whose {
    This,
    Other,
    Both,
}

impl Whose {
    /// The side or sides a cause found on `this` and `other` lies with.
    pub fn of(this: bool, other: bool) -> Option<Whose> {
        match (this, other) {
            (true, true) => Some(Whose::Both),
            (true, false) => Some(Whose::This),
            (false, true) => Some(Whose::Other),
            (false, false) => None,
        }
    }
}

impl Unsure {
    /// A few words for a log line.
    pub fn short(self) -> String {
        match self {
            Unsure::Sites(n) => format!("{} shared sites", thousands(n)),
            Unsure::Hets(n) => format!("{} heterozygous sites on one side", thousands(n)),
            Unsure::Sparse => "an exome or chip VCF".to_owned(),
            Unsure::NoAnchor => "no genotype check".to_owned(),
            Unsure::Joint { sites, differ } => format!(
                "{} of {} sites both inputs genotyped differ",
                thousands(differ.into()),
                thousands(sites.into())
            ),
            Unsure::Panel(_) => "sketches made on different somalier sites files".to_owned(),
            Unsure::Unsketched(_) => {
                "an input bound without the sites file, so with no sketch".to_owned()
            }
        }
    }
}

/// `12345` as `12,345`.
pub fn thousands(n: i128) -> String {
    let digits = n.unsigned_abs().to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    if n < 0 { format!("-{out}") } else { out }
}

#[cfg(test)]
mod tests {
    use super::thousands;

    #[test]
    fn thousands_groups_digits() {
        assert_eq!(thousands(0), "0");
        assert_eq!(thousands(412), "412");
        assert_eq!(thousands(1000), "1,000");
        assert_eq!(thousands(6412), "6,412");
        assert_eq!(thousands(1234567), "1,234,567");
    }
}
