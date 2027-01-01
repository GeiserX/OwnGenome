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
//! - [`pair`] gives the status of a pair of inputs: the one place a
//!   pairs table becomes same, different, not checked or unsure.
//! - [`bind`] applies the rules to one input and writes the record.
//! - [`cohort`] settles labels the rows of one Nextflow run share.
//! - [`exact`] keeps a variants-only VCF's sketch to its exact panel
//!   calls, before `relate` reads it.
//! - [`header`] reads a BAM's or a VCF's header text without htslib.
//! - [`output`] checks the sample a pipeline-made file names.
//! - [`cli`] is `og identity plan|bind|cohort|compare`.
//!
//! No message here prints a genotype, a sketch, a sample's name, a label or
//! a path: an input is named by its samplesheet row and column ([`At`]),
//! with counts and relatedness only. The types hold it: a column is one of
//! the four input columns ([`label::Role`]), and a failure that is not one
//! of [`IdentityError`]'s named refusals is a [`Refusal`], whose reason is
//! text fixed in the code.

pub mod bind;
pub mod cli;
pub mod cohort;
pub mod evidence;
pub mod exact;
pub mod genotype;
pub mod header;
pub mod label;
pub mod output;
pub mod pair;
pub mod record;

use std::fmt;
use std::io;

use label::Role;

/// somalier relatedness at or above this: the same person. The sample QC
/// section reads this constant (og-summary re-exports it).
pub const SAME_PERSON: f64 = 0.9;

/// Informative sites (genotyped by somalier, or called by both inputs of a
/// pair) below which identity is `uncertain`: about one in 18 of somalier's
/// 17,766 sites. somalier 0.3.7 sets no such minimum (its README and
/// `relate.nim` give only the per-site `--min-depth` 7 and `--min-ab` 0.3),
/// so the number is og's, the floor the sample QC section uses. Our
/// fixtures place it: the thinnest real genome among them, HG004's GIAB
/// v4.2.1 calls at the 2,656 sites of the trio e2e case, has 1,364 called
/// sites (793 het, 571 hom-alt), above it; the made-up thin table
/// (tests/data/thin.pairs.tsv, 412) is below it. A whole genome at 30x
/// genotypes most sites; a sliced, targeted or very shallow input, or a
/// variants-only VCF of few calls, falls below the floor.
pub const MIN_IDENTITY_SITES: i128 = 1000;

/// Heterozygous genotypes each side of a pair must hold for the genotype
/// rule to decide: a same-person call rests on the hets both share. A whole
/// genome holds thousands at somalier's sites: this is a floor, not a fit.
pub const MIN_IDENTITY_HETS: i128 = 500;

/// The share of the sites both inputs called (`relate` runs without
/// `--unknown`) whose genotypes must differ for a pair to be called two
/// people, over at least [`MIN_IDENTITY_SITES`] such sites. A low score is
/// not enough: one person's files score low only through sites one of
/// them did not call, and those never count. One person differs at about
/// 1.5% of the sites both called (miscalls), a first-degree relative at
/// about 40% to 53% and an unrelated person at 44% to 71% (tests/data, and
/// two variants-only VCFs at allele frequency one half). The same person
/// also needs those sites to agree: a pair whose score says one person
/// while they differ cannot tell.
pub const MIN_JOINT_DISCORDANCE: f64 = 0.1;

/// Where an input sits in the run: its samplesheet row and column. Every
/// refusal and notice names an input this way, never by its sample's name,
/// a label or a path: a label or a file name is often the sample's name,
/// and none of them may reach a log.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct At {
    /// The row's position in the samplesheet, from 1 (the roster's order);
    /// `None` when the run gave no roster that holds the row.
    pub row: Option<usize>,
    /// The samplesheet column the input came from, one of the four input
    /// columns (`bam`, `cram`, `vcf`, `gvcf`); `None` for a message about
    /// the whole row.
    pub column: Option<Role>,
}

impl At {
    /// `sample`'s row in `roster` (one declared sample per line, as
    /// [`evidence::roster`] reads it), and `column`.
    pub fn new(roster: Option<&str>, sample: &str, column: Option<Role>) -> At {
        At {
            row: row_of(roster, sample),
            column,
        }
    }

    /// The same row, with no column.
    pub fn row_only(&self) -> At {
        At {
            row: self.row,
            column: None,
        }
    }
}

/// `sample`'s position in `roster`, from 1.
pub fn row_of(roster: Option<&str>, sample: &str) -> Option<usize> {
    evidence::roster(roster.unwrap_or_default())
        .iter()
        .position(|s| s == sample)
        .map(|i| i + 1)
}

impl fmt::Display for At {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.row, self.column) {
            (Some(r), Some(c)) => write!(f, "samplesheet row {r}, column {}", c.as_str()),
            (Some(r), None) => write!(f, "samplesheet row {r}"),
            (None, Some(c)) => write!(f, "a samplesheet row, column {}", c.as_str()),
            (None, None) => f.write_str("a samplesheet row"),
        }
    }
}

/// Another sample a message speaks of: a row of this run's samplesheet, or
/// a sample bound in an earlier run (its name is never printed); `Own`: the
/// row's own first input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Other {
    Row(usize),
    Earlier,
    Own,
}

impl Other {
    /// `sample` as this run's roster places it.
    pub fn of(roster: Option<&str>, sample: &str) -> Other {
        row_of(roster, sample).map_or(Other::Earlier, Other::Row)
    }
}

impl fmt::Display for Other {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Other::Row(r) => write!(f, "samplesheet row {r}"),
            Other::Earlier => f.write_str("a sample bound in an earlier run"),
            Other::Own => f.write_str("the row's first input"),
        }
    }
}

/// A failure that names only where it happened and why: the samplesheet
/// rows and columns it concerns, the position of a command-line argument,
/// a reason fixed in the code and, for an I/O failure, its kind. Every
/// field is private and typed so that no path, sample name or label fits:
/// the reason is a `&'static str`, so text built at run time (`format!`)
/// cannot be one, and a column is one of the four input columns. A file a
/// failure is about is named in the reason by what it is ("the sites
/// file"), never by its path.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refusal {
    /// About an input of a row, even one whose position is not known.
    in_row: bool,
    rows: Vec<usize>,
    columns: Vec<Role>,
    argument: Option<usize>,
    reason: &'static str,
    cause: Option<io::ErrorKind>,
}

impl Refusal {
    /// A failure for `reason`, about no row yet.
    pub fn new(reason: &'static str) -> Refusal {
        Refusal {
            in_row: false,
            rows: Vec::new(),
            columns: Vec::new(),
            argument: None,
            reason,
            cause: None,
        }
    }

    /// About the input at `at`.
    pub fn at(mut self, at: &At) -> Refusal {
        self.in_row = true;
        self.rows = at.row.into_iter().collect();
        self.columns = at.column.into_iter().collect();
        self
    }

    /// About these samplesheet rows (one, or a pair).
    pub fn rows(mut self, rows: &[usize]) -> Refusal {
        self.in_row = true;
        self.rows = rows.to_vec();
        self
    }

    /// About these columns of the row.
    pub fn columns(mut self, columns: &[Role]) -> Refusal {
        self.in_row = true;
        self.columns = columns.to_vec();
        self
    }

    /// About the command-line argument at `position`, from 1.
    pub fn argument(mut self, position: usize) -> Refusal {
        self.argument = Some(position);
        self
    }

    /// Caused by `e`: its kind only, never its text, which may hold a path.
    pub fn cause(mut self, e: &io::Error) -> Refusal {
        self.cause = Some(e.kind());
        self
    }

    pub fn reason(&self) -> &'static str {
        self.reason
    }

    /// About `at`, unless it names a place already.
    pub fn or_at(self, at: &At) -> Refusal {
        if !self.in_row { self.at(at) } else { self }
    }
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let list = |items: Vec<String>| match items.as_slice() {
            [] => String::new(),
            [one] => one.clone(),
            [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
        };
        let columns = list(self.columns.iter().map(|c| c.as_str().to_owned()).collect());
        let rows = list(self.rows.iter().map(usize::to_string).collect());
        let place = match (self.rows.len(), self.columns.len()) {
            (0, 0) if self.in_row => "a samplesheet row".to_owned(),
            (0, 0) => String::new(),
            (0, 1) => format!("a samplesheet row, column {columns}"),
            (0, _) => format!("a samplesheet row, columns {columns}"),
            (1, 0) => format!("samplesheet row {rows}"),
            (1, 1) => format!("samplesheet row {rows}, column {columns}"),
            (1, _) => format!("samplesheet row {rows}, columns {columns}"),
            (_, _) => format!("samplesheet rows {rows}"),
        };
        let place = match (place.is_empty(), self.argument) {
            (true, Some(a)) => format!("argument {a}"),
            (false, Some(a)) => format!("{place}, argument {a}"),
            (_, None) => place,
        };
        if !place.is_empty() {
            write!(f, "{place}: ")?;
        }
        f.write_str(self.reason)?;
        if let Some(k) = self.cause {
            write!(f, " ({k})")?;
        }
        Ok(())
    }
}

impl std::error::Error for Refusal {}

/// Why an input or an output was refused. `Display` is the message the user
/// reads: where the input sits ([`At`]), what was found by count only, and
/// what to do. No variant holds a sample's name, a label or a path.
#[derive(Debug, Clone, PartialEq)]
pub enum IdentityError {
    /// A BAM or CRAM whose read groups name `count` samples.
    TwoSamples { at: At, count: usize },
    /// Read groups that mix a named and an unnamed `SM`.
    MixedReadGroups { at: At },
    /// A single-sample VCF with `count` sample columns, not 1.
    Columns { at: At, count: usize },
    /// A single-sample VCF whose one sample column has no name.
    EmptyLabel { at: At },
    /// Two rows of one run whose anchors are one person's genotypes, under
    /// labels they do not share. `a` and `b`: their samplesheet rows.
    OneGenomeTwoRows {
        a: usize,
        b: usize,
        relatedness: f64,
        sites: i128,
    },
    /// A joint VCF that names the sample of row `member` `count` times.
    Members { at: At, member: Other, count: usize },
    /// The input names another row's declared name.
    Transposed { at: At, other: Other },
    /// The genotypes say the input is another person.
    NotOnePerson {
        at: At,
        relatedness: f64,
        sites: i128,
    },
    /// A shared vendor label whose genotypes match the other sample.
    SameAsOther {
        at: At,
        other: Other,
        relatedness: f64,
        sites: i128,
    },
    /// The genotypes could not decide, and no override was given. `other`:
    /// the sample a shared label was compared with.
    Unverified {
        at: At,
        other: Option<Other>,
        why: Unsure,
    },
    /// A pipeline-made file that names a sample outside this sample's labels.
    ForeignOutput { at: At },
    /// The input, the run's sites file or an anchor changed between `plan`
    /// and `bind`: the evidence may describe other bytes.
    Changed { at: At },
    /// A sketch or a pairs table that was not made under the current plan:
    /// it carries another plan's token or names other sketches. `with`: the
    /// sample a pairs table compares with; `None` for the sketch.
    Stale { at: At, with: Option<Other> },
    /// An output whose label another sample also holds, or held once,
    /// with no record that a step of this sample wrote it.
    Unprovenanced { at: At },
    /// An input whose bytes are another format than the role it was given
    /// as: a BAM given as a CRAM, a VCF given as a gVCF.
    WrongFormat {
        at: At,
        given: &'static str,
        found: &'static str,
    },
    /// A variants-only VCF's sketch could not be kept to its exact calls
    /// (`og identity exact-sketch`): `why` says what failed, in text fixed
    /// in the code, never the file.
    NotExact { at: At, why: Refusal },
    /// A comparison the plan names was not given: no somalier pairs table
    /// of the file with `with`.
    NoPairs { at: At, with: Other },
    /// Any other failure: a record or a table that could not be read or
    /// written, a malformed input or a usage error ([`Refusal`]).
    Failed(Refusal),
}

impl fmt::Display for IdentityError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            IdentityError::TwoSamples { at, count } => write!(
                f,
                "{at}: the file has read groups for {count} samples. Split it with 'samtools split' and give each sample its own row or folder."
            ),
            IdentityError::MixedReadGroups { at } => write!(
                f,
                "{at}: some read groups of the file name a sample (SM) and some do not, so the unnamed reads cannot be placed. Give every read group the same SM, or split the file by read group."
            ),
            IdentityError::Columns { at, count: 0 } => write!(
                f,
                "{at}: the file has 0 sample columns; a single-sample input needs exactly 1. A sites-only VCF has no genotypes: give the sample's own VCF."
            ),
            IdentityError::Columns { at, count } => write!(
                f,
                "{at}: the file holds {count} samples; a single-sample input needs exactly 1, or the steps would mix people. List them with 'bcftools query -l FILE', then keep one with: bcftools view -s NAME -a -c 1 -Oz -o NAME.vcf.gz FILE"
            ),
            IdentityError::Members { at, member, count } => write!(
                f,
                "{at}: the joint VCF names the sample of {member} {count} times; a joint VCF must name each member exactly once."
            ),
            IdentityError::Transposed { at, other } => write!(
                f,
                "{at}: the file names the sample of {other}, another row here. Check that the two rows' files are not swapped."
            ),
            IdentityError::NotOnePerson {
                at,
                relatedness,
                sites,
            } => write!(
                f,
                "{at}: the file is not the same person as the row's first input (relatedness {relatedness:.2} over {} sites; {SAME_PERSON} needed). Give the row's own file.",
                thousands(*sites)
            ),
            IdentityError::SameAsOther {
                at,
                other,
                relatedness,
                sites,
            } => write!(
                f,
                "{at}: the file is the same person as {other} (relatedness {relatedness:.2} over {} sites). Check that the file is not that sample's.",
                thousands(*sites)
            ),
            IdentityError::Unverified { at, other, why } => {
                let whom = match other {
                    Some(o) => format!("{o}, which carries the same label"),
                    None => "the row's other input".to_owned(),
                };
                let this = at.row_only();
                // The rows whose first input (the anchor) must be given
                // again, by samplesheet row.
                // `(what, was, it, its)`: the words for one row or two.
                let again = |w: Whose| -> (String, &str, &str, &str) {
                    match (w, other) {
                        (Whose::Both, Some(o)) => (
                            format!("the first inputs of {this} and {o}"),
                            "were",
                            "they",
                            "their rows",
                        ),
                        (Whose::Other, Some(o)) => {
                            (format!("the first input of {o}"), "was", "it", "its row")
                        }
                        _ => (format!("the first input of {this}"), "was", "it", "its row"),
                    }
                };
                match why {
                    Unsure::Sites(n) => write!(
                        f,
                        "{at}: too few shared sites ({} of {} needed) to tell whether the file is the same person as {whom}.",
                        thousands(*n),
                        thousands(MIN_IDENTITY_SITES)
                    )?,
                    Unsure::Hets(n) => write!(
                        f,
                        "{at}: too few genotypes were read ({} heterozygous sites on one side, {} needed) to tell whether the file is the same person as {whom}. Give the row's gVCF, BAM or CRAM for a full check.",
                        thousands(*n),
                        thousands(MIN_IDENTITY_HETS)
                    )?,
                    Unsure::NoAnchor => write!(
                        f,
                        "{at}: the file carries a label of {whom}, and that sample has no genotype record to compare with (its folder is from before this check). Check that the file is not that sample's, then rename the label with 'bcftools reheader' or 'samtools reheader'."
                    )?,
                    Unsure::Sparse => write!(
                        f,
                        "{at}: the file cannot be compared with {whom} by genotypes: a chip VCF (chip-to-vcf's output) leaves out every site not on the array, so somalier cannot tell one person from two. Give a BAM, a CRAM, a gVCF or a VCF."
                    )?,
                    Unsure::Joint { sites, differ } => write!(
                        f,
                        "{at}: the score and the sites both inputs called disagree on whether the file is the same person as {whom}: they differ at {} of {} such sites ({:.1}%; one person differs at under {:.0}%). Give the row's gVCF, BAM or CRAM for a full check.",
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
                            "{at}: the file cannot be compared with {whom}: {what} {was} sketched with another somalier sites file, and somalier compares sketches site by site. Run with the sites file {it} {was} bound with, or give {what} again on {row} so {it} {is} sketched with this one."
                        )?
                    }
                    Unsure::Unsketched(w) => {
                        let (what, was, it, row) = again(*w);
                        let is = if was == "was" { "is" } else { "are" };
                        let has = if was == "was" { "it has" } else { "they have" };
                        write!(
                            f,
                            "{at}: the file cannot be compared with {whom}: {what} {was} bound in a run without somalier's sites file, so {has} no sketch. Give {what} again on {row} in this run, so {it} {is} sketched with this run's sites file."
                        )?
                    }
                }
                f.write_str(" Or rerun with the override (--allow_unverified_identity in Nextflow, OG_IDENTITY_UNVERIFIED=accept for the scripts); every report surface then names the override.")
            }
            IdentityError::ForeignOutput { at } => write!(
                f,
                "{at}: a file a step wrote names a sample that is not one of the row's labels. The file is not used."
            ),
            IdentityError::Changed { at } => write!(
                f,
                "{at}: the file, the somalier sites file or a record it is compared with changed while it was being checked; nothing was bound. Run the step again."
            ),
            IdentityError::Stale { at, with } => {
                let what = match with {
                    Some(o) => format!("pairs table for {o}"),
                    None => "sketch".to_owned(),
                };
                write!(
                    f,
                    "{at}: the somalier {what} given for the file was made for another check (another input, anchor, index, reference or run); nothing was bound. Run the step again."
                )
            }
            IdentityError::Unprovenanced { at } => write!(
                f,
                "{at}: a file a step wrote names a label another sample's files also carry or once carried, and no step of the row is recorded as writing it, so the label cannot tell whose it is. The file is not used; produce it again."
            ),
            IdentityError::EmptyLabel { at } => write!(
                f,
                "{at}: the file has a sample column with no name, so it names no one. Name the column (bcftools reheader -s) and run again."
            ),
            IdentityError::OneGenomeTwoRows {
                a,
                b,
                relatedness,
                sites,
            } => write!(
                f,
                "samplesheet rows {a} and {b}: their inputs are one person's genotypes (relatedness {relatedness:.2} over {} sites), under two rows. Give each row its own person's files. Identical twins look like one person: for them, rerun with --allow_unverified_identity (OG_IDENTITY_UNVERIFIED=accept for the scripts), and both show the override.",
                thousands(*sites)
            ),
            IdentityError::WrongFormat { at, given, found } => write!(
                f,
                "{at}: the file was given as a {given}, but its bytes are a {found}; nothing was bound. Give it as the {found} it is."
            ),
            IdentityError::NotExact { at, why } => write!(
                f,
                "{at}: the sketch of the VCF could not be kept to its exact calls ({why}); nothing was compared. Run the step again."
            ),
            IdentityError::NoPairs { at, with } => {
                let whom = match with {
                    Other::Own => with.to_string(),
                    _ => format!("{with}, which carries the same label"),
                };
                write!(
                    f,
                    "{at}: no somalier comparison of the file with {whom} was given (og identity bind needs --pairs SAMPLE=PAIRS.tsv for each sample plan names, or --no-sites when the run has no sites file)"
                )
            }
            IdentityError::Failed(r) => write!(f, "{r}"),
        }
    }
}

impl std::error::Error for IdentityError {}

impl IdentityError {
    /// The same error, a [`Refusal`] that names no place placed at `at`:
    /// the caller's samplesheet row and column.
    pub fn placed(self, at: &At) -> IdentityError {
        match self {
            IdentityError::Failed(r) => IdentityError::Failed(r.or_at(at)),
            other => other,
        }
    }
}

/// Why the genotypes could not decide.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unsure {
    /// Fewer shared sites than [`MIN_IDENTITY_SITES`].
    Sites(i128),
    /// Fewer hets on one side than [`MIN_IDENTITY_HETS`].
    Hets(i128),
    /// A chip VCF on one side.
    Sparse,
    /// The other sample has no genotype record: its folder predates the
    /// check.
    NoAnchor,
    /// The sites both inputs called do not back the score: a score below
    /// [`SAME_PERSON`] while under [`MIN_JOINT_DISCORDANCE`] of them differ,
    /// or one above it while more differ. `differ` of `sites`.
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
            Unsure::Sparse => "a chip VCF".to_owned(),
            Unsure::NoAnchor => "no genotype check".to_owned(),
            Unsure::Joint { sites, differ } => format!(
                "{} of {} sites both inputs called differ",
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
    use super::*;

    /// Every refusal names the samplesheet row (and column), never a
    /// sample: each variant built with samples that carry one token prints
    /// none of it. The match has no wildcard, so a new variant cannot be
    /// left out.
    #[test]
    fn no_refusal_names_a_sample() {
        const SENT: &str = "QZSENT7";
        // The roster's text, as plan and bind read it.
        let text = format!("{SENT}A\n{SENT}B\n");
        let r = Some(text.as_str());
        let at = At::new(r, &format!("{SENT}B"), Some(Role::Vcf));
        let out = At::new(r, &format!("{SENT}C"), Some(Role::Gvcf));
        let row = Other::of(r, &format!("{SENT}A"));
        let earlier = Other::of(r, &format!("{SENT}Z"));
        assert_eq!(row, Other::Row(1));
        assert_eq!(earlier, Other::Earlier);
        let whys = [
            Unsure::Sites(412),
            Unsure::Hets(3),
            Unsure::Sparse,
            Unsure::NoAnchor,
            Unsure::Joint {
                sites: 5000,
                differ: 900,
            },
            Unsure::Panel(Whose::This),
            Unsure::Panel(Whose::Other),
            Unsure::Panel(Whose::Both),
            Unsure::Unsketched(Whose::This),
            Unsure::Unsketched(Whose::Other),
            Unsure::Unsketched(Whose::Both),
        ];
        let mut all = Vec::new();
        for a in [at.clone(), out.clone(), At::default()] {
            for other in [row, earlier, Other::Own] {
                all.extend([
                    IdentityError::TwoSamples {
                        at: a.clone(),
                        count: 2,
                    },
                    IdentityError::MixedReadGroups { at: a.clone() },
                    IdentityError::Columns {
                        at: a.clone(),
                        count: 0,
                    },
                    IdentityError::Columns {
                        at: a.clone(),
                        count: 2,
                    },
                    IdentityError::EmptyLabel { at: a.clone() },
                    IdentityError::Members {
                        at: a.clone(),
                        member: other,
                        count: 2,
                    },
                    IdentityError::Transposed {
                        at: a.clone(),
                        other,
                    },
                    IdentityError::NotOnePerson {
                        at: a.clone(),
                        relatedness: 0.05,
                        sites: 6412,
                    },
                    IdentityError::SameAsOther {
                        at: a.clone(),
                        other,
                        relatedness: 0.98,
                        sites: 6412,
                    },
                    IdentityError::ForeignOutput { at: a.clone() },
                    IdentityError::Changed { at: a.clone() },
                    IdentityError::Stale {
                        at: a.clone(),
                        with: Some(other),
                    },
                    IdentityError::Stale {
                        at: a.clone(),
                        with: None,
                    },
                    IdentityError::Unprovenanced { at: a.clone() },
                    IdentityError::NotExact {
                        at: a.clone(),
                        why: Refusal::new("the sketch is short"),
                    },
                    IdentityError::Failed(Refusal::new("cannot read the file").at(&a)),
                    IdentityError::NoPairs {
                        at: a.clone(),
                        with: other,
                    },
                    IdentityError::WrongFormat {
                        at: a.clone(),
                        given: "CRAM",
                        found: "BAM",
                    },
                ]);
                for why in whys {
                    for o in [Some(other), None] {
                        all.push(IdentityError::Unverified {
                            at: a.clone(),
                            other: o,
                            why,
                        });
                    }
                }
            }
        }
        all.push(IdentityError::OneGenomeTwoRows {
            a: 2,
            b: 1,
            relatedness: 0.98,
            sites: 6412,
        });
        for e in &all {
            let text = e.to_string();
            assert!(!text.contains(SENT), "a refusal names a sample: {text}");
            let named_row = match e {
                IdentityError::OneGenomeTwoRows { .. } => {
                    text.starts_with("samplesheet rows 2 and 1")
                }
                IdentityError::TwoSamples { .. }
                | IdentityError::MixedReadGroups { .. }
                | IdentityError::Columns { .. }
                | IdentityError::EmptyLabel { .. }
                | IdentityError::Members { .. }
                | IdentityError::Transposed { .. }
                | IdentityError::NotOnePerson { .. }
                | IdentityError::SameAsOther { .. }
                | IdentityError::Unverified { .. }
                | IdentityError::ForeignOutput { .. }
                | IdentityError::Changed { .. }
                | IdentityError::Stale { .. }
                | IdentityError::Unprovenanced { .. }
                | IdentityError::WrongFormat { .. }
                | IdentityError::NotExact { .. }
                | IdentityError::NoPairs { .. }
                | IdentityError::Failed(_) => {
                    text.starts_with("samplesheet row ") || text.starts_with("a samplesheet row")
                }
            };
            assert!(named_row, "a refusal that does not name its row: {text}");
        }
        assert!(
            all[0]
                .to_string()
                .starts_with("samplesheet row 2, column vcf: ")
        );
        for c in [pair::Caveat::NoSites, pair::Caveat::Thin(412)] {
            assert!(!c.message().contains(SENT));
        }
    }

    #[test]
    fn a_refusal_names_its_place_and_its_fixed_reason_only() {
        let at = At {
            row: Some(2),
            column: Some(Role::Cram),
        };
        let e = io::Error::new(io::ErrorKind::NotFound, "/data/QZSENT7/QZSENT7.cram");
        let r = Refusal::new("cannot read the file").at(&at).cause(&e);
        assert_eq!(
            r.to_string(),
            "samplesheet row 2, column cram: cannot read the file (entity not found)"
        );
        assert_eq!(
            Refusal::new("no comparison was given")
                .rows(&[2, 1])
                .to_string(),
            "samplesheet rows 2 and 1: no comparison was given"
        );
        assert_eq!(
            Refusal::new("the status is unknown")
                .rows(&[3])
                .columns(&[Role::Bam, Role::Vcf])
                .to_string(),
            "samplesheet row 3, columns bam and vcf: the status is unknown"
        );
        assert_eq!(
            Refusal::new("unrecognized argument")
                .argument(7)
                .to_string(),
            "argument 7: unrecognized argument"
        );
        assert_eq!(Refusal::new("a reason").to_string(), "a reason");
    }

    #[test]
    fn thousands_groups_digits() {
        assert_eq!(thousands(0), "0");
        assert_eq!(thousands(412), "412");
        assert_eq!(thousands(1000), "1,000");
        assert_eq!(thousands(6412), "6,412");
        assert_eq!(thousands(1234567), "1,234,567");
    }
}
