//! Step 32's summary of pypgx's results (`docs/32-pypgx.md`).
//!
//! ```text
//! og pgx pypgx-summary --outbase DIR --bam-genes "G ..." --vcf-genes "G ..."
//!                      --vcf VCF --out SUMMARY.tsv [--not-callable GENE ...]
//!                      [--depth-check CHECK.tsv] [--long-read]
//!                      [--gq-floor 20] [--pypgx-data DIR]
//! ```
//!
//! Per gene: the diplotype, phenotype and copy-number call pypgx wrote in
//! `DIR/<gene>/results.zip`, and for each star allele called the variants
//! that define it (pypgx's core variants on GRCh38), looked up in the VCF
//! pypgx read: how many it holds, the lowest GQ among them, the weakest one
//! with its AD, their FILTER, and `low-confidence: check the reads` when one
//! has a GQ below the floor. A gene in `--not-callable` (GSTT1 on a
//! reference without ALT contigs) is not callable on this reference, not
//! FAILED. With `--depth-check` (the file of `og pgx pypgx-depth`), a BAM
//! gene other than CYP2D6 whose depth the file does not call `ok` (or that
//! it does not list) is Indeterminate: its copy number and diplotype are
//! not a call, as for CYP2D6 after its own depth check.
//! With `--long-read` (the BAM's read groups say PacBio or ONT, so
//! the step called no gene from depth) every BAM gene is not callable on
//! long reads: pypgx's copy-number model reads short-read depth.
//!
//! It reads pypgx's own files instead of running pypgx's Python: the
//! results archive is a zip whose `data.tsv` is the sample table `pypgx
//! print-data` prints, and the star-allele definitions and phenotype rules
//! are pypgx's packaged `allele-table.csv` and `gene-table.csv`, found
//! beside the `pypgx` on `PATH` (`--pypgx-data` names the folder). The VCF
//! is read through its tabix index. pandas reads those tables, so a cell
//! pandas reads as missing (`N/A`, `NA`, empty, ...) is missing here too.
//!
//! This is `bin/pgx_outside_calls.py pypgx-summary` rewritten. On purpose:
//! a VCF without an index, or pypgx tables that cannot be found, give one
//! WARNING and `not looked up`, where the Python stopped with a traceback;
//! the summary is written whole or not at all.

use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{self, BufRead, Read, Write};
use std::path::{Path, PathBuf};

use og_io::Utf8;
use pycompat::csv::{Quoting, Reader};

use crate::pgx_rules::{
    self, CYP2D6_GT_VERIFIED, Error, PYPGX_EVIDENCE_HOLD, PYPGX_PHENOTYPE_GENES, TextLines,
    is_call, strip,
};

/// The summary's columns. `Core_dosage` comes last, so readers that count
/// columns keep the first eleven where they were: on the CYP2C19 row it is
/// the rs4244285-A copy number (`0`, `1` or `2`) that the VCF's passing
/// genotypes agree on, and it is empty everywhere else and whenever no
/// dosage was verified. `Defining_variants` is display text only.
pub const SUMMARY_HEADER: [&str; 12] = [
    "Gene",
    "Diplotype",
    "Phenotype",
    "CNV_call",
    "Source",
    "Status",
    "Defining_variants",
    "Min_GQ",
    "Weakest_variant",
    "Defining_filter",
    "Quality",
    "Core_dosage",
];
/// The status of a gene the reference cannot hold.
pub const NOT_CALLABLE: &str = "not callable on this reference";
/// The Phenotype, CNV_call and Status cells of a BAM gene whose depth
/// check (`og pgx pypgx-depth`) did not pass.
pub const DEPTH_PHENOTYPE: &str = "Indeterminate (depth check)";
pub const DEPTH_CNV: &str = "N/A (depth check)";
pub const DEPTH_STATUS: &str = "no call (depth check)";
/// The status of a BAM gene on a long-read BAM.
pub const LONG_READ: &str = "not callable on long reads by this path";
/// Its copy-number cell.
pub const LONG_READ_CNV: &str = "N/A (long reads: pypgx's copy-number model is for short reads)";
/// The quality flag of a call resting on a variant below the GQ floor.
pub const LOW_GQ: &str = "low-confidence: check the reads";
/// The quality flag of a call resting on a variant the VCF gives no GQ.
pub(crate) const NO_GQ: &str = "GQ not in the VCF: check the reads";
/// The GQ below which a defining variant flags the call.
pub const DEFAULT_GQ_FLOOR: i64 = 20;

/// The cells pandas' `read_csv` reads as missing (pandas 2.3, the pypgx
/// 0.26.0 image).
const PANDAS_NA: [&str; 19] = [
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN",
    "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
];

fn pandas_na(s: &str) -> bool {
    PANDAS_NA.contains(&s)
}

// --- star alleles and their evidence -----------------------------------------

/// The star alleles of a pypgx diplotype, each once: `*2x2/*4` gives `*2`,
/// `*4` (a copy count is not an allele), `*36+*10/*4` gives `*36`, `*10`,
/// `*4`; a no-call gives none.
pub(crate) fn star_alleles(diplotype: &str) -> Vec<String> {
    let d = strip(diplotype);
    if pgx_rules::no_call_text(d) || !d.contains('/') {
        return Vec::new();
    }
    let mut out: Vec<String> = Vec::new();
    for half in d.split('/') {
        for a in half.split('+') {
            let a = without_copy_count(strip(a));
            if !a.is_empty() && !out.iter().any(|x| x == a) {
                out.push(a.to_owned());
            }
        }
    }
    out
}

/// `re.sub(r"x(\d+|N)$", "", a)`: a trailing copy count cut.
fn without_copy_count(a: &str) -> &str {
    if let Some(head) = a.strip_suffix("xN") {
        return head;
    }
    let digits = a.len() - a.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    if digits > 0 && a[..a.len() - digits].ends_with('x') {
        return &a[..a.len() - digits - 1];
    }
    a
}

/// The predicted CYP2D6 phenotype for a diplotype independently of its
/// analytical evidence. Activity values are from the versioned CPIC snapshot,
/// and the cutoffs are CPIC's 2026 Table 1 (doi:10.1002/cpt.70291).
pub fn cyp2d6_phenotype(diplotype: &str) -> Option<&'static str> {
    const ACTIVITY: &str = include_str!("../data/cyp2d6-cpic.tsv");
    fn allele_score(allele: &str) -> Option<f64> {
        let allele = strip(allele);
        let lookup = |name: &str| {
            ACTIVITY
                .lines()
                .filter_map(|line| line.split_once('\t'))
                .find(|(a, _)| *a == name)
                .and_then(|(_, value)| value.trim_start_matches('≥').parse::<f64>().ok())
        };
        lookup(allele).or_else(|| {
            let (base, copies) = allele.rsplit_once('x')?;
            if copies.parse::<u32>().ok()? >= 3 {
                lookup(&format!("{base}x≥3"))
            } else {
                None
            }
        })
    }

    let (a, b) = diplotype.split_once('/')?;
    let score = allele_score(a)? + allele_score(b)?;
    Some(if score > 2.25 {
        "Ultrarapid Metabolizer"
    } else if score >= 1.25 {
        "Normal Metabolizer"
    } else if score > 0.0 {
        "Intermediate Metabolizer"
    } else {
        "Poor Metabolizer"
    })
}

/// Qualify the evidence for a one-caller result and interpret its phenotype.
/// The called variants do not establish that a chromosome carries *1, because
/// that allele has no defining ALT on GRCh38. Keep the raw diplotype for Cyrius
/// comparison, but require positive evidence before giving it a phenotype here.
/// `dosage_gap` ([`cyp2d6_dosage_gap`]) is why the genotypes do not verify
/// the copies of the defining variants: it goes into the filter cell, and
/// the call is then not verified.
fn cyp2d6_evidence(
    diplotype: &str,
    evidence: &mut [String],
    dosage_gap: Option<String>,
) -> &'static str {
    if star_alleles(diplotype).iter().any(|a| a == "*1") {
        const REFERENCE_UNVERIFIED: &str = "CYP2D6 reference allele not verified";
        if matches!(evidence[3].as_str(), "PASS" | "none") {
            evidence[3] = REFERENCE_UNVERIFIED.to_owned();
        } else {
            let _ = write!(evidence[3], "; {REFERENCE_UNVERIFIED}");
        }
    } else if evidence[3] == "PASS" && evidence[4] == "ok" {
        let Some(gap) = dosage_gap else {
            evidence[4] = CYP2D6_GT_VERIFIED.to_owned();
            return cyp2d6_phenotype(diplotype).unwrap_or("Indeterminate (no CPIC activity value)");
        };
        evidence[3] = gap;
    }
    "Indeterminate (CYP2D6 variant evidence)"
}

/// Why the VCF's genotypes do not verify how many copies carry each
/// defining variant of a CYP2D6 call; `None` when they do.
///
/// A plain two-copy call (`*2/*4`: one star allele on each side, each
/// defined by variants) needs every defining variant on as many copies as
/// sides list it: `*4/*4` needs its variant on both, `*2/*4` on one. A
/// genotype that names the ALT on another number of copies contradicts the
/// call, even though the ALT is there.
///
/// A call with a duplication (`*2x2`), a hybrid or tandem (`*36+*10`), an
/// allele pypgx's table marks structural, or an allele defined by no variant
/// (the `*5` deletion) has copies a diploid genotype cannot count, so its
/// genotypes verify nothing. `*1` is held before this rule
/// ([`cyp2d6_evidence`]).
///
/// `structural(allele)` is the table's `SV` mark ([`Tables::structural`]);
/// a table that does not say verifies nothing either. `observed(variant)` is
/// what the VCF's records say of the variant's ALT ([`AltSeen`]), or `None`
/// without a record, which the filter cell already reports.
/// Identity of a single diploid VCF record carrying a defining ALT, used to
/// detect a joint `1/2` genotype (opposite copies on one record without `PS`).
#[derive(Debug, Clone, PartialEq, Eq)]
struct JointRecord {
    chrom: String,
    pos: u64,
    ref_allele: String,
    alts: String,
    alt: usize,
    gt_alleles: (usize, usize),
}

fn same_joint_record(a: &JointRecord, b: &JointRecord) -> bool {
    a.chrom == b.chrom
        && a.pos == b.pos
        && a.ref_allele == b.ref_allele
        && a.alts == b.alts
        && a.alt != b.alt
        && (a.gt_alleles == (a.alt, b.alt) || a.gt_alleles == (b.alt, a.alt))
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct SingleCopyEvidence {
    is_first: bool,
    record: Option<JointRecord>,
    support: AltSupport,
}

/// Strict phase verification for single-copy defining sites:
/// - 0 or 1 single-copy site needs no `PS`.
/// - A single joint diploid `1/2` record proves opposite copies for that pair
///   without `PS` (and contradicts two variants belonging to the same allele).
/// - Two or more single-copy sites across separate records (or 3+ total)
///   require one shared `PhaseSet` placing each allele's sites on opposite
///   copies, rejecting unphased, disconnected, or contradictory phase.
fn verify_strict_phase(items: &[SingleCopyEvidence]) -> bool {
    if items.len() <= 1 {
        return true;
    }
    for i in 0..items.len() {
        for j in (i + 1)..items.len() {
            if let (Some(ra), Some(rb)) = (&items[i].record, &items[j].record)
                && same_joint_record(ra, rb)
                && items[i].is_first == items[j].is_first
            {
                return false;
            }
        }
    }
    if items.len() == 2
        && let (Some(ra), Some(rb)) = (&items[0].record, &items[1].record)
        && same_joint_record(ra, rb)
        && items[0].is_first != items[1].is_first
    {
        return true;
    }
    let mut expected: Option<(PhaseSet, bool)> = None;
    for item in items {
        let AltSupport::Phased { phase_set, first } = item.support else {
            return false;
        };
        let orientation = (phase_set, first == item.is_first);
        match expected {
            None => expected = Some(orientation),
            Some(prev) if prev == orientation => {}
            Some(_) => return false,
        }
    }
    true
}

fn cyp2d6_dosage_gap<C>(
    ctx: &mut C,
    diplotype: &str,
    mut variants_of: impl FnMut(&str) -> Option<Vec<String>>,
    mut structural: impl FnMut(&str) -> Option<bool>,
    mut observed: impl FnMut(&mut C, &str) -> Result<Option<AltSeen>, Error>,
    mut other_sites: impl FnMut(&mut C, &[String]) -> Result<OtherSites, Error>,
) -> Result<Option<String>, Error> {
    const NOT_VERIFIED: &str = "CYP2D6 copies of the defining variants not verified";
    let not_plain = || Ok(Some(format!("{NOT_VERIFIED}: not a plain two-copy call")));
    let diplotype = strip(diplotype);
    if !cyp2d6_two_copy_call(diplotype) {
        return not_plain();
    }
    let Some((a, b)) = diplotype.split_once('/') else {
        return not_plain();
    };
    let (a, b) = (strip(a), strip(b));
    let (Some(va), Some(vb)) = (variants_of(a), variants_of(b)) else {
        return Ok(Some(format!(
            "{NOT_VERIFIED}: pypgx's allele table lacks defining variants for {diplotype}"
        )));
    };
    if va.is_empty() || vb.is_empty() {
        return not_plain();
    }
    for allele in [a, b] {
        match structural(allele) {
            Some(false) => {}
            Some(true) => return not_plain(),
            None => {
                return Ok(Some(format!(
                    "{NOT_VERIFIED}: pypgx's allele table does not say whether {allele} is a structural allele"
                )));
            }
        }
    }
    let mut conflicts = Vec::new();
    let mut single_copy = Vec::new();
    for v in va.iter().chain(vb.iter().filter(|v| !va.contains(v))) {
        let in_a = va.contains(v);
        let in_b = vb.contains(v);
        let want = usize::from(in_a) + usize::from(in_b);
        match observed(ctx, v)? {
            None => conflicts.push(format!(
                "{} is not in the VCF, the call needs {want}",
                variant_name(v)
            )),
            Some(AltSeen::One {
                copies: Some(copies),
                support,
                record,
                ..
            }) if copies == want => {
                if want == 1 {
                    match support {
                        Some(support) => single_copy.push(SingleCopyEvidence {
                            is_first: in_a,
                            record,
                            support,
                        }),
                        None => conflicts.push(format!(
                            "{} gives no phased or heterozygous support, the call needs 1",
                            variant_name(v)
                        )),
                    }
                }
            }
            Some(AltSeen::One {
                gt,
                copies: Some(copies),
                ..
            }) => conflicts.push(format!(
                "{} GT {gt} has {copies} ALT cop{}, the call needs {want}",
                variant_name(v),
                if copies == 1 { "y" } else { "ies" }
            )),
            Some(AltSeen::One {
                gt, copies: None, ..
            }) if gt.is_empty() => conflicts.push(format!(
                "{} has no genotype of exactly one sample, the call needs {want}",
                variant_name(v)
            )),
            Some(AltSeen::One {
                gt, copies: None, ..
            }) => conflicts.push(format!(
                "{} GT {gt} gives no ALT copy number, the call needs {want}",
                variant_name(v)
            )),
            Some(AltSeen::Several(records)) => conflicts.push(format!(
                "{} is in {records} records, which give no one ALT copy number, the call needs {want}",
                variant_name(v)
            )),
        }
    }
    if !conflicts.is_empty() {
        return Ok(Some(format!(
            "CYP2D6 ALT copies do not fit {diplotype}: {}",
            conflicts.join("; ")
        )));
    }
    if !verify_strict_phase(&single_copy) {
        return Ok(Some(format!(
            "CYP2D6 phase does not verify {diplotype}: defining variants are not phased onto the expected copies"
        )));
    }
    let explained: Vec<String> = va.into_iter().chain(vb).collect();
    match other_sites(ctx, &explained)? {
        OtherSites::Alt => {
            return Ok(Some(format!(
                "CYP2D6 defining sites have an unexplained ALT call for {diplotype}"
            )));
        }
        OtherSites::Invalid => {
            return Ok(Some(format!(
                "CYP2D6 defining sites have an invalid VCF header or overlapping record for {diplotype}"
            )));
        }
        OtherSites::Reference | OtherSites::Unassessed => {}
    }
    Ok(None)
}

/// What the VCF's records say of one defining variant's ALT.
#[derive(Debug, Clone, PartialEq, Eq)]
enum AltSeen {
    /// One record lists the ALT: its GT, the ALT copies that GT gives
    /// (`None` for a GT that is not two called alleles), its phase support,
    /// and its record identity. The GT is empty when the record has none,
    /// or does not have exactly one sample.
    One {
        gt: String,
        copies: Option<usize>,
        support: Option<AltSupport>,
        record: Option<JointRecord>,
    },
    /// This many records list the ALT. Each is its own count, so none of
    /// them is the count, whichever comes first.
    Several(usize),
}

/// The CYP2D6 alleles the allele table of pypgx 0.26.0 marks structural
/// (`SV`): the whole-gene deletion and the CYP2D6-CYP2D7 hybrids. Where the
/// table is at hand its own mark decides too (`cyp2d6_dosage_gap`). A
/// saved summary has no table, so there the names decide.
pub const CYP2D6_STRUCTURAL: [&str; 6] = ["*5", "*13", "*36", "*61", "*63", "*68"];

/// A CYP2D6 call a diploid genotype can count: one plain star allele on
/// each side ([`plain_star_allele`]), which is no structural allele
/// ([`CYP2D6_STRUCTURAL`]) and not `*1`, which no variant defines. The name
/// alone decides here; an allele that pypgx's table marks structural is
/// also refused by `cyp2d6_dosage_gap`, which has the table.
pub fn cyp2d6_two_copy_call(diplotype: &str) -> bool {
    let Some((a, b)) = strip(diplotype).split_once('/') else {
        return false;
    };
    [strip(a), strip(b)].iter().all(|x| {
        let core = x.split('.').next().unwrap_or(x);
        plain_star_allele(x) && core != "*1" && !CYP2D6_STRUCTURAL.contains(&core)
    })
}

/// A star allele written as one copy of one allele: `*`, a number, and at
/// most one suballele number after a dot (`*4`, `*4.013`). Every other
/// spelling is refused, whatever it means: a copy count (`*2x2`, `*1x≥3`,
/// `*4xN`), a tandem or hybrid (`*36+*10`), a second diplotype (`/`, `;`),
/// a letter or any other sign. The rule names what is allowed, so a
/// notation it does not know never passes.
pub fn plain_star_allele(allele: &str) -> bool {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let Some(name) = allele.strip_prefix('*') else {
        return false;
    };
    match name.split_once('.') {
        Some((number, suballele)) => digits(number) && digits(suballele),
        None => digits(name),
    }
}

/// pypgx's copy-number call of CYP2D6 says two plain copies: only an
/// explicit `Normal` does.
pub fn cyp2d6_cnv_normal(cnv: &str) -> bool {
    strip(cnv).eq_ignore_ascii_case("normal")
}

/// Why pypgx's copy-number call of CYP2D6 does not show two plain copies;
/// `None` only for an explicit `Normal`. Another call is
/// a deletion, a duplication, a hybrid, or a copy number pypgx could not
/// settle. No call (`N/A`, `.`, an empty cell) shows nothing: the genotypes
/// cannot count copies that nothing measured.
fn cyp2d6_cnv_gap(cnv: &str) -> Option<String> {
    let c = strip(cnv);
    if cyp2d6_cnv_normal(c) {
        None
    } else if c.is_empty() || c == "." || c.eq_ignore_ascii_case("n/a") {
        Some("pypgx gave no copy-number call".to_owned())
    } else {
        Some(format!("pypgx's copy-number call is {c}"))
    }
}

/// Parses a single VCF allele index (`0..=max_allele`), requiring nonempty ASCII
/// digits so malformed tokens like `+1` are never accepted.
fn parse_allele_index(tok: &str, max_allele: usize) -> Option<usize> {
    if tok.is_empty() || !tok.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    tok.parse::<usize>().ok().filter(|&i| i <= max_allele)
}

/// Whether a complete GT names the defining ALT. A listed ALT is not a
/// sample call, and a partially missing genotype cannot establish it.
fn genotype_calls_alt(genotype: &str, alt: usize, n_alts: usize) -> bool {
    let mut present = false;
    for a in genotype.split(['/', '|']) {
        let Some(i) = parse_allele_index(a, n_alts) else {
            return false;
        };
        present |= i == alt;
    }
    present
}

/// What the VCF says at one defining variant.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    /// The FILTER column (`PASS`, `.`, or the filters).
    pub filter: String,
    /// The first sample's GQ, when it has one.
    pub gq: Option<i64>,
    /// The first sample's AD, `.` without one.
    pub ad: String,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum AltSupport {
    Homozygous,
    Heterozygous,
    Phased { phase_set: PhaseSet, first: bool },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PhaseSet {
    Implicit,
    Explicit(u32),
}

#[derive(Default)]
struct FormatFields {
    gt: Option<usize>,
    ft: Option<usize>,
    gq: Option<usize>,
    ps: Option<usize>,
    psl: Option<usize>,
    ad: Option<usize>,
    len: Option<usize>,
}

/// Parses evidence FORMAT keys once, rejecting duplicate keys (`GT`, `FT`,
/// `GQ`, `PS`, `PSL`, `AD`, `LEN`) so a repeated key cannot supply
/// contradictory proof or hide a called ALT.
fn parse_evidence_format(format: &str) -> Option<FormatFields> {
    let mut out = FormatFields::default();
    for (i, key) in format.split(':').enumerate() {
        let slot = match key {
            "GT" => &mut out.gt,
            "FT" => &mut out.ft,
            "GQ" => &mut out.gq,
            "PS" => &mut out.ps,
            "PSL" => &mut out.psl,
            "AD" => &mut out.ad,
            "LEN" => &mut out.len,
            _ => continue,
        };
        if slot.replace(i).is_some() {
            return None;
        }
    }
    Some(out)
}

/// Whether a present GT string contains malformed allele tokens (such as `+1`,
/// out-of-range allele indices, or empty allele slots) or non-diploid ploidy
/// other than a single missing `.`.
fn is_malformed_gt(gt: &str, max_allele: usize) -> bool {
    if gt.is_empty() {
        return true;
    }
    if gt == "." {
        return false;
    }
    let mut count = 0usize;
    for tok in gt.split(['/', '|']) {
        count += 1;
        if tok != "." && parse_allele_index(tok, max_allele).is_none() {
            return true;
        }
    }
    count != 2
}

struct Observation {
    site: Site,
    gt: String,
    phase_set: Option<PhaseSet>,
    alt: usize,
    allele_count: usize,
    sample_pass: bool,
    invalid_format: bool,
    gt_present: bool,
    record_key: (String, u64, String, String),
}

impl Observation {
    fn has_malformed_gt(&self) -> bool {
        self.gt_present && is_malformed_gt(&self.gt, self.allele_count.saturating_sub(1))
    }

    fn has_malformed_evidence(&self) -> bool {
        self.invalid_format || self.has_malformed_gt()
    }

    fn mentions_alt(&self) -> bool {
        if self.invalid_format {
            return false;
        }
        let max_allele = self.allele_count.saturating_sub(1);
        self.gt
            .split(['/', '|'])
            .any(|a| parse_allele_index(a, max_allele) == Some(self.alt))
    }

    /// Review-only ALT signal: also flags malformed tokens (such as `+1`)
    /// that previously parsed as the marker ALT, even below the GQ floor or
    /// under failed filters. Never used to establish a verified dosage.
    fn mentions_alt_for_review(&self) -> bool {
        if self.invalid_format {
            return false;
        }
        self.gt
            .split(['/', '|'])
            .any(|a| a.parse::<usize>().ok() == Some(self.alt))
    }

    fn site_diploid_gt(&self) -> Option<(Option<usize>, Option<usize>)> {
        if self.has_malformed_evidence() || self.site.filter != "PASS" || !self.sample_pass {
            return None;
        }
        let max_allele = self.allele_count.saturating_sub(1);
        let allele = |a: &str| {
            if a == "." {
                Some(None)
            } else {
                parse_allele_index(a, max_allele).map(Some)
            }
        };
        let (a, b) = self.gt.split_once(['/', '|'])?;
        Some((allele(a)?, allele(b)?))
    }

    fn meets_gq_floor(&self, floor: i64) -> bool {
        self.site.gq.is_some_and(|gq| gq >= floor)
    }

    fn diploid_gt(&self, floor: i64) -> Option<(Option<usize>, Option<usize>)> {
        self.meets_gq_floor(floor)
            .then(|| self.site_diploid_gt())
            .flatten()
    }

    fn diploid(&self, floor: i64) -> Option<(usize, usize)> {
        let (a, b) = self.diploid_gt(floor)?;
        Some((a?, b?))
    }

    fn alt_copies(&self, floor: i64) -> Option<usize> {
        let (a, b) = self.diploid(floor)?;
        Some(usize::from(a == self.alt) + usize::from(b == self.alt))
    }

    fn alt_dosage_bounds(&self, floor: i64) -> Option<std::ops::RangeInclusive<usize>> {
        let (a, b) = self.diploid_gt(floor)?;
        let alleles = [a, b];
        let known_alt = alleles.into_iter().filter(|a| *a == Some(self.alt)).count();
        let unknown = alleles.into_iter().filter(Option::is_none).count();
        Some(known_alt..=known_alt + unknown)
    }

    fn support(&self, floor: i64) -> Option<AltSupport> {
        let (a, b) = self.diploid(floor)?;
        if a == self.alt && b == self.alt {
            return Some(AltSupport::Homozygous);
        }
        // One copy carries the defining ALT. The other copy may be REF or
        // another ALT at this position; the phase check decides the rest.
        if a != self.alt && b != self.alt {
            return None;
        }
        Some(match self.phase_set.filter(|_| self.gt.contains('|')) {
            Some(phase_set) => AltSupport::Phased {
                phase_set,
                first: a == self.alt,
            },
            None => AltSupport::Heterozygous,
        })
    }

    fn joint_record(&self, floor: i64) -> Option<JointRecord> {
        let gt_alleles = self.diploid(floor)?;
        Some(JointRecord {
            chrom: self.record_key.0.clone(),
            pos: self.record_key.1,
            ref_allele: self.record_key.2.clone(),
            alts: self.record_key.3.clone(),
            alt: self.alt,
            gt_alleles,
        })
    }

    /// Single-X support for male G6PD (`<allele>/MALE` or `MALE/<allele>`):
    /// accepts haploid `1` (single allele matching `self.alt`) or single-X
    /// homozygous diploid `1/1`, passing FILTER, FT, and GQ floor. Holds
    /// heterozygous `0/1`, `0/0`, haploid `0`, and partial/invalid GTs.
    fn male_single_x_supported(&self, floor: i64) -> bool {
        if self.site.filter != "PASS" || !self.sample_pass || !self.meets_gq_floor(floor) {
            return false;
        }
        if !self.gt.contains(['/', '|']) {
            let max_allele = self.allele_count.saturating_sub(1);
            return parse_allele_index(&self.gt, max_allele) == Some(self.alt);
        }
        self.diploid(floor) == Some((self.alt, self.alt))
    }
}

/// Genes whose pypgx 0.26.0 phenotype rests on allele functions CPIC has
/// since changed (CYP2B6 `*22`, `*24`, `*35`, `*37`; SLCO1B1 `*39`, `*41`,
/// `*45`). Step 32 marks their label in its table; og-pgx's comparison and
/// step 27's warning read the same mark (its `LEGACY_PYPGX_LABEL`). A result
/// with no diplotype gets no mark: its label rests on no allele function.
pub const LEGACY_PYPGX_GENES: [&str; 2] = ["CYP2B6", "SLCO1B1"];
/// The mark on such a label.
pub const LEGACY_PYPGX_LABEL: &str = "legacy pypgx 0.26.0 label";
/// The NUDT15 phenotype of a diplotype with `*2`: CPIC retired the allele
/// before its 2025 thiopurine update was published (corrected Table 1,
/// doi:10.1002/cpt.70298), though its API still lists the old rows.
const NUDT15_STAR2_RETIRED: &str =
    "Indeterminate (NUDT15 *2 is a retired allele name; CPIC gives it no current phenotype)";
/// The TPMT or NUDT15 phenotype when the genotype evidence does not
/// support the caller's diplotype.
const THIOPURINE_UNVERIFIED: &str = "Indeterminate (thiopurine diplotype evidence)";
/// The TPMT or NUDT15 phenotype of a diplotype CPIC's table does not list.
const THIOPURINE_UNLISTED: &str = "Indeterminate (diplotype not in the CPIC thiopurine table)";
/// The TPMT or NUDT15 phenotype of a diplotype with `*1` when a defining
/// site of the gene has no passing reference call.
const THIOPURINE_REFERENCE: &str =
    "Indeterminate (*1 not verified: a defining site has no passing reference call)";

/// What the VCF says at the gene's defining sites.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OtherSites {
    /// Every one that the diplotype's own alleles do not use has a passing,
    /// complete reference call at the GQ floor.
    Reference,
    /// One of those has no such call: missing from the VCF, no-called,
    /// failed, low GQ, or no VCF or allele table at all.
    Unassessed,
    /// Malformed or multi-sample VCF header/record, unparseable POS, or
    /// malformed/out-of-range GT (e.g. `0/2` on a 1-ALT row) tracked
    /// separately from an absent variant-only site.
    Invalid,
    /// Any one, the diplotype's own sites too, is called with an ALT that
    /// neither of its alleles explains.
    Alt,
}

/// Pinned PyPGx 0.26.0 GRCh38 repeat synonyms for UGT1A1
/// (`variant-table.csv:1220-1221`, `allele-table.csv:1319-1321`):
/// `*28` (`2-233760233-C-CAT` <-> `2-233760233-CAT-CATAT`) and
/// `*37` (`2-233760233-C-CATAT` <-> `2-233760233-CAT-CATATAT`).
const UGT1A1_SYNONYMS: [(&str, &str); 2] = [
    ("2-233760233-C-CAT", "2-233760233-CAT-CATAT"),
    ("2-233760233-C-CATAT", "2-233760233-CAT-CATATAT"),
];

fn variant_aliases(variant: &str) -> Vec<String> {
    let norm = variant.trim_start_matches("chr");
    let mut out = vec![norm.to_owned()];
    for (canonical, alias) in UGT1A1_SYNONYMS {
        if norm == canonical {
            out.push(alias.to_owned());
        } else if norm == alias {
            out.push(canonical.to_owned());
        }
    }
    out
}

fn expand_explained_variants(variants: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    for v in variants {
        for alias in variant_aliases(v) {
            if !out.contains(&alias) {
                out.push(alias);
            }
        }
    }
    out
}

/// One side of a `/`-separated diplotype resolved against PyPGx's allele table
/// with whole-haplotype lookup first (preserving names like `DPYD`
/// `c.1905+1G>A (*2A)` and `UGT1A1` `*80+*28` verbatim before any `+`/copy
/// structural splitting).
#[derive(Debug, Clone, PartialEq, Eq)]
struct ResolvedSide {
    raw: String,
    components: Vec<String>,
    variants: Option<Vec<String>>,
    structural: bool,
}

fn resolve_haplotype_side(gene: &str, raw_side: &str, tables: &Tables) -> ResolvedSide {
    let side = strip(raw_side);
    if let Some(vs) = tables.core_variants(gene, side) {
        let structural = tables.structural(gene, side) != Some(false);
        return ResolvedSide {
            raw: side.to_owned(),
            components: vec![side.to_owned()],
            variants: Some(vs),
            structural,
        };
    }
    // Fall back to recognized structural syntax: trailing copy suffix (`x2`, `xN`)
    // and/or `+`-separated tandem components where every component exists in the table.
    let mut components = Vec::new();
    let mut variants = Vec::new();
    let mut saw_structural = false;
    let parts: Vec<&str> = side.split('+').map(strip).collect();
    if parts.len() > 1 {
        saw_structural = true;
    }
    let mut all_known = !parts.is_empty();
    for part in parts {
        let base = without_copy_count(part);
        if base != part {
            saw_structural = true;
        }
        if base.is_empty() {
            all_known = false;
            break;
        }
        match tables.core_variants(gene, base) {
            Some(vs) => {
                components.push(base.to_owned());
                for v in vs {
                    if !variants.contains(&v) {
                        variants.push(v);
                    }
                }
            }
            None => {
                all_known = false;
                break;
            }
        }
    }
    if all_known && saw_structural {
        return ResolvedSide {
            raw: side.to_owned(),
            components,
            variants: Some(variants),
            structural: true,
        };
    }
    ResolvedSide {
        raw: side.to_owned(),
        components: vec![side.to_owned()],
        variants: None,
        structural: false,
    }
}

/// Unique component allele names of `diplotype` resolved whole-haplotype-first
/// against `tables` for `defining_evidence`.
fn resolved_alleles_for_evidence(gene: &str, diplotype: &str, tables: &Tables) -> Vec<String> {
    let d = strip(diplotype);
    if pgx_rules::no_call_text(d) || !d.contains('/') {
        return Vec::new();
    }
    let mut out = Vec::new();
    for half in d.split('/') {
        let resolved = resolve_haplotype_side(gene, half, tables);
        for comp in resolved.components {
            if !comp.is_empty() && !out.iter().any(|x| x == &comp) {
                out.push(comp);
            }
        }
    }
    out
}

fn scan_gene_other_sites(
    gene: &str,
    explained: &[String],
    tables: &Tables,
    vcf: &mut Vcf,
    floor: i64,
    haploid_ok: bool,
    path: &str,
) -> Result<Option<String>, Error> {
    if !vcf.single_sample {
        return Ok(Some(format!(
            "{gene} defining sites not verified: VCF does not have exactly one sample"
        )));
    }
    let sites = tables.gene_core_variants(gene);
    if sites.is_empty() {
        return Ok(Some(format!(
            "{gene} defining sites not verified: pypgx allele table has no defining sites"
        )));
    }
    for site in sites {
        match vcf
            .reference_call_with_ploidy(&site, explained, floor, haploid_ok)
            .map_err(|e| Error::io(&e, path))?
        {
            OtherSites::Alt => {
                return Ok(Some(format!(
                    "{gene} defining site {} has an unexplained ALT call",
                    variant_name(&site)
                )));
            }
            OtherSites::Invalid => {
                return Ok(Some(format!(
                    "{gene} defining site {} has an invalid VCF record or genotype",
                    variant_name(&site)
                )));
            }
            OtherSites::Reference | OtherSites::Unassessed => {}
        }
    }
    Ok(None)
}

/// Verifies defining-site VCF evidence for the nine PyPGx phenotype-rule genes
/// beyond CYP2D6, TPMT, and NUDT15. Returns `Ok(None)` when verified, or
/// `Ok(Some(reason))` to hold the phenotype as `PYPGX_EVIDENCE_HOLD` while
/// keeping `Status = "called"` and raw `Diplotype`/`CNV_call`.
#[allow(clippy::too_many_arguments)]
fn verify_phenotype_gene(
    gene: &str,
    diplotype: &str,
    cnv: &str,
    source: &str,
    tables: Option<&Tables>,
    vcf: Option<&mut Vcf>,
    floor: i64,
    vcf_path: &str,
) -> Result<Option<String>, Error> {
    let (Some(t), Some(v)) = (tables, vcf) else {
        return Ok(Some(format!(
            "{gene} defining-site evidence unavailable: VCF or pypgx allele table missing"
        )));
    };
    if !v.single_sample {
        return Ok(Some(format!(
            "{gene} defining-site evidence unavailable: VCF does not have exactly one sample"
        )));
    }
    let Some((raw_a, raw_b)) = strip(diplotype).split_once('/') else {
        return Ok(Some(format!(
            "{gene} diplotype {diplotype} is not a two-part call"
        )));
    };
    let side_a = resolve_haplotype_side(gene, raw_a, t);
    let side_b = resolve_haplotype_side(gene, raw_b, t);
    let (Some(va), Some(vb)) = (&side_a.variants, &side_b.variants) else {
        return Ok(Some(format!(
            "{gene} allele not in pypgx's table for {diplotype}"
        )));
    };
    let raw_explained: Vec<String> = va.iter().chain(vb.iter()).cloned().collect();
    let explained = expand_explained_variants(&raw_explained);
    let cnv_s = strip(cnv);
    let cnv_empty = cnv_s.is_empty() || cnv_s == "." || cnv_s.eq_ignore_ascii_case("n/a");

    // Handle G6PD ploidy/sex markers BEFORE the generic structural branch.
    if gene == "G6PD" {
        let a_male = side_a.raw == "MALE";
        let b_male = side_b.raw == "MALE";
        if a_male && b_male {
            return Ok(Some("G6PD diplotype names MALE on both sides".to_owned()));
        }
        if a_male || b_male {
            // Male haploid G6PD (`<allele>/MALE` or `MALE/<allele>`).
            if (source == "BAM" && !cnv_s.eq_ignore_ascii_case("male"))
                || (!cnv_empty && !cnv_s.eq_ignore_ascii_case("male"))
            {
                return Ok(Some(format!(
                    "G6PD MALE diplotype conflicts with CNV call {cnv_s}"
                )));
            }
            if let Some(why) = scan_gene_other_sites(gene, &explained, t, v, floor, true, vcf_path)?
            {
                return Ok(Some(why));
            }
            let active = if a_male { &side_b } else { &side_a };
            if active.structural {
                return Ok(Some(format!(
                    "G6PD structural call {diplotype} cannot be verified from VCF genotypes"
                )));
            }
            let active_vars = active.variants.as_deref().unwrap_or(&[]);
            for var in active_vars {
                let rows = v
                    .observations(var, false, ObservationSearch::AllMatching)
                    .map_err(|e| Error::io(&e, vcf_path))?;
                match rows.as_slice() {
                    [row] if row.male_single_x_supported(floor) => {}
                    [] => {
                        return Ok(Some(format!(
                            "G6PD defining variant {} is not in the VCF",
                            variant_name(var)
                        )));
                    }
                    [_] => {
                        return Ok(Some(format!(
                            "G6PD male single-X genotype at {} does not verify {diplotype}",
                            variant_name(var)
                        )));
                    }
                    many => {
                        return Ok(Some(format!(
                            "G6PD defining variant {} has {} records",
                            variant_name(var),
                            many.len()
                        )));
                    }
                }
            }
            return Ok(None);
        }
        // Female / AssumeNormal G6PD diploid call.
        let female_cnv_ok = cnv_s.eq_ignore_ascii_case("female")
            || cnv_s.eq_ignore_ascii_case("assumenormal")
            || cnv_s.eq_ignore_ascii_case("normal");
        if (source == "BAM" || !cnv_empty) && !female_cnv_ok {
            return Ok(Some(format!(
                "G6PD diploid diplotype {diplotype} conflicts with CNV call {cnv_s}"
            )));
        }
    }

    // Scan unexplained ALTs and invalid records on EVERY branch (including structural).
    if let Some(why) = scan_gene_other_sites(gene, &explained, t, v, floor, false, vcf_path)? {
        return Ok(Some(why));
    }

    // Non-G6PD BAM copy-number and structural allele checks.
    if gene != "G6PD" && source == "BAM" && !cnv_s.eq_ignore_ascii_case("normal") {
        return Ok(Some(format!(
            "{gene} copy-number call {cnv_s} cannot be verified from diploid VCF genotypes"
        )));
    }
    if side_a.structural || side_b.structural {
        return Ok(Some(format!(
            "{gene} structural call {diplotype} cannot be verified from diploid VCF genotypes"
        )));
    }

    // Plain diploid dosage and strict phase verification across both sides.
    let mut single_copy = Vec::new();
    for var in va.iter().chain(vb.iter().filter(|x| !va.contains(x))) {
        let in_a = va.contains(var);
        let in_b = vb.contains(var);
        let want = usize::from(in_a) + usize::from(in_b);
        let rows = v
            .observations(var, false, ObservationSearch::AllMatching)
            .map_err(|e| Error::io(&e, vcf_path))?;
        match rows.as_slice() {
            [] => {
                return Ok(Some(format!(
                    "{gene} defining variant {} is not in the VCF, the call needs {want}",
                    variant_name(var)
                )));
            }
            [row] => {
                if row.alt_copies(floor) != Some(want) {
                    return Ok(Some(format!(
                        "{gene} defining variant {} GT {} does not verify {want} ALT cop{}",
                        variant_name(var),
                        row.gt,
                        if want == 1 { "y" } else { "ies" }
                    )));
                }
                if want == 1 {
                    let Some(support) = row.support(floor) else {
                        return Ok(Some(format!(
                            "{gene} defining variant {} gives no single-copy support",
                            variant_name(var)
                        )));
                    };
                    single_copy.push(SingleCopyEvidence {
                        is_first: in_a,
                        record: row.joint_record(floor),
                        support,
                    });
                }
            }
            many => {
                return Ok(Some(format!(
                    "{gene} defining variant {} is in {} records, which give no one ALT copy number",
                    variant_name(var),
                    many.len()
                )));
            }
        }
    }
    if !verify_strict_phase(&single_copy) {
        return Ok(Some(format!(
            "{gene} phase does not verify {diplotype}: defining variants are not phased onto the expected copies"
        )));
    }
    Ok(None)
}

/// The gene's defining sites, looked up in the VCF. At the sites the
/// alleles of `diplotype` use, only an ALT they do not explain counts here:
/// the copy that carries it is not a reference copy. pypgx imputes a site
/// the VCF lacks, so `*1` there is a default, not a call (CPIC thiopurine
/// guideline, testing caveats).
fn thiopurine_other_sites(
    gene: &str,
    diplotype: &str,
    tables: Option<&Tables>,
    vcf: Option<&mut Vcf>,
    floor: i64,
) -> io::Result<OtherSites> {
    let (Some(t), Some(v)) = (tables, vcf) else {
        return Ok(OtherSites::Unassessed);
    };
    let Some((a, b)) = diplotype.split_once('/') else {
        return Ok(OtherSites::Unassessed);
    };
    let (Some(first), Some(second)) = (
        t.core_variants(gene, strip(a)),
        t.core_variants(gene, strip(b)),
    ) else {
        return Ok(OtherSites::Unassessed);
    };
    let explained: Vec<String> = first.into_iter().chain(second).collect();
    let sites = t.gene_core_variants(gene);
    // A table with only the reference allele provides no sites to verify.
    if sites.is_empty() {
        return Ok(OtherSites::Unassessed);
    }
    let mut out = OtherSites::Reference;
    for site in sites {
        match v.reference_call(&site, &explained, floor)? {
            OtherSites::Alt => return Ok(OtherSites::Alt),
            OtherSites::Invalid => {
                out = OtherSites::Invalid;
            }
            OtherSites::Unassessed if !explained.contains(&site) && out != OtherSites::Invalid => {
                out = OtherSites::Unassessed;
            }
            _ => {}
        }
    }
    Ok(out)
}

/// CPIC's current phenotype of a TPMT or NUDT15 diplotype, from the dated
/// snapshot in `thiopurine-cpic.tsv`. pypgx 0.26.0's own label rests on
/// allele functions CPIC changed in 2025 and 2026, so it is never kept for
/// a diplotype: one the snapshot does not list, one the genotype evidence
/// does not support, or a NUDT15 one with the retired `*2`, is
/// Indeterminate. `None` only for a result with no diplotype.
///
/// `defining` gives an allele's defining variants (none for `*1`), and
/// `support` what the VCF holds at one of them. A variant both alleles
/// carry must be homozygous. Each other one must be on one copy, and when
/// there are two or more, the passing phase must put each allele's own
/// variants together on one copy and the other allele's on the other copy.
/// `others` is what the VCF says at the gene's defining sites: a called ALT
/// neither allele explains holds any diplotype, and a diplotype with `*1`
/// needs a passing reference call at every site its alleles do not use.
fn thiopurine_phenotype(
    gene: &str,
    diplotype: &str,
    mut defining: impl FnMut(&str) -> Option<Vec<String>>,
    mut support: impl FnMut(&str) -> Result<Option<AltSupport>, Error>,
    others: OtherSites,
) -> Result<Option<&'static str>, Error> {
    const PHENOTYPES: &str = include_str!("../data/thiopurine-cpic.tsv");
    let Some((a, b)) = diplotype.split_once('/') else {
        return Ok(None);
    };
    let (a, b) = (strip(a), strip(b));
    // The snapshot keeps the API's `*2` rows; a retired name is not read.
    if gene == "NUDT15" && (a == "*2" || b == "*2") {
        return Ok(Some(NUDT15_STAR2_RETIRED));
    }
    let Some(phenotype) = PHENOTYPES
        .lines()
        .filter(|line| !line.starts_with('#'))
        .find_map(|line| {
            let mut fields = line.split('\t');
            let (g, x, y, phenotype) = (
                fields.next()?,
                fields.next()?,
                fields.next()?,
                fields.next()?,
            );
            (g == gene && ((x, y) == (a, b) || (x, y) == (b, a))).then_some(phenotype)
        })
    else {
        return Ok(Some(THIOPURINE_UNLISTED));
    };
    let (Some(first), Some(second)) = (defining(a), defining(b)) else {
        return Ok(Some(THIOPURINE_UNVERIFIED));
    };
    // Only the reference allele can have an empty definition.
    if first.is_empty() != (a == "*1") || second.is_empty() != (b == "*1") {
        return Ok(Some(THIOPURINE_UNVERIFIED));
    }
    match others {
        OtherSites::Alt => return Ok(Some(THIOPURINE_UNVERIFIED)),
        OtherSites::Unassessed | OtherSites::Invalid if a == "*1" || b == "*1" => {
            return Ok(Some(THIOPURINE_REFERENCE));
        }
        OtherSites::Invalid => return Ok(Some(THIOPURINE_UNVERIFIED)),
        _ => {}
    }
    for v in first.iter().filter(|v| second.contains(v)) {
        if support(v)? != Some(AltSupport::Homozygous) {
            return Ok(Some(THIOPURINE_UNVERIFIED));
        }
    }
    // Each one-copy variant, with the copy it must share with the others:
    // `Some((phase set, on the first allele's copy))`, `None` unphased.
    let own = |of: &[String], other: &[String], is_first: bool| {
        of.iter()
            .filter(|v| !other.contains(v))
            .map(|v| (v.clone(), is_first))
            .collect::<Vec<_>>()
    };
    let mut copies = Vec::new();
    for (v, is_first) in own(&first, &second, true)
        .into_iter()
        .chain(own(&second, &first, false))
    {
        copies.push(match support(&v)? {
            Some(AltSupport::Heterozygous) => None,
            Some(AltSupport::Phased { phase_set, first }) => Some((phase_set, first == is_first)),
            _ => return Ok(Some(THIOPURINE_UNVERIFIED)),
        });
    }
    let supported = match copies.as_slice() {
        [] | [_] => true,
        [Some(c), rest @ ..] => rest.iter().all(|r| *r == Some(*c)),
        _ => false,
    };
    Ok(Some(if supported {
        phenotype
    } else {
        THIOPURINE_UNVERIFIED
    }))
}

const CYP2C19_STAR2_CORE: &str = "10-94781859-G-A";
const CYP2C19_REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";

/// Return evidence for a verified dosage, an observed ALT, or an
/// incomplete diploid GT at the matching marker with passing filters.
fn cyp2c19_marker(rows: &[Observation], floor: i64) -> Option<(&Observation, Option<usize>)> {
    let dosage = cyp2c19_verified_dosage(rows, floor);
    let has_valid_call = rows.iter().any(|r| r.alt_copies(floor).is_some());
    let observed = rows
        .iter()
        .find(|row| {
            row.alt_copies(floor)
                .is_some_and(|copies| copies > 0 || dosage == Some(0))
        })
        .or_else(|| rows.iter().find(|row| row.mentions_alt_for_review()))
        .or_else(|| {
            rows.iter().find(|row| {
                row.invalid_format
                    || (row.has_malformed_gt()
                        && (has_valid_call
                            || (row.site.filter == "PASS"
                                && row.sample_pass
                                && row.site.gq.is_none_or(|gq| gq >= floor))))
            })
        })
        .or_else(|| {
            rows.iter().find(|row| match row.site_diploid_gt() {
                Some((Some(_), None) | (None, Some(_))) => true,
                // A fully missing GT keeps the existing quality requirement.
                Some((None, None)) => row.meets_gq_floor(floor),
                _ => false,
            })
        })?;
    Some((observed, dosage))
}

/// A complete passing GT establishes the rs4244285-A copy number. Known
/// alleles on each passing matching record must permit that number. Zero
/// additionally requires that no matching record names the ALT, and any
/// malformed GT or duplicate FORMAT key rejects a verified dosage.
fn cyp2c19_verified_dosage(rows: &[Observation], floor: i64) -> Option<usize> {
    if rows.iter().any(Observation::has_malformed_evidence) {
        return None;
    }
    let copies = rows.iter().find_map(|row| row.alt_copies(floor))?;
    if rows
        .iter()
        .filter_map(|row| row.alt_dosage_bounds(floor))
        .any(|bounds| !bounds.contains(&copies))
        || (copies == 0 && rows.iter().any(Observation::mentions_alt))
    {
        return None;
    }
    Some(copies)
}

fn cyp2c19_core_explained(
    diplotype: &str,
    copies: usize,
    mut variants: impl FnMut(&str) -> Option<Vec<String>>,
) -> bool {
    if !is_call(diplotype) {
        return false;
    }
    let Some((first, second)) = diplotype.split_once('/') else {
        return false;
    };
    let mut has_core = |allele| {
        variants(strip(allele)).map(|vs| {
            vs.iter()
                .any(|v| v.trim_start_matches("chr") == CYP2C19_STAR2_CORE)
        })
    };
    matches!((has_core(first), has_core(second)), (Some(a), Some(b)) if usize::from(a) + usize::from(b) == copies)
}

/// What a VCF says about the rs4244285-A marker of CYP2C19 `*2`, read
/// without PyPGx: the evidence its summary holds a CPIC result with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Cyp2c19Marker {
    /// Passing records agree on this many A copies.
    Dosage(usize),
    /// A partial, conflicting, filtered or low-quality genotype that leaves
    /// an A copy possible: the diplotype needs review.
    Unresolved,
    /// No record gives evidence for or against an A copy.
    NotRead,
}

/// Reads the marker by the rule `og pgx pypgx-summary` applies, for a run
/// whose copy-number calls were not made (an exome): the marker needs the
/// VCF alone, not a depth or a results archive.
pub fn cyp2c19_vcf_marker(vcf: &str, gq_floor: i64) -> io::Result<Cyp2c19Marker> {
    let rows =
        Vcf::open(vcf)?.observations(CYP2C19_STAR2_CORE, false, ObservationSearch::AllMatching)?;
    Ok(match cyp2c19_marker(&rows, gq_floor) {
        None => Cyp2c19Marker::NotRead,
        Some((_, Some(copies))) => Cyp2c19Marker::Dosage(copies),
        Some((_, None)) => Cyp2c19Marker::Unresolved,
    })
}

/// `chr22:42128945 C>T` for pypgx's `22-42128945-C-T`.
fn variant_name(v: &str) -> String {
    let v = v.replacen("chr", "", 1);
    let p: Vec<&str> = v.splitn(4, '-').collect();
    match p.as_slice() {
        [c, pos, r, a] => format!("chr{c}:{pos} {r}>{a}"),
        _ => format!("chr{v}"),
    }
}

/// The five evidence cells (`Defining_variants Min_GQ Weakest_variant
/// Defining_filter Quality`) of one call. `variants_of(allele)`: the
/// variants pypgx defines it by, empty for one defined by none (`*1`, a
/// deletion), `None` for one pypgx's table lacks. `lookup(variant)`: the
/// VCF's record there, `None` when it has none.
#[cfg(test)]
pub(crate) fn defining_evidence(
    diplotype: &str,
    variants_of: impl FnMut(&str) -> Option<Vec<String>>,
    lookup: impl FnMut(&str) -> Result<Option<Site>, Error>,
    floor: i64,
) -> Result<[String; 5], Error> {
    let alleles = star_alleles(diplotype);
    defining_evidence_for_alleles(&alleles, variants_of, lookup, floor)
}

fn defining_evidence_for_alleles(
    alleles: &[String],
    mut variants_of: impl FnMut(&str) -> Option<Vec<String>>,
    mut lookup: impl FnMut(&str) -> Result<Option<Site>, Error>,
    floor: i64,
) -> Result<[String; 5], Error> {
    let na = || "N/A".to_owned();
    if alleles.is_empty() {
        return Ok([na(), na(), na(), na(), na()]);
    }
    let (mut variants, mut unknown): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    for a in alleles {
        match variants_of(a) {
            None => unknown.push(a.clone()),
            Some(vs) => {
                for v in vs {
                    if !variants.contains(&v) {
                        variants.push(v);
                    }
                }
            }
        }
    }
    let not_in_table =
        (!unknown.is_empty()).then(|| format!("not in pypgx's table: {}", unknown.join(", ")));
    if variants.is_empty() {
        return Ok(match not_in_table {
            Some(t) => ["unknown".to_owned(), na(), na(), t, na()],
            None => ["none".to_owned(), na(), na(), "none".to_owned(), na()],
        });
    }
    let (mut found, mut missing, mut not_pass) = (Vec::new(), Vec::new(), Vec::new());
    for v in &variants {
        let name = variant_name(v);
        let Some(site) = lookup(v)? else {
            missing.push(name);
            continue;
        };
        if site.filter != "PASS" {
            let f = if site.filter == "." {
                "no filter"
            } else {
                site.filter.as_str()
            };
            not_pass.push(format!("{name} {f}"));
        }
        found.push((site.gq, name, site.ad));
    }
    let with_gq: Vec<(i64, &String, &String)> = found
        .iter()
        .filter_map(|(gq, name, ad)| gq.map(|g| (g, name, ad)))
        .collect();
    let weakest = with_gq.iter().min().copied();
    let filt = if missing.is_empty() && not_pass.is_empty() && unknown.is_empty() {
        "PASS".to_owned()
    } else {
        let mut parts = Vec::new();
        if !not_pass.is_empty() {
            parts.push(format!("not PASS: {}", not_pass.join(", ")));
        }
        if !missing.is_empty() {
            parts.push(format!("not in the VCF: {}", missing.join(", ")));
        }
        parts.extend(not_in_table);
        parts.join("; ")
    };
    let quality = if weakest.is_some_and(|w| w.0 < floor) {
        LOW_GQ
    } else if with_gq.len() < found.len() {
        NO_GQ
    } else {
        "ok"
    };
    Ok([
        format!("{}/{} in the VCF", found.len(), variants.len()),
        weakest.map_or_else(na, |w| w.0.to_string()),
        weakest.map_or_else(na, |(gq, name, ad)| format!("{name} GQ {gq} AD {ad}")),
        filt,
        quality.to_owned(),
    ])
}

// --- pypgx's tables ------------------------------------------------------------

/// pypgx's gene and allele tables: what `has_phenotype` and `list_variants`
/// read.
pub struct Tables {
    /// Per gene: a target gene, and one with a phenotype rule.
    genes: Vec<(String, bool, bool)>,
    /// `(gene, star allele, GRCh38 core variants, the SV mark)`, in the
    /// table's order. The mark is `None` when the table has no `SV` column
    /// or the cell is neither `TRUE` nor `FALSE`.
    alleles: Vec<(String, String, Option<String>, Option<bool>)>,
}

/// The rows of a comma-separated table with a header, as `pd.read_csv`
/// reads them for the columns asked for.
fn csv_columns(path: &Path, cols: &[&str]) -> Result<Vec<Vec<String>>, Error> {
    let shown = path.display().to_string();
    let lines = TextLines::open(&shown, Utf8::Strict)?;
    let mut rows = Reader::new(lines, ',', Quoting::Minimal);
    let header = match rows.next() {
        Some(h) => h.map_err(|e| Error(format!("{shown}: {e}")))?,
        None => return Err(Error(format!("{shown} is empty"))),
    };
    let at: Vec<usize> = cols
        .iter()
        .map(|c| {
            header
                .iter()
                .position(|h| h == c)
                .ok_or_else(|| Error(format!("{shown} has no {c} column")))
        })
        .collect::<Result<_, _>>()?;
    let mut out = Vec::new();
    for row in rows {
        let row = row.map_err(|e| Error(format!("{shown}: {e}")))?;
        if row.iter().all(String::is_empty) {
            continue;
        }
        out.push(
            at.iter()
                .map(|&i| row.get(i).cloned().unwrap_or_default())
                .collect(),
        );
    }
    Ok(out)
}

impl Tables {
    /// Reads `gene-table.csv` and `allele-table.csv` from `dir`.
    pub fn read(dir: &Path) -> Result<Tables, Error> {
        let genes = csv_columns(
            &dir.join("gene-table.csv"),
            &["Gene", "Target", "PhenotypeMethod"],
        )?
        .into_iter()
        .map(|r| {
            let [gene, target, method] = <[String; 3]>::try_from(r).expect("three columns");
            (
                gene,
                target.eq_ignore_ascii_case("true"),
                !pandas_na(&method),
            )
        })
        .collect();
        let path = dir.join("allele-table.csv");
        // `SV` marks pypgx's structural alleles. A table without the column
        // still gives the core variants; it then verifies no copy count.
        let with_sv = csv_columns(&path, &["Gene", "StarAllele", "GRCh38Core", "SV"]);
        let rows = match with_sv {
            Ok(rows) => rows,
            Err(e) if e.0.ends_with("has no SV column") => {
                csv_columns(&path, &["Gene", "StarAllele", "GRCh38Core"])?
            }
            Err(e) => return Err(e),
        };
        let alleles = rows
            .into_iter()
            .map(|r| {
                let mut cells = r.into_iter();
                let mut next = || cells.next().unwrap_or_default();
                let (gene, allele, core) = (next(), next(), next());
                let sv = cells.next().and_then(|sv| {
                    if sv.eq_ignore_ascii_case("true") {
                        Some(true)
                    } else if sv.eq_ignore_ascii_case("false") {
                        Some(false)
                    } else {
                        None
                    }
                });
                (gene, allele, (!pandas_na(&core)).then_some(core), sv)
            })
            .collect();
        Ok(Tables { genes, alleles })
    }

    /// pypgx's `SV` mark of an allele: `true` for a structural allele (a
    /// deletion, a duplication, a hybrid). `None` when the table does not
    /// say: it has no `SV` column, or lacks the allele.
    pub fn structural(&self, gene: &str, allele: &str) -> Option<bool> {
        self.alleles
            .iter()
            .find(|(g, a, _, _)| g == gene && a == allele)
            .and_then(|(_, _, _, sv)| *sv)
    }

    fn target(&self, gene: &str) -> bool {
        self.genes.iter().any(|(g, t, _)| g == gene && *t)
    }

    /// `pypgx.has_phenotype(gene)`; `Err` names a gene that is not one of
    /// pypgx's target genes, where pypgx raises.
    pub fn has_phenotype(&self, gene: &str) -> Result<bool, String> {
        if !self.target(gene) {
            return Err(format!("{gene} is not one of pypgx's target genes"));
        }
        Ok(self.genes.iter().any(|(g, _, p)| g == gene && *p))
    }

    /// `pypgx.list_variants(gene, alleles=[allele], mode="core",
    /// assembly="GRCh38")`, or `None` where pypgx raises (not a target gene,
    /// an allele its table lacks).
    pub fn core_variants(&self, gene: &str, allele: &str) -> Option<Vec<String>> {
        if !self.target(gene) {
            return None;
        }
        let (_, _, core, _) = self
            .alleles
            .iter()
            .find(|(g, a, _, _)| g == gene && a == allele)?;
        let mut vs: Vec<String> = core
            .as_deref()
            .map(|c| c.split(',').map(str::to_owned).collect())
            .unwrap_or_default();
        vs.sort_by_key(|v| sort_key(v));
        vs.dedup();
        Some(vs)
    }

    /// Every GRCh38 core variant of the gene's alleles, sorted, once each.
    pub fn gene_core_variants(&self, gene: &str) -> Vec<String> {
        let mut vs: Vec<String> = self
            .alleles
            .iter()
            .filter(|(g, ..)| g == gene)
            .filter_map(|(_, _, core, _)| core.as_deref())
            .flat_map(|c| c.split(',').map(str::to_owned))
            .collect();
        vs.sort_by_key(|v| sort_key(v));
        vs.dedup();
        vs
    }
}

/// fuc's `sort_variants` order: chromosome (1 to 22, X, Y, M), position,
/// REF, ALT.
fn sort_key(v: &str) -> (usize, String, u64, String, String) {
    let p: Vec<&str> = v.splitn(4, '-').collect();
    let chrom = p.first().copied().unwrap_or_default();
    let bare = chrom.strip_prefix("chr").unwrap_or(chrom);
    let rank = match bare {
        "X" => 23,
        "Y" => 24,
        "M" | "MT" => 25,
        n => n
            .parse::<usize>()
            .ok()
            .filter(|n| (1..=22).contains(n))
            .unwrap_or(26),
    };
    let pos = p.get(1).and_then(|x| x.parse().ok()).unwrap_or(0);
    let s = |i: usize| p.get(i).copied().unwrap_or_default().to_owned();
    (rank, chrom.to_owned(), pos, s(2), s(3))
}

/// pypgx's packaged tables beside the `pypgx` on `PATH`:
/// `<prefix>/bin/pypgx` and `<prefix>/lib/pythonX.Y/site-packages/pypgx/api/data`,
/// for the Python its `#!` line names (an image may hold a versioned directory
/// link beside the version it points to), else the newest Python that has them.
fn find_data() -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    let exe = std::env::split_paths(&path)
        .map(|d| d.join("pypgx"))
        .find(|p| p.is_file())?;
    let lib = exe.parent()?.parent()?.join("lib");
    let data = |version: &str| lib.join(version).join("site-packages/pypgx/api/data");
    let has = |p: &Path| p.join("allele-table.csv").is_file();
    let mut first = String::new();
    if let Ok(f) = std::fs::File::open(&exe) {
        let _ = io::BufReader::new(f).take(256).read_line(&mut first);
    }
    let named = first
        .strip_prefix("#!")
        .and_then(|l| l.split_whitespace().next())
        .and_then(|i| i.rsplit('/').next())
        .map(data)
        .filter(|p| has(p));
    named.or_else(|| {
        let version = |name: &str| -> Option<(u32, u32)> {
            let (a, b) = name.strip_prefix("python")?.split_once('.')?;
            Some((a.parse().ok()?, b.parse().ok()?))
        };
        std::fs::read_dir(&lib)
            .ok()?
            .filter_map(Result::ok)
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().into_owned();
                Some((version(&name)?, data(&name)))
            })
            .filter(|(_, p)| has(p))
            .max_by_key(|(v, _)| *v)
            .map(|(_, p)| p)
    })
}

// --- results.zip ---------------------------------------------------------------

/// The first sample's cells of a pypgx results archive, by column name:
/// what `pypgx print-data` prints, a cell pandas reads as missing printed
/// empty.
fn read_results(path: &Path) -> Result<Vec<(String, String)>, String> {
    let mut zip = og_io::zip::Archive::open(path).map_err(|e| e.to_string())?;
    let parent = zip
        .entries()
        .first()
        .map(|e| e.name.split('/').next().unwrap_or_default().to_owned())
        .ok_or("the archive is empty")?;
    let mut member = |name: &str| -> Result<String, String> {
        let full = format!("{parent}/{name}");
        let e = zip
            .find(&full)
            .cloned()
            .ok_or_else(|| format!("no {full} in the archive"))?;
        let mut body = Vec::new();
        zip.copy_to(&e, &mut body).map_err(|e| e.to_string())?;
        String::from_utf8(body).map_err(|e| format!("{full}: {e}"))
    };
    let meta = member("metadata.txt")?;
    let kind = meta
        .lines()
        .filter_map(|l| strip(l).split_once('='))
        .rev()
        .find(|(k, _)| *k == "SemanticType")
        .map(|(_, v)| v.to_owned())
        .unwrap_or_default();
    if !kind.contains("SampleTable") {
        return Err(format!("the archive holds {kind}, not a sample table"));
    }
    let data = member("data.tsv")?;
    let lines = data
        .split_inclusive('\n')
        .map(|l| Ok::<_, io::Error>(l.to_owned()));
    let mut rows = Reader::new(lines, '\t', Quoting::Minimal);
    let mut next = || -> Result<Vec<String>, String> {
        rows.next()
            .transpose()
            .map_err(|e| e.to_string())
            .map(Option::unwrap_or_default)
    };
    let (header, first) = (next()?, next()?);
    Ok(header
        .into_iter()
        .zip(first)
        .map(|(h, v)| (h, if pandas_na(&v) { String::new() } else { v }))
        .collect())
}

// --- the VCF ---------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
enum ObservationSearch {
    First,
    UniqueAllele,
    AllMatching,
}

/// The VCF pypgx read, looked up by variant through its tabix index.
pub struct Vcf {
    reader: og_io::tabix::Reader,
    contigs: HashSet<String>,
    single_sample: bool,
}

impl Vcf {
    /// Opens a bgzipped VCF that has a `.tbi` or `.csi`, and reads the
    /// contigs its index actually holds (never header-only `##contig` lines).
    /// The index read is one og built for this file
    /// ([`og_io::owned_index::open_or_build`]), never the one beside it.
    pub fn open(path: &str) -> io::Result<Vcf> {
        let reader = og_io::owned_index::open_or_build(std::path::Path::new(path))?;
        let contigs: HashSet<String> = reader.index().names().iter().cloned().collect();
        let mut head = og_io::open(path)?;
        let mut single_sample = false;
        let mut line = String::new();
        loop {
            line.clear();
            if head.read_line(&mut line)? == 0 || !line.starts_with('#') {
                break;
            }
            if line.starts_with("#CHROM\t") {
                single_sample = line.trim_end_matches(['\r', '\n']).split('\t').count() == 10;
            }
        }
        Ok(Vcf {
            reader,
            contigs,
            single_sample,
        })
    }

    /// Indexed contig spellings (`chrN` and/or `N`) actually present in the
    /// VCF's tabix/CSI index.
    fn indexed_spellings(&self, chrom: &str) -> Vec<String> {
        let bare = chrom.replacen("chr", "", 1);
        let with = format!("chr{bare}");
        let mut out = Vec::new();
        if self.contigs.contains(&with) {
            out.push(with);
        }
        if self.contigs.contains(&bare) {
            out.push(bare);
        }
        out
    }

    /// The first record at pypgx's `22-42128945-C-T` with that REF and that
    /// ALT among its ALTs: its FILTER and the first sample's GQ and AD.
    /// CYP2D6 also requires a complete genotype naming the ALT and
    /// reports a failed sample FT as failed defining-variant evidence.
    pub fn lookup(&mut self, v: &str, require_called_alt: bool) -> io::Result<Option<Site>> {
        self.observations(v, require_called_alt, ObservationSearch::First)
            .map(|mut rows| rows.pop().map(|row| row.site))
    }

    /// What the records over defining variant `v` say.
    ///
    /// `Alt`: a sample GT on any overlapping record names an ALT that is not
    /// in `explained` (the diplotype's own exact defining variants), whatever
    /// the record's quality.
    ///
    /// `Reference`: every base of its REF is read as reference. Each base
    /// lies in a passing record: FILTER and FT pass, GQ at the floor, a
    /// complete GT whose alleles are REF or ALTs in `explained`. A record
    /// covers the bases of its own REF, and a reference block (no ALT but
    /// `.`, `<*>` or `<NON_REF>`) those up to its sample `FORMAT/LEN` (for
    /// `<*>` or `<NON_REF>`) or `INFO/END`. So one record with the whole REF,
    /// one block or one record
    /// per base can settle a deletion, and a one-base record alone cannot.
    ///
    /// `Unassessed`: anything else. A record over any of these bases that is
    /// not such a call (a no-call, a low GQ, a failed filter, another
    /// reference base) undoes the reference calls beside it, in any order,
    /// as does a file that does not have exactly one sample.
    fn reference_call(
        &mut self,
        v: &str,
        explained: &[String],
        floor: i64,
    ) -> io::Result<OtherSites> {
        self.reference_call_with_ploidy(v, explained, floor, false)
    }

    fn reference_call_with_ploidy(
        &mut self,
        v: &str,
        explained: &[String],
        floor: i64,
        haploid_ok: bool,
    ) -> io::Result<OtherSites> {
        if !self.single_sample {
            return Ok(OtherSites::Invalid);
        }
        let p: Vec<&str> = v.splitn(4, '-').collect();
        let [chrom, pos, r, _] = p.as_slice() else {
            return Ok(OtherSites::Unassessed);
        };
        let bare = chrom.replacen("chr", "", 1);
        let spellings = self.indexed_spellings(chrom);
        if spellings.is_empty() {
            return Ok(OtherSites::Unassessed);
        }
        let Some(at) = pos.parse::<u64>().ok().filter(|&at| at > 0) else {
            return Ok(OtherSites::Unassessed);
        };
        let mut covered = vec![false; r.len()];
        let mut undone = false;
        let mut invalid = spellings.len() > 1;
        for c in &spellings {
            for line in self.reader.query(c, at - 1, at - 1 + r.len() as u64) {
                let line = line?;
                let line = String::from_utf8_lossy(&line);
                let f: Vec<&str> = line.split('\t').collect();
                if f.len() != 10 {
                    invalid = true;
                    continue;
                }
                let Ok(start) = f[1].parse::<u64>() else {
                    invalid = true;
                    continue;
                };
                let alts: Vec<&str> = f[4].split(',').collect();
                let max_allele = if alts == ["."] { 0 } else { alts.len() };
                let Some(fmt) = parse_evidence_format(f[8]) else {
                    invalid = true;
                    continue;
                };
                let sample_fields: Vec<&str> = f[9].split(':').collect();
                let sample = |idx: Option<usize>| idx.and_then(|i| sample_fields.get(i).copied());
                let Some(gt) = sample(fmt.gt) else {
                    undone = true;
                    continue;
                };
                if gt.is_empty() {
                    invalid = true;
                    continue;
                }
                let mut alleles: Vec<Option<usize>> = Vec::new();
                let mut bad_gt = false;
                for tok in gt.split(['/', '|']) {
                    if tok == "." {
                        alleles.push(None);
                    } else if let Some(i) = parse_allele_index(tok, max_allele) {
                        alleles.push(Some(i));
                    } else {
                        bad_gt = true;
                        break;
                    }
                }
                if bad_gt {
                    invalid = true;
                    continue;
                }
                let unexplained = |i: usize| {
                    i > 0
                        && alts.get(i - 1).is_some_and(|x| {
                            let key = format!("{bare}-{start}-{}-{x}", f[3]);
                            !explained.iter().any(|e| e.trim_start_matches("chr") == key)
                        })
                };
                if alleles.iter().flatten().any(|&i| unexplained(i)) {
                    return Ok(OtherSites::Alt);
                }
                let ploidy_ok = if haploid_ok {
                    matches!(alleles.len(), 1 | 2)
                } else {
                    alleles.len() == 2
                };
                if alleles.iter().all(Option::is_some) && !ploidy_ok {
                    invalid = true;
                    continue;
                }
                let passing = f[6] == "PASS"
                    && sample(fmt.ft).is_none_or(|ft| matches!(ft, "" | "." | "PASS"))
                    && sample(fmt.gq)
                        .and_then(|g| pycompat::num::parse_float(g).ok())
                        .is_some_and(|g| g.is_finite() && g.trunc() as i64 >= floor);
                let reference = ploidy_ok && alleles.iter().all(Option::is_some);
                if !(passing && reference) {
                    undone = true;
                    continue;
                }
                let block = alts.iter().all(|x| matches!(*x, "." | "<*>" | "<NON_REF>"));
                let gvcf_block = block && alts.iter().any(|x| matches!(*x, "<*>" | "<NON_REF>"));
                let end = if block {
                    gvcf_block
                        .then(|| sample(fmt.len))
                        .flatten()
                        .and_then(|l| l.parse::<u64>().ok())
                        .filter(|&l| l > 0)
                        .map(|l| start.saturating_add(l - 1))
                        .or_else(|| {
                            f[7].split(';')
                                .find_map(|kv| kv.strip_prefix("END="))
                                .and_then(|e| e.parse::<u64>().ok())
                        })
                        .unwrap_or(0)
                } else {
                    0
                };
                for (i, base) in r.bytes().enumerate() {
                    let here = at + i as u64;
                    if here < start {
                        continue;
                    }
                    match f[3].as_bytes().get((here - start) as usize) {
                        Some(read) if read.eq_ignore_ascii_case(&base) => covered[i] = true,
                        // Another reference: this file is not on this assembly.
                        Some(_) => undone = true,
                        None if here <= end => covered[i] = true,
                        None => {}
                    }
                }
            }
        }
        if invalid {
            return Ok(OtherSites::Invalid);
        }
        Ok(if !undone && covered.iter().all(|&x| x) {
            OtherSites::Reference
        } else {
            OtherSites::Unassessed
        })
    }

    /// A clinical marker lookup checks single-sample records. CYP2C19
    /// reads every record with the requested REF and ALT at a split site.
    /// There, a record without exactly one sample is kept with no genotype,
    /// so it verifies nothing and is not mistaken for a missing record.
    fn observations(
        &mut self,
        v: &str,
        require_called_alt: bool,
        search: ObservationSearch,
    ) -> io::Result<Vec<Observation>> {
        let aliases = variant_aliases(v);
        let mut parsed: Vec<(String, u64, String, String)> = Vec::new();
        for alias in &aliases {
            let p: Vec<&str> = alias.splitn(4, '-').collect();
            let [ch, ps, rf, al] = p.as_slice() else {
                continue;
            };
            let Ok(pos_num) = ps.parse::<u64>() else {
                continue;
            };
            parsed.push((
                ch.replacen("chr", "", 1),
                pos_num,
                (*rf).to_owned(),
                (*al).to_owned(),
            ));
        }
        let Some((chrom, pos, _, _)) = parsed.first().cloned() else {
            return Ok(Vec::new());
        };
        let spellings = self.indexed_spellings(&chrom);
        if spellings.is_empty() {
            return Ok(Vec::new());
        }
        let mut found = Vec::new();
        let mut matched_allele = false;
        for c in &spellings {
            for line in self.reader.query(c, pos.saturating_sub(1), pos) {
                let line = line?;
                let line = String::from_utf8_lossy(&line);
                let f: Vec<&str> = line.split('\t').collect();
                if f.len() < 8 || f[1].parse::<u64>().ok() != Some(pos) {
                    continue;
                }
                let Some(alt) = parsed.iter().find_map(|(_, _, rf, al)| {
                    (f[3] == *rf)
                        .then(|| f[4].split(',').position(|x| x == *al))
                        .flatten()
                }) else {
                    continue;
                };
                if search == ObservationSearch::UniqueAllele
                    && (std::mem::replace(&mut matched_allele, true)
                        || !self.single_sample
                        || f.len() != 10)
                {
                    return Ok(Vec::new());
                }
                let read_sample = search != ObservationSearch::AllMatching
                    || (self.single_sample && f.len() == 10);
                let filter = if f[6].is_empty() { "." } else { f[6] };
                let n_alts = f[4].split(',').count();
                let fmt = if read_sample {
                    match f.get(8) {
                        Some(raw_fmt) => match parse_evidence_format(raw_fmt) {
                            Some(parsed) => Some(parsed),
                            None => {
                                if search == ObservationSearch::UniqueAllele {
                                    return Ok(Vec::new());
                                }
                                if require_called_alt {
                                    continue;
                                }
                                found.push(Observation {
                                    site: Site {
                                        filter: filter.to_owned(),
                                        gq: None,
                                        ad: ".".to_owned(),
                                    },
                                    gt: String::new(),
                                    phase_set: None,
                                    alt: alt + 1,
                                    allele_count: n_alts + 1,
                                    sample_pass: false,
                                    invalid_format: true,
                                    gt_present: false,
                                    record_key: (c.clone(), pos, f[3].to_owned(), f[4].to_owned()),
                                });
                                if search == ObservationSearch::First {
                                    return Ok(found);
                                }
                                continue;
                            }
                        },
                        None => None,
                    }
                } else {
                    None
                };
                let sample_fields: Vec<&str> = f
                    .get(9)
                    .filter(|_| read_sample)
                    .map(|s| s.split(':').collect())
                    .unwrap_or_default();
                let sample = |idx: Option<usize>| idx.and_then(|i| sample_fields.get(i).copied());
                let sample_filter = fmt
                    .as_ref()
                    .and_then(|ff| sample(ff.ft))
                    .filter(|f| !matches!(*f, "" | "." | "PASS"));
                let gt_opt = fmt.as_ref().and_then(|ff| sample(ff.gt));
                if require_called_alt
                    && !gt_opt.is_some_and(|gt| genotype_calls_alt(gt, alt + 1, n_alts))
                {
                    continue;
                }
                let gq = fmt
                    .as_ref()
                    .and_then(|ff| sample(ff.gq))
                    .and_then(|g| pycompat::num::parse_float(g).ok())
                    .filter(|g| g.is_finite())
                    .map(|g| g.trunc() as i64);
                let ad = match fmt.as_ref().and_then(|ff| sample(ff.ad)) {
                    None | Some("" | ".") => ".".to_owned(),
                    Some(ad) => ad
                        .split(',')
                        .map(|x| match x.parse::<i64>() {
                            Ok(n) => n.to_string(),
                            Err(_) => x.to_owned(),
                        })
                        .collect::<Vec<_>>()
                        .join(","),
                };
                let observation = Observation {
                    site: Site {
                        filter: match sample_filter.filter(|_| {
                            (require_called_alt || search == ObservationSearch::AllMatching)
                                && filter == "PASS"
                        }) {
                            Some(ft) => format!("sample FT {ft}"),
                            None => filter.to_owned(),
                        },
                        gq,
                        ad,
                    },
                    gt: gt_opt.unwrap_or("").to_owned(),
                    phase_set: match fmt.as_ref().map(|ff| (ff.ps, ff.psl)) {
                        // VCF defines phased GTs without PS as one implicit
                        // set. An explicitly missing PS or a per-allele PSL
                        // cannot establish either of the supported phase sets.
                        Some((None, None)) | None => Some(PhaseSet::Implicit),
                        Some((Some(ps_idx), None)) => sample(Some(ps_idx))
                            .and_then(|ps| ps.parse().ok())
                            .map(PhaseSet::Explicit),
                        _ => None,
                    },
                    alt: alt + 1,
                    allele_count: n_alts + 1,
                    sample_pass: sample_filter.is_none(),
                    invalid_format: false,
                    gt_present: gt_opt.is_some(),
                    record_key: (c.clone(), pos, f[3].to_owned(), f[4].to_owned()),
                };
                found.push(observation);
                if search == ObservationSearch::First {
                    return Ok(found);
                }
            }
        }
        Ok(found)
    }
}

// --- the summary ---------------------------------------------------------------

/// What `og pgx pypgx-summary` reads.
#[derive(Debug, Clone)]
pub struct Args {
    pub outbase: String,
    pub bam_genes: Vec<String>,
    pub vcf_genes: Vec<String>,
    pub vcf: String,
    pub out: String,
    pub not_callable: Vec<String>,
    /// The file of `og pgx pypgx-depth`: the BAM genes but CYP2D6 need its
    /// `ok`.
    pub depth_check: Option<String>,
    /// The BAM is long reads: no BAM gene was called.
    pub long_read: bool,
    pub gq_floor: i64,
    pub pypgx_data: Option<String>,
}

/// Writes the summary; the stdout text, with its WARNING lines on `err`.
pub fn summary(a: &Args, err: &mut dyn Write) -> Result<String, Error> {
    let genes: Vec<&String> = a.bam_genes.iter().chain(&a.vcf_genes).collect();
    let data = a.pypgx_data.as_ref().map(PathBuf::from).or_else(find_data);
    let tables = match data.as_deref().map(Tables::read) {
        Some(Ok(t)) => Some(t),
        Some(Err(e)) => {
            let _ = writeln!(
                err,
                "WARNING: could not read pypgx gene table ({e}); phenotype-rule genes need the allele table and read Indeterminate, and the defining variants are not looked up"
            );
            None
        }
        None => {
            let _ = writeln!(
                err,
                "WARNING: no pypgx tables beside the pypgx on PATH (give --pypgx-data); phenotype-rule genes need the allele table and read Indeterminate, and the defining variants are not looked up"
            );
            None
        }
    };
    // pypgx writes Indeterminate for a gene it has no phenotype rule for:
    // say that instead, so the label is not read as an undecided call.
    let mut no_rule: HashSet<String> = HashSet::new();
    if let Some(t) = &tables {
        for g in &genes {
            let canonical = pgx_rules::gene_name(g);
            match t.has_phenotype(&canonical) {
                Ok(true) => {}
                Ok(false) => {
                    no_rule.insert(canonical);
                }
                Err(e) => {
                    let _ = writeln!(
                        err,
                        "WARNING: could not read pypgx gene table ({e}); phenotypes left as pypgx wrote them"
                    );
                    no_rule.clear();
                    break;
                }
            }
        }
    }
    let mut vcf = if tables.is_some() || genes.iter().any(|g| pgx_rules::gene_name(g) == "CYP2C19")
    {
        match Vcf::open(&a.vcf) {
            Ok(v) => Some(v),
            Err(e) => {
                let _ = writeln!(
                    err,
                    "WARNING: cannot read {} ({e}); the defining variants are not looked up",
                    a.vcf
                );
                None
            }
        }
    } else {
        None
    };
    let depth = a.depth_check.as_deref().map(|p| read_depth_check(p, err));
    let mut rows: Vec<Vec<String>> = Vec::new();
    let na = || "N/A".to_owned();
    for raw_gene in &genes {
        let canonical = pgx_rules::gene_name(raw_gene);
        let gene = canonical.as_str();
        let source = if a.bam_genes.iter().any(|g| pgx_rules::gene_name(g) == gene) {
            "BAM"
        } else {
            "VCF"
        };
        let head = |d: &str, p: &str, c: &str, status: &str| {
            [gene, d, p, c, source, status].map(str::to_owned).to_vec()
        };
        if a.not_callable
            .iter()
            .any(|g| pgx_rules::gene_name(g) == gene)
        {
            let mut r = head("N/A", "N/A", "N/A", NOT_CALLABLE);
            r.extend(std::iter::repeat_with(na).take(5));
            r.push(String::new());
            rows.push(r);
            continue;
        }
        if a.long_read && source == "BAM" {
            let mut r = head("N/A", "N/A", LONG_READ_CNV, LONG_READ);
            r.extend(std::iter::repeat_with(na).take(5));
            r.push(String::new());
            rows.push(r);
            continue;
        }
        let results = Path::new(&a.outbase).join(raw_gene).join("results.zip");
        let failed = !results.is_file();
        if failed && gene != "CYP2C19" {
            let mut r = head("FAILED", "N/A", "N/A", "failed");
            r.extend(std::iter::repeat_with(na).take(5));
            r.push(String::new());
            rows.push(r);
            continue;
        }
        let mut diplotype = if failed { "FAILED".to_owned() } else { na() };
        let (mut phenotype, mut cnv) = (na(), na());
        if !failed {
            match read_results(&results) {
                Err(e) => {
                    let _ = writeln!(err, "WARNING: cannot read {gene}'s results.zip: {e}");
                }
                Ok(cells) => {
                    let col = |k: &str| cells.iter().find(|(h, _)| h == k).map(|(_, v)| v.clone());
                    diplotype = col("Genotype").filter(|v| !v.is_empty()).unwrap_or_else(na);
                    // Never fall back to the archive label, even when the
                    // genotype is incomplete and there is no diplotype to look up.
                    if matches!(gene, "TPMT" | "NUDT15") {
                        phenotype = THIOPURINE_UNVERIFIED.to_owned();
                    } else {
                        phenotype = col("Phenotype")
                            .filter(|v| !v.is_empty())
                            .unwrap_or_else(na);
                    }
                    if no_rule.contains(gene) {
                        phenotype = "no pypgx phenotype rule".to_owned();
                    } else if LEGACY_PYPGX_GENES.contains(&gene)
                        && phenotype != na()
                        && is_call(&diplotype)
                    {
                        // Without a diplotype the label rests on no allele.
                        phenotype = format!("{phenotype} ({LEGACY_PYPGX_LABEL})");
                    }
                    // Copy number is called from read depth: meaningful only for
                    // the BAM-based genes, pypgx's own value, never a guess.
                    if source == "BAM" {
                        cnv = col("CNV").unwrap_or_else(|| {
                            let _ = writeln!(err, "WARNING: {gene} results have no CNV column");
                            na()
                        });
                    }
                }
            }
        }
        let mut evidence = match (&tables, &mut vcf, failed) {
            (_, _, true) => std::iter::repeat_with(na).take(5).collect(),
            (Some(t), Some(v), false) => {
                let alleles = resolved_alleles_for_evidence(gene, &diplotype, t);
                let require_alt = gene == "CYP2D6" || PYPGX_PHENOTYPE_GENES.contains(&gene);
                defining_evidence_for_alleles(
                    &alleles,
                    |allele| t.core_variants(gene, allele),
                    |variant| {
                        v.lookup(variant, require_alt)
                            .map_err(|e| Error::io(&e, &a.vcf))
                    },
                    a.gq_floor,
                )?
                .to_vec()
            }
            _ => {
                let mut e = vec!["not looked up".to_owned()];
                e.extend(std::iter::repeat_with(na).take(4));
                e
            }
        };
        let others = if matches!(gene, "TPMT" | "NUDT15") {
            thiopurine_other_sites(gene, &diplotype, tables.as_ref(), vcf.as_mut(), a.gq_floor)
                .map_err(|e| Error::io(&e, &a.vcf))?
        } else {
            OtherSites::Unassessed
        };
        if matches!(gene, "TPMT" | "NUDT15")
            && let Some(p) = thiopurine_phenotype(
                gene,
                &diplotype,
                |allele| tables.as_ref()?.core_variants(gene, allele),
                |variant| {
                    let Some(v) = &mut vcf else {
                        return Ok(None);
                    };
                    v.observations(variant, true, ObservationSearch::UniqueAllele)
                        .map(|mut rows| rows.pop().and_then(|row| row.support(a.gq_floor)))
                        .map_err(|e| Error::io(&e, &a.vcf))
                },
                others,
            )?
        {
            phenotype = p.to_owned();
        }
        let mut core_dosage = String::new();
        if gene == "CYP2C19"
            && let Some(v) = &mut vcf
        {
            let rows = match v.observations(
                CYP2C19_STAR2_CORE,
                false,
                ObservationSearch::AllMatching,
            ) {
                Ok(rows) => rows,
                Err(e) => {
                    let _ = writeln!(
                        err,
                        "WARNING: could not query CYP2C19 rs4244285 in {} ({e}); no verified core dosage",
                        a.vcf
                    );
                    Vec::new()
                }
            };
            let marker = cyp2c19_marker(&rows, a.gq_floor);
            if let Some((_, Some(copies))) = marker {
                core_dosage = copies.to_string();
            }
            // A no-call with zero verified A copies leaves nothing to explain.
            if let Some((row, dosage)) = marker
                && dosage.is_none_or(|copies| {
                    (copies != 0 || is_call(&diplotype))
                        && !tables.as_ref().is_some_and(|t| {
                            cyp2c19_core_explained(&diplotype, copies, |allele| {
                                t.core_variants(gene, allele)
                            })
                        })
                })
            {
                let (observation, mut reason) = if dosage == Some(0) {
                    (
                        "rs4244285-A absent (0 copies)".to_owned(),
                        format!(
                            "Verified rs4244285-A dosage of 0 does not support the caller diplotype {diplotype}"
                        ),
                    )
                } else if let Some(copies) = dosage {
                    (
                        format!(
                            "rs4244285-A observed ({copies} {})",
                            if copies == 1 { "copy" } else { "copies" }
                        ),
                        if tables.is_none() {
                            format!(
                                "PyPGx allele definitions are unavailable to check the caller diplotype {diplotype} against rs4244285-A"
                            )
                        } else {
                            format!(
                                "rs4244285-A is not accounted for by the caller diplotype {diplotype}"
                            )
                        },
                    )
                } else {
                    (
                        "rs4244285-A needs verification".to_owned(),
                        format!(
                            "Incomplete, conflicting or low-quality rs4244285 genotype for the caller diplotype {diplotype}"
                        ),
                    )
                };
                if failed {
                    reason =
                        "PyPGx produced no results archive to check against rs4244285-A".to_owned();
                }
                if !matches!(row.site.filter.as_str(), "PASS" | ".") {
                    reason.push_str(&format!(" ({})", row.site.filter));
                }
                if evidence[4] == LOW_GQ {
                    let _ = write!(evidence[3], "; CYP2C19 review: {reason}");
                } else {
                    evidence[0] = observation;
                    evidence[1] = row.site.gq.map(|gq| gq.to_string()).unwrap_or_else(na);
                    evidence[2] = format!("chr10:94781859 G>A GT {} AD {}", row.gt, row.site.ad);
                    evidence[3] = reason;
                    // The reports still list a weak marker when the core
                    // site is itself the low-confidence observation.
                    evidence[4] = if row.site.gq.is_some_and(|gq| gq < a.gq_floor) {
                        LOW_GQ
                    } else {
                        "diplotype needs review"
                    }
                    .to_owned();
                }
                if !failed {
                    diplotype = "Indeterminate".to_owned();
                }
                phenotype = CYP2C19_REVIEW.to_owned();
            }
        }
        let status = if failed {
            "failed"
        } else if pgx_rules::is_gene_call(gene, &diplotype) {
            if gene == "CYP2D6" {
                let cnv_gap = cyp2d6_cnv_gap(&cnv);
                let gap = match (&tables, &mut vcf) {
                    // Only pypgx's own copy-number call shows two plain
                    // copies, whatever the diplotype's name shows: another
                    // call says otherwise, and no call says nothing.
                    _ if cnv_gap.is_some() => cnv_gap.map(|why| {
                        format!("CYP2D6 copies of the defining variants not verified: {why}")
                    }),
                    (Some(t), Some(v)) => cyp2d6_dosage_gap(
                        v,
                        &diplotype,
                        |allele| t.core_variants(gene, allele),
                        |allele| t.structural(gene, allele),
                        // Every record that lists the ALT, called there or
                        // not: two of them are two counts, and the first one
                        // must not decide.
                        |v, variant| {
                            v.observations(variant, false, ObservationSearch::AllMatching)
                                .map(|rows| match rows.as_slice() {
                                    [] => None,
                                    [row] => Some(AltSeen::One {
                                        gt: row.gt.clone(),
                                        copies: row.alt_copies(a.gq_floor),
                                        support: row.support(a.gq_floor),
                                        record: row.joint_record(a.gq_floor),
                                    }),
                                    rows => Some(AltSeen::Several(rows.len())),
                                })
                                .map_err(|e| Error::io(&e, &a.vcf))
                        },
                        |v, explained| {
                            if !v.single_sample {
                                return Ok(OtherSites::Invalid);
                            }
                            let mut invalid = false;
                            for site in t.gene_core_variants("CYP2D6") {
                                match v
                                    .reference_call(&site, explained, a.gq_floor)
                                    .map_err(|e| Error::io(&e, &a.vcf))?
                                {
                                    OtherSites::Alt => return Ok(OtherSites::Alt),
                                    OtherSites::Invalid => invalid = true,
                                    OtherSites::Reference | OtherSites::Unassessed => {}
                                }
                            }
                            Ok(if invalid {
                                OtherSites::Invalid
                            } else {
                                OtherSites::Reference
                            })
                        },
                    )?,
                    _ => Some(
                        "CYP2D6 copies of the defining variants not verified: VCF or pypgx allele table unavailable"
                            .to_owned(),
                    ),
                };
                phenotype = cyp2d6_evidence(&diplotype, &mut evidence, gap).to_owned();
            } else if PYPGX_PHENOTYPE_GENES.contains(&gene)
                && !no_rule.contains(gene)
                && let Some(why) = verify_phenotype_gene(
                    gene,
                    &diplotype,
                    &cnv,
                    source,
                    tables.as_ref(),
                    vcf.as_mut(),
                    a.gq_floor,
                    &a.vcf,
                )?
            {
                if matches!(evidence[3].as_str(), "PASS" | "none" | "N/A") {
                    evidence[3] = why;
                } else {
                    let _ = write!(evidence[3], "; {why}");
                }
                phenotype = PYPGX_EVIDENCE_HOLD.to_owned();
            }
            "called"
        } else {
            "no call"
        };
        let mut r = head(&diplotype, &phenotype, &cnv, status);
        r.extend(evidence);
        r.push(core_dosage);
        // A copy number from depth the depth check did not pass is not a
        // call; the evidence columns stay, as for CYP2D6.
        if let Some(d) = &depth
            && source == "BAM"
            && gene != "CYP2D6"
            && !failed
        {
            // The check's verdict of the gene under its one name
            // (`pgx_rules::gene_name`). Rows of the check that differ for
            // the gene are a verdict that is not `ok`, so the copy number
            // is no call in either order of the rows.
            let verdict = d.get(&pgx_rules::gene_name(gene));
            if verdict.is_none_or(|(status, _)| status != "ok") {
                let why = verdict.map_or_else(
                    || format!("{gene} is not in the depth check"),
                    |(_, m)| m.clone(),
                );
                let _ = writeln!(err, "WARNING: {why}; the {gene} row says Indeterminate");
                r[1] = "Indeterminate".to_owned();
                r[2] = DEPTH_PHENOTYPE.to_owned();
                r[3] = DEPTH_CNV.to_owned();
                r[5] = DEPTH_STATUS.to_owned();
            }
        }
        rows.push(r);
    }
    let mut w = pycompat::csv::Writer::new(Vec::new(), '\t');
    let _ = w.write_row(SUMMARY_HEADER);
    for r in &rows {
        let _ = w.write_row(r);
    }
    og_io::write_atomic(&a.out, &w.into_inner()).map_err(|e| Error::io(&e, &a.out))?;
    let called = rows.iter().filter(|r| r[5] == "called").count();
    let mut log = format!("Genes called: {called}/{}\n", rows.len());
    let low: Vec<String> = rows
        .iter()
        .filter(|r| r[10] == LOW_GQ)
        .map(|r| format!("{} {} ({})", r[0], r[1], r[8]))
        .collect();
    if !low.is_empty() {
        let _ = writeln!(
            log,
            "WARNING: star alleles resting on a variant below GQ {}, check the reads: {}",
            a.gq_floor,
            low.join("; ")
        );
    }
    Ok(log)
}

/// gene -> (status, message) of `og pgx pypgx-depth`'s file, read by
/// `pgx_rules::gene_depth_verdicts`: one verdict for a gene, under its one
/// name, and never `ok` when the gene's rows differ. An unreadable file
/// lists no gene, so every gene it should have checked is no call.
fn read_depth_check(path: &str, err: &mut dyn Write) -> HashMap<String, (String, String)> {
    match std::fs::read_to_string(path) {
        Ok(text) => pgx_rules::gene_depth_verdicts(text.lines())
            .into_iter()
            .map(|(gene, status, message)| (gene, (status, message)))
            .collect(),
        Err(e) => {
            let _ = writeln!(
                err,
                "WARNING: cannot read the depth check {path} ({e}); no copy number from depth is used but CYP2D6's"
            );
            HashMap::new()
        }
    }
}

const USAGE: &str =
    "usage: og pgx pypgx-summary --outbase OUTBASE --bam-genes BAM_GENES --vcf-genes VCF_GENES
                            --vcf VCF --out OUT [--not-callable NOT_CALLABLE] [--depth-check CHECK]
                            [--long-read] [--gq-floor GQ_FLOOR] [--pypgx-data DIR]
";

/// `og pgx pypgx-summary ARGS`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let req = ["--outbase", "--bam-genes", "--vcf-genes", "--vcf", "--out"];
    let o = match pgx_rules::parse(
        args,
        USAGE,
        "og pgx pypgx-summary",
        &[
            "--outbase",
            "--bam-genes",
            "--vcf-genes",
            "--vcf",
            "--out",
            "--not-callable",
            "--depth-check",
            "--gq-floor",
            "--pypgx-data",
        ],
        &["--long-read"],
        &req,
        err,
    ) {
        Ok(o) => o,
        Err(code) => return code,
    };
    let gq_floor = match o.get("--gq-floor") {
        None => DEFAULT_GQ_FLOOR,
        Some(v) => match pycompat::num::parse_int(v)
            .ok()
            .and_then(|n| i64::try_from(n).ok())
        {
            Some(n) => n,
            None => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(
                    err,
                    "og pgx pypgx-summary: error: argument --gq-floor: invalid int value: {}",
                    crate::consumer::py_repr(v)
                );
                return 2;
            }
        },
    };
    let words = |n: &str| -> Vec<String> {
        pycompat::text::split(o.get(n).unwrap_or_default(), None, None)
            .into_iter()
            .map(str::to_owned)
            .collect()
    };
    let a = Args {
        outbase: o.get("--outbase").unwrap_or_default().to_owned(),
        bam_genes: words("--bam-genes"),
        vcf_genes: words("--vcf-genes"),
        vcf: o.get("--vcf").unwrap_or_default().to_owned(),
        out: o.get("--out").unwrap_or_default().to_owned(),
        not_callable: o.all("--not-callable"),
        depth_check: o.get("--depth-check").map(str::to_owned),
        long_read: o.flag("--long-read"),
        gq_floor,
        pypgx_data: o.get("--pypgx-data").map(str::to_owned),
    };
    let r = summary(&a, err);
    pgx_rules::finish(r, out, err)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cpic_cyp2d6_phenotype_includes_updated_activity_values() {
        for (diplotype, expected) in [
            ("*2x2/*41", "Normal Metabolizer"),
            ("*9/*2x2", "Normal Metabolizer"),
            ("*17/*41x2", "Intermediate Metabolizer"),
            ("*4/*36+*10", "Intermediate Metabolizer"),
            ("*1x4/*4", "Ultrarapid Metabolizer"),
            ("*4/*5", "Poor Metabolizer"),
        ] {
            assert_eq!(cyp2d6_phenotype(diplotype), Some(expected), "{diplotype}");
        }
        assert_eq!(
            cyp2d6_phenotype("*2x2/*2x2"),
            Some("Ultrarapid Metabolizer")
        );
        assert_eq!(cyp2d6_phenotype("*1/*10x3"), None);
        assert_eq!(cyp2d6_phenotype("*1xN/*4"), None);
        assert_eq!(cyp2d6_phenotype("*2/*22"), None);
    }

    #[test]
    fn cyp2d6_evidence_requires_positive_support_for_the_alleles() {
        for (dip, filter, quality, expected) in [
            ("*2x2/*41", "PASS", "ok", "Normal Metabolizer"),
            (
                "*1/*1",
                "none",
                "N/A",
                "Indeterminate (CYP2D6 variant evidence)",
            ),
            (
                "*1/*4",
                "PASS",
                "ok",
                "Indeterminate (CYP2D6 variant evidence)",
            ),
            (
                "*2/*4",
                "missing",
                "ok",
                "Indeterminate (CYP2D6 variant evidence)",
            ),
        ] {
            let mut evidence = ["", "", "", filter, quality].map(str::to_owned);
            assert_eq!(cyp2d6_evidence(dip, &mut evidence, None), expected, "{dip}");
            assert_eq!(
                evidence[4] == CYP2D6_GT_VERIFIED,
                dip == "*2x2/*41",
                "{dip}"
            );
        }
        // Genotypes that do not verify the copies hold the call, with why.
        let mut evidence = ["", "", "", "PASS", "ok"].map(str::to_owned);
        assert_eq!(
            cyp2d6_evidence("*4/*4", &mut evidence, Some("why".to_owned())),
            "Indeterminate (CYP2D6 variant evidence)"
        );
        assert_eq!((evidence[3].as_str(), evidence[4].as_str()), ("why", "ok"));
    }

    #[test]
    fn cyp2d6_dosage_gap_counts_the_copies_a_plain_call_needs() {
        let defs = |a: &str| -> Option<Vec<String>> {
            let v = |xs: &[&str]| Some(xs.iter().map(|x| (*x).to_owned()).collect());
            match a {
                "*1" | "*5" => v(&[]),
                "*2" => v(&["22-1-C-G", "22-2-G-A"]),
                "*4" => v(&["22-3-C-T"]),
                "*41" => v(&["22-1-C-G", "22-2-G-A", "22-4-C-T"]),
                _ => None,
            }
        };
        // pypgx's table marks the deletion and one hybrid structural, and
        // says nothing of `*9`.
        let sv = |a: &str| match a {
            "*5" | "*13" => Some(true),
            "*9" => None,
            _ => Some(false),
        };
        let seen = |copies: Option<usize>, support: Option<AltSupport>| {
            Some(AltSeen::One {
                gt: "GT".to_owned(),
                copies,
                support,
                record: None,
            })
        };
        let clean = |_: &mut (), _: &[String]| Ok(OtherSites::Reference);
        // Every variant has one record, with this many ALT copies.
        let gap = |dip: &str, copies: Option<usize>| {
            let sup = match copies {
                Some(2) => Some(AltSupport::Homozygous),
                Some(1) => Some(AltSupport::Heterozygous),
                _ => None,
            };
            cyp2d6_dosage_gap(&mut (), dip, defs, sv, |_, _| Ok(seen(copies, sup)), clean).unwrap()
        };
        assert_eq!(gap("*4/*4", Some(2)), None);
        // Unphased multi-site `*2/*4` fails strict phase; phased opposite passes.
        assert!(gap("*2/*4", Some(1)).unwrap().contains("phase"));
        let phased_pair = cyp2d6_dosage_gap(
            &mut (),
            "*2/*4",
            defs,
            sv,
            |_, v| {
                let first = v != "22-3-C-T";
                Ok(seen(
                    Some(1),
                    Some(AltSupport::Phased {
                        phase_set: PhaseSet::Implicit,
                        first,
                    }),
                ))
            },
            clean,
        );
        assert_eq!(phased_pair.unwrap(), None);
        let cis_conflict = cyp2d6_dosage_gap(
            &mut (),
            "*2/*4",
            defs,
            sv,
            |_, _| {
                Ok(seen(
                    Some(1),
                    Some(AltSupport::Phased {
                        phase_set: PhaseSet::Implicit,
                        first: true,
                    }),
                ))
            },
            clean,
        );
        assert!(cis_conflict.unwrap().unwrap().contains("phase"));
        // An unexplained called ALT at any CYP2D6 defining site holds the call.
        let extra_alt = cyp2d6_dosage_gap(
            &mut (),
            "*4/*4",
            defs,
            sv,
            |_, _| Ok(seen(Some(2), Some(AltSupport::Homozygous))),
            |_, _| Ok(OtherSites::Alt),
        );
        assert!(extra_alt.unwrap().unwrap().contains("unexplained ALT"));
        assert_eq!(
            gap("*4/*4", Some(1)).as_deref(),
            Some(
                "CYP2D6 ALT copies do not fit *4/*4: chr22:3 C>T GT GT has 1 ALT copy, the call needs 2"
            )
        );
        assert!(
            gap("*4/*4", None)
                .unwrap()
                .contains("gives no ALT copy number")
        );
        // `*2/*41` shares two variants: both copies there, one at the third (single-site needs no PS).
        let shared = cyp2d6_dosage_gap(
            &mut (),
            "*2/*41",
            defs,
            sv,
            |_, v| {
                if v == "22-4-C-T" {
                    Ok(seen(Some(1), Some(AltSupport::Heterozygous)))
                } else {
                    Ok(seen(Some(2), Some(AltSupport::Homozygous)))
                }
            },
            clean,
        );
        assert_eq!(shared.unwrap(), None);
        assert!(gap("*2/*41", Some(1)).unwrap().contains("the call needs 2"));
        // Copies a diploid genotype cannot count.
        for dip in ["*2x2/*4", "*4/*2xN", "*36+*10/*4", "*4/*5", "*4"] {
            assert!(
                gap(dip, Some(2))
                    .unwrap()
                    .contains("not a plain two-copy call"),
                "{dip}"
            );
        }
        // Missing record or missing table definition never returns Ok(None).
        assert!(
            cyp2d6_dosage_gap(&mut (), "*4/*4", defs, sv, |_, _| Ok(None), clean)
                .unwrap()
                .unwrap()
                .contains("not in the VCF")
        );
        assert!(gap("*4/*99", Some(1)).unwrap().contains("lacks defining"));
        // Two records for one ALT are two counts: neither verifies the call,
        // even when the first one alone would.
        let twice = cyp2d6_dosage_gap(
            &mut (),
            "*4/*4",
            defs,
            sv,
            |_, _| Ok(Some(AltSeen::Several(2))),
            clean,
        );
        assert_eq!(
            twice.unwrap().as_deref(),
            Some(
                "CYP2D6 ALT copies do not fit *4/*4: chr22:3 C>T is in 2 records, which give no one ALT copy number, the call needs 2"
            )
        );
    }

    /// The name of a call is not all that makes it plain: an allele pypgx's
    /// table marks structural has copies a genotype cannot count, and a
    /// table that does not say verifies nothing.
    #[test]
    fn cyp2d6_dosage_gap_reads_the_structural_mark_of_the_allele_table() {
        let defs = |a: &str| -> Option<Vec<String>> {
            matches!(a, "*4" | "*9" | "*13").then(|| vec![format!("22-{}-C-T", &a[1..])])
        };
        let gap = |dip: &str, sv: &dyn Fn(&str) -> Option<bool>| {
            cyp2d6_dosage_gap(
                &mut (),
                dip,
                defs,
                sv,
                |_, v| {
                    Ok(Some(AltSeen::One {
                        gt: "0|1".to_owned(),
                        copies: Some(1),
                        support: Some(AltSupport::Phased {
                            phase_set: PhaseSet::Implicit,
                            first: v == "22-4-C-T",
                        }),
                        record: None,
                    }))
                },
                |_, _| Ok(OtherSites::Reference),
            )
            .unwrap()
        };
        let table = |a: &str| match a {
            "*13" => Some(true),
            "*9" => None,
            _ => Some(false),
        };
        assert_eq!(gap("*4/*9", &|_| Some(false)), None);
        assert!(
            gap("*4/*13", &table)
                .unwrap()
                .contains("not a plain two-copy call")
        );
        assert_eq!(
            gap("*4/*9", &table).as_deref(),
            Some(
                "CYP2D6 copies of the defining variants not verified: pypgx's allele table does not say whether *9 is a structural allele"
            )
        );
        assert!(cyp2d6_two_copy_call("*4/*41"));
        for dip in [
            "*4/*5",
            "*5/*5",
            "*2x2/*4",
            "*36+*10/*4",
            "*4",
            "*4/",
            "4/41",
        ] {
            assert!(!cyp2d6_two_copy_call(dip), "{dip}");
        }
        // The reference allele and the alleles pypgx marks structural.
        for dip in [
            "*4/*1", "*1/*1", "*4/*13", "*4/*36", "*61/*4", "*63/*4", "*4/*68",
        ] {
            assert!(!cyp2d6_two_copy_call(dip), "{dip}");
        }
        assert!(cyp2d6_two_copy_call("*4/*10"), "*10 is not *1");
        // Only one plain star allele on each side passes. A copy count in
        // any spelling, a tandem, a letter or any other sign does not,
        // also when the name is in CPIC's allele table.
        for dip in [
            "*1x≥3/*4",
            "*2x≥3/*4",
            "*4x≥3/*4",
            "*4/*2x≥3",
            "*4xN/*10",
            "*4x2/*10",
            "*4x/*10",
            "*4≥3/*10",
            "*4/*10+*36",
            "*4+*10/*41",
            "*4A/*10",
            "*4/*10;*4/*41",
            "*4/*10/*41",
            "*4/*10 or *41",
            "*4./*10",
            "*.4/*10",
            "*4.1.2/*10",
            "*4.x/*10",
            "**4/*10",
            "*/*10",
            "*4/*-10",
            "*٤/*10",
            "(*4)/*10",
            "[*4]/*10",
        ] {
            assert!(!cyp2d6_two_copy_call(dip), "{dip}");
        }
        for dip in ["*4.013/*10", " *4 / *10 ", "*10.002/*41.001"] {
            assert!(cyp2d6_two_copy_call(dip), "{dip}");
        }
        for (allele, plain) in [
            ("*4", true),
            ("*139", true),
            ("*4.013", true),
            ("*1x≥3", false),
            ("*2x2", false),
            ("*4xN", false),
            ("*36+*10", false),
            ("*4 ", false),
            ("4", false),
            ("*", false),
            ("", false),
        ] {
            assert_eq!(plain_star_allele(allele), plain, "{allele:?}");
        }
        // Every allele of CPIC's table that is written with more than a
        // number is refused beside a plain allele, on either side.
        let mut refused = 0;
        for name in include_str!("../data/cyp2d6-cpic.tsv")
            .lines()
            .filter(|l| l.starts_with('*'))
            .filter_map(|l| l.split('\t').next())
        {
            let number_only = name[1..].bytes().all(|b| b.is_ascii_digit() || b == b'.');
            if !number_only {
                refused += 1;
                assert!(!cyp2d6_two_copy_call(&format!("{name}/*4")), "{name}");
                assert!(!cyp2d6_two_copy_call(&format!("*4/{name}")), "{name}");
            }
        }
        assert!(
            refused >= 20,
            "{refused} names of the table with a copy count or a tandem"
        );
        // Only an explicit Normal shows two plain copies.
        for (cnv, gap) in [
            ("Normal", None),
            (" normal ", None),
            ("N/A", Some("pypgx gave no copy-number call")),
            ("", Some("pypgx gave no copy-number call")),
            (".", Some("pypgx gave no copy-number call")),
            ("WholeDel1", Some("pypgx's copy-number call is WholeDel1")),
            ("WholeDup1", Some("pypgx's copy-number call is WholeDup1")),
            ("Tandem1", Some("pypgx's copy-number call is Tandem1")),
            (
                "Indeterminate",
                Some("pypgx's copy-number call is Indeterminate"),
            ),
        ] {
            assert_eq!(cyp2d6_cnv_gap(cnv).as_deref(), gap, "{cnv:?}");
            assert_eq!(cyp2d6_cnv_normal(cnv), gap.is_none(), "{cnv:?}");
        }
    }

    fn alt_observation(gt: &str, phase_set: Option<PhaseSet>, gq: Option<i64>) -> Observation {
        Observation {
            site: Site {
                filter: "PASS".to_owned(),
                gq,
                ad: "13,14".to_owned(),
            },
            gt: gt.to_owned(),
            alt: 1,
            allele_count: 2,
            phase_set,
            sample_pass: true,
            invalid_format: false,
            gt_present: true,
            record_key: (String::new(), 0, String::new(), String::new()),
        }
    }

    /// Allele definitions for the thiopurine tests: `*1` has no defining
    /// variant, and every other allele one, named after it.
    fn one_site(allele: &str) -> Option<Vec<String>> {
        Some(if allele == "*1" {
            Vec::new()
        } else {
            vec![allele.to_owned()]
        })
    }

    #[test]
    fn thiopurine_snapshot_is_dated_and_lists_cpic_phenotypes() {
        const PHENOTYPES: &str = include_str!("../data/thiopurine-cpic.tsv");
        let first = PHENOTYPES.lines().next().unwrap();
        let date = first.split("retrieved ").nth(1).unwrap_or("");
        assert!(
            date.len() >= 10
                && date[..10]
                    .bytes()
                    .enumerate()
                    .all(|(i, c)| if i == 4 || i == 7 {
                        c == b'-'
                    } else {
                        c.is_ascii_digit()
                    }),
            "the snapshot names the day it was retrieved: {first}"
        );
        assert!(PHENOTYPES.contains("https://api.cpicpgx.org/v1/diplotype"));
        let rows: Vec<Vec<&str>> = PHENOTYPES
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').collect())
            .collect();
        assert!(rows.iter().all(|r| r.len() == 4), "four columns");
        for gene in ["TPMT", "NUDT15"] {
            assert!(rows.contains(&vec![gene, "*1", "*1", "Normal Metabolizer"]));
        }
        assert!(rows.contains(&vec!["TPMT", "*3A", "*5", "Poor Metabolizer"]));
        assert!(rows.contains(&vec!["NUDT15", "*3", "*6", "Poor Metabolizer"]));
        assert!(rows.contains(&vec!["TPMT", "*1", "*8", "Normal Metabolizer"]));
    }

    #[test]
    fn a_nudt15_diplotype_with_the_retired_star2_has_no_phenotype() {
        // Every defining variant supported, every other site reference: the
        // snapshot's legacy rows would give *1/*2 Intermediate and *2/*3
        // Poor Metabolizer, but *2 is a retired name.
        let call = |diplotype| {
            thiopurine_phenotype(
                "NUDT15",
                diplotype,
                one_site,
                |_| Ok(alt_observation("1/1", None, Some(40)).support(20)),
                OtherSites::Reference,
            )
            .unwrap()
        };
        for diplotype in ["*1/*2", "*2/*3", "*2/*2"] {
            assert_eq!(call(diplotype), Some(NUDT15_STAR2_RETIRED), "{diplotype}");
        }
        // Control: the same evidence on a current name keeps CPIC's phenotype.
        assert_eq!(call("*3/*3"), Some("Poor Metabolizer"));
        // TPMT has no retired *2: its row is read as before.
        assert_ne!(
            thiopurine_phenotype(
                "TPMT",
                "*2/*2",
                one_site,
                |_| Ok(alt_observation("1/1", None, Some(40)).support(20)),
                OtherSites::Reference,
            )
            .unwrap(),
            Some(NUDT15_STAR2_RETIRED)
        );
    }

    #[test]
    fn thiopurine_phenotypes_require_complete_diplotype_evidence() {
        let phased = |gt, ps| alt_observation(gt, ps, Some(40)).support(20);
        let unresolved = Some("Indeterminate (thiopurine diplotype evidence)");
        let tpmt = |gt, gq| {
            thiopurine_phenotype(
                "TPMT",
                "*8/*8",
                one_site,
                |_| Ok(alt_observation(gt, None, gq).support(20)),
                OtherSites::Reference,
            )
            .unwrap()
        };
        assert_eq!(tpmt("1/1", Some(40)), Some("Intermediate Metabolizer"));
        assert_eq!(tpmt("0/1", Some(40)), unresolved);
        assert_eq!(tpmt("./1", Some(40)), unresolved);
        assert_eq!(tpmt("1/1", None), unresolved);
        assert_eq!(tpmt("1/1", Some(19)), unresolved);
        let nudt15 = |other| {
            thiopurine_phenotype(
                "NUDT15",
                "*5/*3",
                one_site,
                |a| {
                    Ok(if a == "*3" {
                        phased("0|1", Some(PhaseSet::Explicit(100)))
                    } else {
                        other
                    })
                },
                OtherSites::Reference,
            )
            .unwrap()
        };
        assert_eq!(
            nudt15(phased("1|0", Some(PhaseSet::Explicit(100)))),
            Some("Poor Metabolizer")
        );
        assert_eq!(
            nudt15(phased("0|1", Some(PhaseSet::Explicit(100)))),
            unresolved
        );
        assert_eq!(
            nudt15(phased("1|0", Some(PhaseSet::Explicit(200)))),
            unresolved
        );
        assert_eq!(
            nudt15(phased("1/0", Some(PhaseSet::Explicit(100)))),
            unresolved
        );
        assert_eq!(nudt15(phased("1|0", None)), unresolved);
        assert_eq!(
            thiopurine_phenotype(
                "NUDT15",
                "*3/*5x2",
                one_site,
                |_| unreachable!(),
                OtherSites::Reference
            )
            .unwrap(),
            Some(THIOPURINE_UNLISTED)
        );
        assert_eq!(
            thiopurine_phenotype(
                "NUDT15",
                "Indeterminate",
                one_site,
                |_| unreachable!(),
                OtherSites::Reference
            )
            .unwrap(),
            None
        );
        let one_copy = |gt| move |_: &str| Ok(alt_observation(gt, None, Some(40)).support(20));
        // CPIC's current labels, not pypgx 0.26.0's Indeterminate.
        assert_eq!(
            thiopurine_phenotype(
                "TPMT",
                "*1/*8",
                one_site,
                one_copy("0/1"),
                OtherSites::Reference
            )
            .unwrap(),
            Some("Normal Metabolizer")
        );
        assert_eq!(
            thiopurine_phenotype(
                "TPMT",
                "*1/*5",
                one_site,
                one_copy("0/1"),
                OtherSites::Reference
            )
            .unwrap(),
            Some("Intermediate Metabolizer")
        );
        assert_eq!(
            thiopurine_phenotype(
                "TPMT",
                "*1/*5",
                one_site,
                one_copy("1/1"),
                OtherSites::Reference
            )
            .unwrap(),
            unresolved
        );
        assert_eq!(
            thiopurine_phenotype(
                "TPMT",
                "*1/*1",
                one_site,
                |_| unreachable!(),
                OtherSites::Reference
            )
            .unwrap(),
            Some("Normal Metabolizer")
        );
        assert_eq!(
            thiopurine_phenotype(
                "TPMT",
                "*1/*5",
                |_| None,
                |_| unreachable!(),
                OtherSites::Reference
            )
            .unwrap(),
            unresolved
        );
        // *1 needs a passing reference call at the gene's other defining
        // sites; a called ALT there holds any diplotype.
        let reference = Some(THIOPURINE_REFERENCE);
        for others in [OtherSites::Unassessed, OtherSites::Alt] {
            let want = if others == OtherSites::Alt {
                unresolved
            } else {
                reference
            };
            assert_eq!(
                thiopurine_phenotype("TPMT", "*1/*1", one_site, |_| unreachable!(), others)
                    .unwrap(),
                want
            );
            assert_eq!(
                thiopurine_phenotype("TPMT", "*1/*8", one_site, one_copy("0/1"), others).unwrap(),
                want
            );
        }
        // Without *1 both copies rest on called ALTs.
        assert_eq!(
            thiopurine_phenotype(
                "TPMT",
                "*8/*8",
                one_site,
                one_copy("1/1"),
                OtherSites::Unassessed
            )
            .unwrap(),
            Some("Intermediate Metabolizer")
        );
        assert_eq!(
            thiopurine_phenotype("TPMT", "*8/*8", one_site, one_copy("1/1"), OtherSites::Alt)
                .unwrap(),
            unresolved
        );
    }

    #[test]
    fn thiopurine_alleles_of_several_variants_need_them_on_one_copy() {
        // *3A is the *3B and *3C variants together on one copy.
        let star3a = |a: &str| {
            Some(match a {
                "*1" => Vec::new(),
                "*3A" => vec!["3B".to_owned(), "3C".to_owned()],
                "*3B" => vec!["3B".to_owned()],
                other => vec![other.to_owned()],
            })
        };
        let ps = Some(PhaseSet::Explicit(100));
        let at = |gts: [(&'static str, &'static str); 3]| {
            move |v: &str| {
                let gt = gts.iter().find(|(k, _)| *k == v).map_or("0/0", |(_, g)| g);
                Ok(alt_observation(gt, ps, Some(40)).support(20))
            }
        };
        let tpmt = |d, gts| {
            thiopurine_phenotype("TPMT", d, star3a, at(gts), OtherSites::Reference).unwrap()
        };
        let unresolved = Some(THIOPURINE_UNVERIFIED);
        let cis = [("3B", "1|0"), ("3C", "1|0"), ("*5", "0|0")];
        let trans = [("3B", "1|0"), ("3C", "0|1"), ("*5", "0|0")];
        let unphased = [("3B", "0/1"), ("3C", "0/1"), ("*5", "0/0")];
        assert_eq!(tpmt("*1/*3A", cis), Some("Intermediate Metabolizer"));
        // Unphased, the same two variants may be *3B/*3C, a Poor Metabolizer.
        assert_eq!(tpmt("*1/*3A", unphased), unresolved);
        assert_eq!(tpmt("*1/*3A", trans), unresolved);
        assert_eq!(
            tpmt("*3A/*5", [("3B", "1|0"), ("3C", "1|0"), ("*5", "0|1")]),
            Some("Poor Metabolizer")
        );
        assert_eq!(
            tpmt("*3A/*5", [("3B", "1|0"), ("3C", "0|1"), ("*5", "0|1")]),
            unresolved
        );
        // The shared *3B variant on both copies, *3C on one: no phase needed.
        assert_eq!(
            tpmt("*3A/*3B", [("3B", "1/1"), ("3C", "0/1"), ("*5", "0/0")]),
            Some("Poor Metabolizer")
        );
        assert_eq!(
            tpmt("*3A/*3B", [("3B", "0/1"), ("3C", "0/1"), ("*5", "0/0")]),
            unresolved
        );
    }

    #[test]
    fn nudt15_phase_accepts_another_alt_on_the_other_copy() {
        let multi = |gt: &str, ps| {
            let mut o = alt_observation(gt, ps, Some(40));
            o.allele_count = 3;
            o.support(20)
        };
        let same = Some(PhaseSet::Explicit(100));
        assert_eq!(
            multi("2|1", same),
            Some(AltSupport::Phased {
                phase_set: PhaseSet::Explicit(100),
                first: false
            })
        );
        assert_eq!(
            multi("1|2", same),
            Some(AltSupport::Phased {
                phase_set: PhaseSet::Explicit(100),
                first: true
            })
        );
        assert_eq!(multi("1/2", same), Some(AltSupport::Heterozygous));
        assert_eq!(multi("2|2", same), None);
        assert_eq!(multi("2|0", same), None);
        let nudt15 = |star3: &str, others: OtherSites| {
            thiopurine_phenotype(
                "NUDT15",
                "*3/*5",
                one_site,
                |a| {
                    Ok(if a == "*3" {
                        multi(star3, same)
                    } else {
                        alt_observation("1|0", same, Some(40)).support(20)
                    })
                },
                others,
            )
            .unwrap()
        };
        assert_eq!(
            nudt15("2|1", OtherSites::Reference),
            Some("Poor Metabolizer")
        );
        assert_eq!(
            nudt15("2|1", OtherSites::Alt),
            Some("Indeterminate (thiopurine diplotype evidence)")
        );
        assert_eq!(
            nudt15("1|2", OtherSites::Reference),
            Some("Indeterminate (thiopurine diplotype evidence)")
        );
    }

    #[test]
    fn cyp2c19_core_dosage_is_only_what_passing_records_agree_on() {
        let obs = |gt: &str, gq| alt_observation(gt, None, gq);
        let failed = |gt: &str| {
            let mut o = obs(gt, Some(45));
            o.sample_pass = false;
            o
        };
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/1", Some(45))], 20),
            Some(1)
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("1/1", Some(45))], 20),
            Some(2)
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45))], 20),
            Some(0)
        );
        assert_eq!(cyp2c19_verified_dosage(&[], 20), None);
        assert_eq!(cyp2c19_verified_dosage(&[obs("0/1", Some(12))], 20), None);
        assert_eq!(cyp2c19_verified_dosage(&[obs("1/.", Some(45))], 20), None);
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/1", Some(45)), obs("1/1", Some(45))], 20),
            None
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45)), failed("0/1")], 20),
            None
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45)), obs("./1", Some(12))], 20),
            None
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/0", Some(45)), obs("0/.", Some(45))], 20),
            Some(0)
        );
        assert_eq!(
            cyp2c19_verified_dosage(&[obs("0/1", Some(45)), failed("1/1")], 20),
            Some(1)
        );
        for rows in [
            vec![obs("0/1", Some(45))],
            vec![obs("1/1", Some(45))],
            vec![obs("0/1", Some(12))],
            vec![obs("0/1", Some(45)), obs("1/1", Some(45))],
            vec![obs("0/1", Some(45)), failed("1/1")],
        ] {
            let (_, held) = cyp2c19_marker(&rows, 20).unwrap();
            assert_eq!(held, cyp2c19_verified_dosage(&rows, 20));
        }
    }

    #[test]
    fn cyp2c19_keeps_the_core_alt_unresolved_when_no_allele_accounts_for_it() {
        let variants = |allele: &str| {
            Some(if allele == "*2" {
                vec![CYP2C19_STAR2_CORE.to_owned()]
            } else {
                vec![]
            })
        };
        assert!(!cyp2c19_core_explained("*38/*38", 1, variants));
        assert!(!cyp2c19_core_explained("No call", 1, variants));
        assert!(!cyp2c19_core_explained("*2/*38", 2, variants));
        assert!(cyp2c19_core_explained("*38/*2", 1, variants));
        assert_eq!(alt_observation("0/0", None, Some(45)).support(20), None);
        let low = alt_observation("0/1", None, Some(5));
        assert!(low.mentions_alt());
        assert_eq!(low.support(20), None);
        let partial = alt_observation("1/.", None, Some(45));
        assert!(partial.mentions_alt());
        assert_eq!(partial.support(20), None);
        assert_eq!(
            alt_observation("0/1", None, Some(45)).support(20),
            Some(AltSupport::Heterozygous)
        );
    }

    #[test]
    fn defining_alt_must_be_found_in_complete_gt() {
        for genotype in ["0/0", "0/2", "./.", "1|.", "0|3"] {
            assert!(!genotype_calls_alt(genotype, 1, 2), "{genotype}");
        }
        for genotype in ["0/1", "1|0", "2|1"] {
            assert!(genotype_calls_alt(genotype, 1, 2), "{genotype}");
        }
    }

    #[test]
    fn star_alleles_of_a_diplotype() {
        assert_eq!(star_alleles("*2x2/*4"), ["*2", "*4"]);
        assert_eq!(star_alleles("*36+*10/*10"), ["*36", "*10"]);
        assert_eq!(star_alleles("*1xN/*4"), ["*1", "*4"]);
        assert!(star_alleles("Indeterminate").is_empty());
        assert!(star_alleles("*1").is_empty());
    }

    fn defs(a: &str) -> Option<Vec<String>> {
        let v = |xs: &[&str]| Some(xs.iter().map(|x| (*x).to_owned()).collect());
        match a {
            "*1" => v(&[]),
            "*2" => v(&["10-94775367-A-G", "10-94781859-G-A"]),
            "*17" => v(&["10-94761900-C-T"]),
            _ => None,
        }
    }

    fn vcf(
        gq: Option<i64>,
        filt: &str,
        drop: &str,
    ) -> impl FnMut(&str) -> Result<Option<Site>, Error> {
        let filt = filt.to_owned();
        let drop = drop.to_owned();
        move |v: &str| {
            let site = |f: &str, gq, ad: &str| Site {
                filter: f.to_owned(),
                gq,
                ad: ad.to_owned(),
            };
            Ok(match v {
                _ if v == drop => None,
                "10-94775367-A-G" => Some(site("PASS", Some(48), "20,19")),
                "10-94781859-G-A" => Some(site(&filt, gq, "26,3")),
                "10-94761900-C-T" => Some(site("PASS", Some(60), "0,31")),
                _ => None,
            })
        }
    }

    fn ev(d: &str, gq: Option<i64>, filt: &str, drop: &str) -> [String; 5] {
        defining_evidence(d, defs, vcf(gq, filt, drop), DEFAULT_GQ_FLOOR).unwrap()
    }

    #[test]
    fn a_low_gq_defining_variant_flags_the_call() {
        let e = ev("*2/*17", Some(12), "PASS", "");
        assert_eq!(e[4], LOW_GQ);
        assert_eq!(e[1..3], ["12", "chr10:94781859 G>A GQ 12 AD 26,3"]);
        assert_eq!((e[0].as_str(), e[3].as_str()), ("3/3 in the VCF", "PASS"));
        assert_eq!(ev("*2/*17", Some(50), "PASS", "")[4], "ok");
        assert_eq!(ev("*2/*17", Some(19), "PASS", "")[4], LOW_GQ);
        assert_eq!(ev("*2/*17", Some(20), "PASS", "")[4], "ok");
        assert_eq!(ev("*2/*17", None, "PASS", "")[4], NO_GQ);
    }

    #[test]
    fn missing_unfiltered_and_unknown_variants_are_named() {
        assert_eq!(
            ev("*2/*17", Some(50), "PASS", "10-94775367-A-G")[3],
            "not in the VCF: chr10:94775367 A>G"
        );
        assert_eq!(
            ev("*2/*17", Some(50), "RefCall", "")[3],
            "not PASS: chr10:94781859 G>A RefCall"
        );
        assert_eq!(
            ev("*2/*17", Some(50), ".", "")[3],
            "not PASS: chr10:94781859 G>A no filter"
        );
        assert_eq!(
            ev("*1/*1", Some(50), "PASS", ""),
            ["none", "N/A", "N/A", "none", "N/A"]
        );
        assert_eq!(
            ev("*2/*99", Some(50), "PASS", "")[3],
            "not in pypgx's table: *99"
        );
        assert_eq!(
            ev("*98/*99", Some(50), "PASS", ""),
            [
                "unknown",
                "N/A",
                "N/A",
                "not in pypgx's table: *98, *99",
                "N/A"
            ]
        );
        assert_eq!(
            ev("Indeterminate", Some(50), "PASS", ""),
            ["N/A", "N/A", "N/A", "N/A", "N/A"]
        );
    }

    #[test]
    fn core_variants_sorted_and_unknowns_refused() {
        let t = Tables {
            genes: vec![
                ("CYP2C19".into(), true, true),
                ("GSTM1".into(), true, false),
                ("CYP2D7".into(), false, false),
            ],
            alleles: vec![
                (
                    "CYP2C19".into(),
                    "*2".into(),
                    Some("10-94781859-G-A,10-94775367-A-G".into()),
                    Some(false),
                ),
                ("CYP2C19".into(), "*1".into(), None, None),
            ],
        };
        assert_eq!(
            t.core_variants("CYP2C19", "*2").unwrap(),
            ["10-94775367-A-G", "10-94781859-G-A"]
        );
        assert_eq!(
            t.core_variants("CYP2C19", "*1").unwrap(),
            Vec::<String>::new()
        );
        assert_eq!(t.core_variants("CYP2C19", "*99"), None);
        assert_eq!(t.core_variants("CYP2D7", "*1"), None);
        assert_eq!(t.has_phenotype("GSTM1"), Ok(false));
        assert!(t.has_phenotype("CYP2D7").is_err());
    }

    fn clinical_evidence_vcf() -> Vcf {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/fixtures/pgx/summary/clinical-evidence.vcf.gz"
        );
        Vcf::open(path).unwrap()
    }

    #[test]
    fn sample_filter_withholds_cyp2d6_verification_without_changing_generic_lookup() {
        let mut vcf = clinical_evidence_vcf();
        let failed = "22-42128945-C-T";
        let passing = "22-42128946-C-T";
        assert_eq!(vcf.lookup(failed, false).unwrap().unwrap().filter, "PASS");
        let evidence = |vcf: &mut Vcf, marker: &str| {
            defining_evidence(
                "*2x2/*41",
                |allele| {
                    Some(vec![if allele == "*2" {
                        marker.to_owned()
                    } else {
                        "22-42128947-C-T".to_owned()
                    }])
                },
                |variant| Ok(vcf.lookup(variant, true).unwrap()),
                20,
            )
            .unwrap()
        };
        let mut evidence_failed = evidence(&mut vcf, failed);
        assert!(evidence_failed[3].contains("sample FT LowGQ"));
        cyp2d6_evidence("*2x2/*41", &mut evidence_failed, None);
        assert_ne!(evidence_failed[4], CYP2D6_GT_VERIFIED);
        let mut evidence_passing = evidence(&mut vcf, passing);
        cyp2d6_evidence("*2x2/*41", &mut evidence_passing, None);
        assert_eq!(evidence_passing[4], CYP2D6_GT_VERIFIED);
    }

    #[test]
    fn cyp2c19_keeps_matching_split_records_and_detects_conflicting_dosage() {
        let mut vcf = clinical_evidence_vcf();
        for (marker, matches, copies) in [
            (CYP2C19_STAR2_CORE, 1, Some(1)),
            ("10-94781860-G-A", 2, Some(1)),
            ("10-94781861-G-A", 2, None),
        ] {
            let rows = vcf
                .observations(marker, false, ObservationSearch::AllMatching)
                .unwrap();
            assert_eq!(rows.len(), matches, "{marker}");
            let (observed, dosage) = cyp2c19_marker(&rows, 20).unwrap();
            assert!(observed.mentions_alt(), "{marker}");
            assert_eq!(dosage, copies, "{marker}");
        }
    }

    #[test]
    fn unique_marker_lookup_ignores_unrelated_alts_at_the_same_position() {
        let mut vcf = clinical_evidence_vcf();
        let rows = vcf
            .observations("10-94781859-G-A", true, ObservationSearch::UniqueAllele)
            .unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].gt, "0/1");
        let duplicates = vcf
            .observations("10-94781861-G-A", true, ObservationSearch::UniqueAllele)
            .unwrap();
        assert!(
            duplicates.is_empty(),
            "conflicting readings of the same ALT"
        );
    }

    #[test]
    fn thiopurine_phase_set_uses_vcf_implicit_phase_and_rejects_missing_ps() {
        let mut vcf = clinical_evidence_vcf();
        for (second, expected) in [
            ("13-48045719-C-T", "Poor Metabolizer"),
            (
                "13-48045720-C-T",
                "Indeterminate (thiopurine diplotype evidence)",
            ),
            (
                "13-48045721-C-T",
                "Indeterminate (thiopurine diplotype evidence)",
            ),
        ] {
            let phenotype = thiopurine_phenotype(
                "NUDT15",
                "*3/*5",
                |allele| {
                    Some(vec![
                        if allele == "*3" {
                            "13-48037766-A-G"
                        } else {
                            second
                        }
                        .to_owned(),
                    ])
                },
                |marker| {
                    Ok(vcf
                        .observations(marker, true, ObservationSearch::UniqueAllele)
                        .unwrap()
                        .pop()
                        .and_then(|row| row.support(20)))
                },
                OtherSites::Reference,
            )
            .unwrap();
            assert_eq!(phenotype, Some(expected), "{second}");
        }
    }

    #[test]
    fn a_vcf_without_contig_lines_is_still_looked_up() {
        let path = format!(
            "{}/../../../tests/fixtures/pgx/summary/no-contig.vcf.gz",
            env!("CARGO_MANIFEST_DIR")
        );
        let mut v = Vcf::open(&path).unwrap();
        let site = v.lookup("10-94781859-G-A", false).unwrap().unwrap();
        assert_eq!(site.gq, Some(12));
        assert_eq!(site.filter, "PASS");
    }

    #[test]
    fn parse_evidence_format_rejects_all_seven_duplicate_keys() {
        assert!(parse_evidence_format("GT:FT:GQ:PS:PSL:AD:LEN").is_some());
        for (label, fmt) in [
            ("dup-gt-adj", "GT:GT:GQ"),
            ("dup-gt-sep", "GT:DP:GT:GQ"),
            ("dup-ft-adj", "GT:FT:FT:GQ"),
            ("dup-ft-sep", "FT:GT:GQ:FT"),
            ("dup-gq-adj", "GT:GQ:GQ"),
            ("dup-gq-sep", "GQ:GT:DP:GQ"),
            ("dup-ps-adj", "GT:GQ:PS:PS"),
            ("dup-ps-sep", "PS:GT:GQ:PS"),
            ("dup-psl-adj", "GT:GQ:PSL:PSL"),
            ("dup-psl-sep", "PSL:GT:GQ:PSL"),
            ("dup-ad-adj", "GT:GQ:AD:AD"),
            ("dup-ad-sep", "AD:GT:GQ:AD"),
            ("dup-len-adj", "GT:GQ:LEN:LEN"),
            ("dup-len-sep", "LEN:GT:GQ:LEN"),
        ] {
            assert!(
                parse_evidence_format(fmt).is_none(),
                "{label} ({fmt}) must be rejected"
            );
        }
    }
}
