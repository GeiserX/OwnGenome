//! The sections of the recommendations text beside the gene results, each
//! a list of lines.

use crate::guidance::{GuidanceMap, gene_drugs};
use crate::pyio::PyErr;
use crate::report::{GeneCall, PositionRead, Score, position_genotype};
use crate::status::{Status, is_normal};
use crate::tables::{
    ClinvarHit, ConsensusRow, Contraindication, Inhibitors, Medication, PypgxCall, ReportIf,
    norm_drug, pypgx_called,
};
use pycompat::fmt::general;
use pycompat::json::Value;
use pycompat::text::{lower, strip};
use std::collections::{BTreeSet, HashMap, HashSet};

type Related = HashMap<String, Vec<String>>;

// --- single-position fallback --------------------------------------------

/// The CPIC warfarin guideline, which the single-position fallback cites.
pub const WARFARIN_GUIDELINE: &str =
    "https://cpicpgx.org/guidelines/guideline-for-warfarin-and-cyp2c9-and-vkorc1/";
const FALLBACK_LABEL: &str = "single-position fallback, not a PharmCAT call";

/// A gene whose CPIC warfarin guidance rests on one position. When PharmCAT
/// gives no single result for it (extra unphased heterozygous calls
/// elsewhere in CYP4F2 can leave no diplotype that matches), the genotype
/// PharmCAT itself read there, in the gene's `variants` list, still says
/// what the rule needs.
pub struct SinglePosition {
    pub gene: &'static str,
    pub rsid: &'static str,
    pub reference: &'static str,
    pub variant: &'static str,
    /// The star allele PharmCAT names after the variant, if any.
    pub star: Option<&'static str>,
    /// The genotype in words, from the number of variant alleles.
    pub spell: fn(usize) -> String,
    pub rule: &'static str,
    /// What a genotype with no variant allele means for the rule.
    pub no_variant: &'static str,
}

/// CYP4F2 *3 and VKORC1 -1639. rs9923231 is VKORC1 -1639G>A; the gene is on
/// the minus strand, so the genomic C is -1639 G and T is -1639 A.
pub const SINGLE_POSITION: [SinglePosition; 2] = [
    SinglePosition {
        gene: "CYP4F2",
        rsid: "rs2108622",
        reference: "C",
        variant: "T",
        star: Some("*3"),
        spell: |n| {
            let copies = ["no copy", "one copy", "two copies"][n];
            format!("{copies} of the *3 variant (T, p.V433M)")
        },
        rule: "the CPIC warfarin dosing algorithm for patients not of African ancestry adds 5-10% to the dose of a CYP4F2 *3 carrier.",
        no_variant: "The CPIC warfarin rule for this position does not apply.",
    },
    SinglePosition {
        gene: "VKORC1",
        rsid: "rs9923231",
        reference: "C",
        variant: "T",
        star: None,
        spell: |n| format!("-1639 {}{}", "G".repeat(2 - n), "A".repeat(n)),
        rule: "the CPIC warfarin guideline doses by a pharmacogenetic algorithm that takes VKORC1 -1639G>A with CYP2C9; each A allele lowers the expected dose.",
        // GG is an input to the dosing algorithm, not a genotype it skips.
        no_variant: "This is the reference input to the CPIC warfarin dosing algorithm: no VKORC1 dose reduction, and the algorithm still uses it with CYP2C9.",
    },
];

/// The single-position fallback for each [`SINGLE_POSITION`] gene PharmCAT
/// left without a single result. A variant carrier is a WARNING line, so the
/// summary and the reports carry it; every line says it is not PharmCAT's
/// call. PharmCAT's own result for the gene is left as it is.
pub fn fallback_lines(calls: &[GeneCall], data: &Value) -> Vec<String> {
    let mut lines = Vec::new();
    for c in calls {
        let Some(sp) = SINGLE_POSITION.iter().find(|s| s.gene == c.gene) else {
            continue;
        };
        let status = c.status();
        if !matches!(status, Status::NotCalled | Status::Ambiguous) || c.outside || c.undocumented {
            continue;
        }
        let what = if status == Status::NotCalled {
            "no result"
        } else {
            "no single result"
        };
        let (alleles, call) = match position_genotype(data, &c.gene, sp.rsid) {
            PositionRead::Absent => {
                lines.push(format!(
                    "  {} -- PharmCAT has {what}, and its report lists no genotype at {}: not callable.",
                    c.gene, sp.rsid
                ));
                continue;
            }
            PositionRead::Read { bases, shown }
                if bases.iter().all(|a| a == sp.reference || a == sp.variant) =>
            {
                (bases, shown)
            }
            PositionRead::Read { shown, .. } => {
                lines.push(format!(
                    "  {} -- PharmCAT has {what}; {} reads {shown}, not two of {} and {}: not callable.",
                    c.gene, sp.rsid, sp.reference, sp.variant
                ));
                continue;
            }
            PositionRead::Unclear(calls) => {
                let got = match calls.as_slice() {
                    [call] if call.is_empty() => {
                        "has no genotype in the VCF PharmCAT read".to_owned()
                    }
                    [call] => format!(
                        "reads {call}, not two of {} and {}",
                        sp.reference, sp.variant
                    ),
                    // Several rows: reads of one sample that give no one
                    // complete genotype.
                    calls => format!(
                        "has {} reads in the report that give no one complete genotype ({})",
                        calls.len(),
                        calls
                            .iter()
                            .map(|call| if call.is_empty() {
                                "none"
                            } else {
                                call.as_str()
                            })
                            .collect::<Vec<_>>()
                            .join("; ")
                    ),
                };
                lines.push(format!(
                    "  {} -- PharmCAT has {what}; {} {got}: not callable.",
                    c.gene, sp.rsid
                ));
                continue;
            }
        };
        let n = alleles.iter().filter(|a| *a == sp.variant).count();
        let head = format!(
            "PharmCAT has {what} for {}; {FALLBACK_LABEL}: {} reads {call}, {}.",
            c.gene,
            sp.rsid,
            (sp.spell)(n)
        );
        if n > 0 {
            lines.push(format!("  WARNING: {head}"));
            lines.push(format!("    Warfarin (CPIC): {}", sp.rule));
            lines.push(format!("    {WARFARIN_GUIDELINE}"));
        } else {
            lines.push(format!("  {head} {}", sp.no_variant));
        }
    }
    lines
}

/// The CPIC warfarin rule for a [`SINGLE_POSITION`] gene PharmCAT did call
/// but without a function phenotype (it gives CYP4F2 none), so the gene is
/// unclassified or incomplete and gets no drug list. A carrier of the
/// variant gets the WARNING the fallback gives when the gene has no call.
/// The count comes from the genotype PharmCAT read at the position, else
/// from the alleles of the called diplotype named after the variant (`*3`).
/// Indented to sit under the gene's line.
pub fn called_position_lines(c: &GeneCall, data: &Value) -> Vec<String> {
    let Some(sp) = SINGLE_POSITION.iter().find(|s| s.gene == c.gene) else {
        return Vec::new();
    };
    if c.outside
        || c.undocumented
        || !matches!(c.status(), Status::Unclassified | Status::Incomplete)
    {
        return Vec::new();
    }
    // Every row for the position, in every entry of the gene: a genotype
    // counts only when all of them give the same complete one. Rows that
    // differ, or one without a complete genotype, give no rule at all,
    // from the read or from the diplotype.
    let read = match position_genotype(data, &c.gene, sp.rsid) {
        PositionRead::Absent => None,
        PositionRead::Read { bases, shown }
            if bases.iter().all(|a| a == sp.reference || a == sp.variant) =>
        {
            let n = bases.iter().filter(|a| *a == sp.variant).count();
            Some((format!("{} reads {shown}", sp.rsid), n))
        }
        PositionRead::Read { .. } | PositionRead::Unclear(_) => return Vec::new(),
    };
    let (how, n) = match (read, sp.star) {
        (Some(r), _) => r,
        // Several candidate diplotypes: only the copies every one of them
        // carries are certain. A diplotype with an allele PharmCAT could
        // not name (`*3/Unknown`) gives no count: the copy it does not
        // name may be the variant or not, and the dose rule needs the
        // count.
        (None, Some(star)) if !c.labels.is_empty() && !c.partial() => {
            let n = c
                .labels
                .iter()
                .map(|l| {
                    l.split(['/', '|'])
                        .filter(|a| strip(a, None) == star)
                        .count()
                })
                .min()
                .unwrap_or(0);
            let how = if c.labels.len() == 1 {
                format!("the diplotype names {star}")
            } else {
                format!("every candidate diplotype names {star}")
            };
            (how, n)
        }
        _ => return Vec::new(),
    };
    if n == 0 {
        return Vec::new();
    }
    vec![
        format!(
            "    WARNING: PharmCAT calls {} {} with no function phenotype, so no drug list is \
             given for it; {how}, {}.",
            c.gene,
            c.diplotype,
            (sp.spell)(n)
        ),
        format!("      Warfarin (CPIC): {}", sp.rule),
        format!("      {WARFARIN_GUIDELINE}"),
    ]
}

// --- pypgx ----------------------------------------------------------------

/// One allele name in a form both tools share. PharmCAT names the alleles
/// of a single-position gene (VKORC1, IFNL3) `rs9923231 reference (C)` and
/// `rs9923231 variant (T)`, where pypgx writes `Reference` and `rs9923231`.
fn norm_allele(allele: &str) -> String {
    let a = strip(allele, None);
    let parts: Vec<&str> = a.split(' ').collect();
    if let [id, kind, bases] = parts[..]
        && !id.is_empty()
        && !id.chars().any(pycompat::text::is_space)
        && matches!(kind, "variant" | "reference")
        && bases
            .strip_prefix('(')
            .and_then(|b| b.strip_suffix(')'))
            .is_some_and(|b| !b.is_empty() && b.chars().all(|c| "ACGT".contains(c)))
    {
        return if kind == "reference" {
            "Reference".to_owned()
        } else {
            id.to_owned()
        };
    }
    if lower(a) == "reference" {
        "Reference".to_owned()
    } else {
        a.to_owned()
    }
}

/// A diplotype's alleles in a shared form and order: either tool may put
/// them in either order.
pub fn norm_diplotype(diplotype: &str) -> Vec<String> {
    let mut alleles: Vec<String> = diplotype.split('/').map(norm_allele).collect();
    alleles.sort();
    alleles
}

/// pypgx 0.26.0 and PharmCAT 3.4.0 give one sequence two names in these
/// genes: `(gene, pypgx name, PharmCAT name)`. pypgx names the NAT2
/// haplotype of the GRCh38 reference `*12` (its GRCh38 default, with no core
/// variant); PharmCAT names the same haplotype `*1`, its reference allele.
const PYPGX_ALIASES: &[(&str, &str, &str)] = &[("NAT2", "*12", "*1")];

/// pypgx's diplotype of `gene` with its allele names as PharmCAT gives the
/// same sequences, for comparing the two; the report still shows pypgx's.
fn pypgx_as_pharmcat(gene: &str, diplotype: &str) -> String {
    diplotype
        .split('/')
        .map(|allele| {
            let a = allele.trim();
            PYPGX_ALIASES
                .iter()
                .find(|(g, from, _)| *g == gene && *from == a)
                .map_or(allele, |(_, _, to)| to)
        })
        .collect::<Vec<_>>()
        .join("/")
}

/// True when any of PharmCAT's diplotype labels for `c` (falling back to
/// `c.diplotype` when `labels` is empty) matches `other` after normalization.
///
/// pypgx writes a male G6PD call as `<allele>/MALE`: `MALE` marks the one X,
/// not a second allele. PharmCAT writes the same call as `<allele>` on a
/// haploid chrX or `<allele>/<allele>` on a diploid one, so either matches.
fn matches_call(c: &GeneCall, other: &str) -> bool {
    let target = norm_diplotype(other);
    let one_x = match &target[..] {
        [a, m] | [m, a] if c.gene == "G6PD" && m == "MALE" && a != "MALE" => Some(a.clone()),
        _ => None,
    };
    let same = |label: &str| {
        let alleles = norm_diplotype(label);
        match &one_x {
            Some(a) => match &alleles[..] {
                [x] => x == a,
                [x, y] => x == a && y == a,
                _ => false,
            },
            // A CYP2D6 tandem spelled copy by copy (`*36+*36+*10`) and with
            // a count (`*36x2+*10`) is one call, as step 36 reads it.
            None => {
                alleles == target
                    || (c.gene == "CYP2D6" && og_steps::pgx_rules::same_diplotype(label, other))
            }
        }
    };
    if c.labels.is_empty() {
        same(&c.diplotype)
    } else {
        c.labels.iter().any(|l| same(l))
    }
}

/// One row of the PharmCAT/pypgx comparison.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Comparison {
    pub gene: String,
    pub pharmcat: String,
    pub pypgx: String,
    pub matched: &'static str,
    pub called_by: &'static str,
    pub pharmcat_phenotype: String,
    pub pypgx_phenotype: String,
    /// pypgx's non-normal copy-number call ([`PypgxCall::structural`]).
    pub pypgx_structural: Option<String>,
}

impl Comparison {
    pub fn cells(&self) -> [&str; 7] {
        [
            &self.gene,
            &self.pharmcat,
            &self.pypgx,
            self.matched,
            self.called_by,
            &self.pharmcat_phenotype,
            &self.pypgx_phenotype,
        ]
    }
}

/// Genes whose pypgx 0.26.0 phenotype rests on allele functions CPIC has
/// since changed (CYP2B6 `*22`, `*24`, `*35`, `*37`; SLCO1B1 `*39`, `*41`,
/// `*45`). The comparison marks their pypgx label, and the step 27 warning
/// leaves a non-normal one out. Step 32 maps TPMT and NUDT15 to CPIC itself.
/// The same list as `og_steps::pypgx_summary::LEGACY_PYPGX_GENES`, which
/// marks the label in step 32's table already; a marked label is not marked
/// again.
const LEGACY_PYPGX_GENES: [&str; 2] = ["CYP2B6", "SLCO1B1"];
/// The mark on such a label (the words of
/// `og_steps::pypgx_summary::LEGACY_PYPGX_LABEL`).
pub const LEGACY_PYPGX_LABEL: &str = "legacy pypgx 0.26.0 label";

/// pypgx's phenotype of `gene`, marked when it is a legacy label.
fn pypgx_evidence_held(phenotype: &str) -> bool {
    phenotype == og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD
}

fn mark_legacy(gene: &str, phenotype: String) -> String {
    if !LEGACY_PYPGX_GENES.contains(&gene)
        || matches!(phenotype.as_str(), "" | "N/A" | "no pypgx phenotype rule")
        || pypgx_evidence_held(&phenotype)
        || phenotype.contains(LEGACY_PYPGX_LABEL)
    {
        return phenotype;
    }
    format!("{phenotype} ({LEGACY_PYPGX_LABEL})")
}

/// pypgx's phenotype of `gene` as a warning gives it. A legacy label may be
/// stronger or weaker than CPIC's current phenotype of the same diplotype,
/// so a warning leaves it out. A normal one stays: no diplotype that pypgx
/// 0.26.0 calls normal in these genes holds an allele CPIC has changed.
fn warned_phenotype<'a>(gene: &str, phenotype: &'a str) -> &'a str {
    if phenotype.is_empty() {
        "no phenotype"
    } else if LEGACY_PYPGX_GENES.contains(&gene) && !is_normal(phenotype) {
        "phenotype not shown: legacy pypgx 0.26.0 label; look the diplotype up in CPIC's current table"
    } else {
        phenotype
    }
}

/// Rows for the genes either tool called, by gene name. The phenotypes sit
/// beside the diplotypes so a gene pypgx has no phenotype rule for (step 32
/// writes `no pypgx phenotype rule`) still shows the phenotype PharmCAT gave.
pub fn compare(calls: &[GeneCall], pypgx: &HashMap<String, PypgxCall>) -> Vec<Comparison> {
    compare_with_core_hold(calls, pypgx, None)
}

/// When reconciliation holds two source calls, display both for review.
pub(crate) fn compare_with_core_hold(
    calls: &[GeneCall],
    pypgx: &HashMap<String, PypgxCall>,
    held_call: Option<&GeneCall>,
) -> Vec<Comparison> {
    // A gene is one row, under PharmCAT's spelling when PharmCAT lists it:
    // pypgx's map files a gene in upper case ([`crate::tables::pypgx_gene`]).
    let genes: BTreeSet<&str> = calls
        .iter()
        .map(|c| c.gene.as_str())
        .chain(
            pypgx
                .keys()
                .map(String::as_str)
                .filter(|k| !calls.iter().any(|c| c.gene.eq_ignore_ascii_case(k))),
        )
        .collect();
    let mut rows = Vec::new();
    for gene in genes {
        let pg = crate::tables::pypgx_call(pypgx, gene);
        let held_call = held_call.filter(|call| {
            call.gene == gene && pg.is_some_and(|p| pypgx_called(gene, &p.diplotype))
        });
        let c = held_call.or_else(|| calls.iter().find(|c| c.gene == gene));
        let pc_ok = c.is_some_and(|c| c.called && !c.ambiguous());
        let pc_dip = match c {
            Some(c) if c.ambiguous() => {
                format!("ambiguous ({} possible diplotypes)", c.labels.len())
            }
            Some(c) => c.diplotype.clone(),
            None => "Not called".to_owned(),
        };
        let (pg_dip, pg_phen) = match pg {
            Some(p) if !p.diplotype.is_empty() => (p.diplotype.clone(), p.phenotype.clone()),
            Some(p) => ("Not called".to_owned(), p.phenotype.clone()),
            None => ("Not called".to_owned(), String::new()),
        };
        let raw_pg_called = pypgx_called(gene, &pg_dip);
        let pc_undoc = c.is_some_and(|c| c.undocumented);
        let pc_core_unresolved = c.is_some_and(|c| c.phenotype == crate::report::CYP2C19_REVIEW);
        let pg_core_unresolved = gene == "CYP2C19"
            && (pg_phen == crate::report::CYP2C19_REVIEW
                || (pc_core_unresolved && is_normal(&pg_phen)));
        let (pg_dip, pg_phen) = if pg_core_unresolved && held_call.is_none() {
            (
                "Indeterminate".to_owned(),
                crate::report::CYP2C19_REVIEW.to_owned(),
            )
        } else {
            (pg_dip, pg_phen)
        };
        let pg_ok = pypgx_called(gene, &pg_dip);
        let pg_evidence_held = pypgx_evidence_held(&pg_phen);
        // Without a diplotype (or when held for variant evidence) the label
        // does not carry a legacy CPIC phenotype mark.
        let pg_phen = if pg_ok && !pg_evidence_held {
            mark_legacy(gene, pg_phen)
        } else {
            pg_phen
        };
        let (matched, called_by) = match (pc_ok, pg_ok) {
            (_, true) if pg_evidence_held => ("unresolved", "unresolved"),
            (true, true) if held_call.is_some() => ("unresolved", "unresolved"),
            (false, _) if pc_undoc && pc_core_unresolved && raw_pg_called => {
                ("unresolved", "unresolved")
            }
            (false, false) => continue,
            (false, true) if pc_core_unresolved || pc_undoc => ("unresolved", "unresolved"),
            (false, true) => ("pypgx only", "pypgx only"),
            // pypgx's summary gives the gene no result that can be used:
            // its rows differ, its row holds a diplotype beside another
            // status than `called`, or its header names a column twice.
            // That is not pypgx saying that the gene has no call.
            (true, false) if pg_dip.starts_with(crate::tables::PYPGX_NO_RESULT) => {
                ("unresolved", "unresolved")
            }
            (true, false) => ("PharmCAT only", "PharmCAT only"),
            (true, true)
                if c.is_some_and(|c| matches_call(c, &pypgx_as_pharmcat(gene, &pg_dip))) =>
            {
                ("Yes", "both")
            }
            (true, true) => ("No", "both"),
        };
        rows.push(Comparison {
            gene: gene.to_owned(),
            pharmcat: pc_dip,
            pypgx: pg_dip,
            matched,
            called_by,
            pharmcat_phenotype: c.map(GeneCall::shown).unwrap_or_default(),
            pypgx_phenotype: pg_phen,
            pypgx_structural: pg.and_then(|p| p.structural()).map(str::to_owned),
        });
    }
    rows
}

/// Said of a normal pypgx call for a gene PharmCAT could not settle.
pub const PYPGX_NORMAL_UNCONFIRMED: &str = "unconfirmed: pypgx reads a position missing from the VCF as reference, so this call does not rule out a variant where PharmCAT had no genotype.";

/// Whether a disagreement leaves both phenotypes normal with no copy-number
/// change in pypgx's call: the one rule for step 27's NOTE, the export and
/// the family table. An empty phenotype is not a normal one. A normal legacy
/// label is (`warned_phenotype`).
///
/// The comparison holds PharmCAT's phenotype as the reports show it. The note
/// of a phenotype taken from the drug annotations is no part of it.
pub fn both_normal(pharmcat: &str, pypgx: &str, structural: Option<&str>) -> bool {
    let note = format!(" [{}]", crate::guidance::INDETERMINATE_NOTE);
    is_normal(&pharmcat.replace(&note, "")) && is_normal(pypgx) && structural.is_none()
}

/// How the warning of a gene that both tools called differently starts.
const DISAGREE: &str = "PharmCAT and pypgx (step 32) disagree on ";

/// The gene of such a warning, as a summary keeps it (without `WARNING:`);
/// `None` for any other warning.
pub fn disagreed_gene(warning: &str) -> Option<&str> {
    let (gene, _) = warning.strip_prefix(DISAGREE)?.split_once(':')?;
    Some(gene)
}

/// The line for a gene both tools called with different diplotypes (a
/// comparison row `No`). PharmCAT's guidance stays PharmCAT's, marked as not
/// confirmed. A WARNING unless both phenotypes are normal and pypgx saw no
/// copy-number change (a deletion, duplication or hybrid can sit under a
/// normal-looking phenotype); the whole warning sits on one line, the one
/// the summary keeps.
fn conflict_line(r: &Comparison, guidance: &GuidanceMap, related: &Related) -> String {
    let gene = &r.gene;
    let phen = |p: &str| {
        if p.is_empty() {
            "no phenotype".to_owned()
        } else {
            p.to_owned()
        }
    };
    let (pc, pc_phen) = (&r.pharmcat, phen(&r.pharmcat_phenotype));
    let (pg, pg_phen) = (&r.pypgx, warned_phenotype(gene, &r.pypgx_phenotype));
    let structural = r
        .pypgx_structural
        .as_deref()
        .map_or(String::new(), |c| format!(", copy-number call {c}"));
    if both_normal(
        &r.pharmcat_phenotype,
        &r.pypgx_phenotype,
        r.pypgx_structural.as_deref(),
    ) {
        return format!(
            "  NOTE: PharmCAT called {gene} {pc} ({pc_phen}) and pypgx (step 32) called {pg} ({pg_phen}): the diplotypes differ, both phenotypes are normal."
        );
    }
    let names = gene_drugs(gene, guidance, related);
    let what = if names.is_empty() {
        format!("PharmCAT's guidance for {gene}")
    } else {
        format!("PharmCAT's guidance for {}", names.join(", "))
    };
    format!(
        "  WARNING: {DISAGREE}{gene}: PharmCAT called {pc} ({pc_phen}), pypgx called {pg} ({pg_phen}{structural}). {what} is not confirmed by pypgx: confirm {gene} with a clinical test before acting on it."
    )
}

/// Lines for genes PharmCAT reports on but could not call, or called
/// `incomplete`, while pypgx did: the medications section is silent on them,
/// so say so. A gene both tools called differently gets a line too: its
/// guidance follows PharmCAT's call alone. Genes step 36 held back are left
/// to its section.
pub fn pypgx_warnings(
    calls: &[GeneCall],
    pypgx: &HashMap<String, PypgxCall>,
    guidance: &GuidanceMap,
    related: &Related,
    held_back: &HashSet<String>,
) -> Vec<String> {
    pypgx_warnings_with_noted(calls, pypgx, guidance, related, held_back, &HashSet::new())
}

pub fn pypgx_warnings_with_noted(
    calls: &[GeneCall],
    pypgx: &HashMap<String, PypgxCall>,
    guidance: &GuidanceMap,
    related: &Related,
    held_back: &HashSet<String>,
    already_noted: &HashSet<String>,
) -> Vec<String> {
    // The comparison's own rule decides what a conflict is.
    let conflicts: HashMap<String, Comparison> = compare(calls, pypgx)
        .into_iter()
        .filter(|r| r.matched == "No")
        .map(|r| (r.gene.clone(), r))
        .collect();
    let mut lines = Vec::new();
    let mut noted_held: HashSet<String> = already_noted
        .iter()
        .map(|g| g.to_ascii_uppercase())
        .collect();
    let held_note = |gene: &str, dip: &str| {
        format!(
            "  NOTE: PyPGx called {gene} {dip}, but its phenotype was held pending defining-site variant evidence; no guidance rests on this PyPGx call."
        )
    };
    for c in calls {
        if held_back.contains(&c.gene)
            || c.undocumented
            || noted_held.contains(&c.gene.to_ascii_uppercase())
        {
            continue;
        }
        // Handle a PyPGx evidence hold before the complete-call early exit so
        // every held gene (beside complete matching, complete differing,
        // incomplete, or no-call PharmCAT rows) emits one neutral NOTE and
        // never a drug-action WARNING or conflict line.
        if let Some(p) = crate::tables::pypgx_call(pypgx, &c.gene)
            && pypgx_called(&c.gene, &p.diplotype)
            && pypgx_evidence_held(&p.phenotype)
        {
            if c.phenotype == crate::report::CYP2C19_REVIEW {
                lines.push(
                    "  NOTE: The PyPGx CYP2C19 call was excluded from guidance pending confirmation."
                        .to_owned(),
                );
            } else {
                lines.push(held_note(&c.gene, &p.diplotype));
            }
            noted_held.insert(c.gene.to_ascii_uppercase());
            continue;
        }
        // An incomplete call rests on positions PharmCAT never read and gets
        // no drug guidance. pypgx's call is a second look, but it reads the
        // variants-only VCF, where those positions are missing too.
        if c.called && !c.ambiguous() && c.status() != Status::Incomplete {
            if let Some(r) = conflicts.get(&c.gene) {
                lines.push(conflict_line(r, guidance, related));
            }
            continue;
        }
        let Some(p) = crate::tables::pypgx_call(pypgx, &c.gene) else {
            continue;
        };
        if c.phenotype == crate::report::CYP2C19_REVIEW {
            if pypgx_called(&c.gene, &p.diplotype) && !is_normal(&p.phenotype) {
                lines.push(
                    "  NOTE: The PyPGx CYP2C19 call was excluded from guidance pending confirmation."
                        .to_owned(),
                );
            }
            continue;
        }
        if p.phenotype == crate::report::CYP2C19_REVIEW {
            continue;
        }
        if !pypgx_called(&c.gene, &p.diplotype) {
            continue;
        }
        let what = if c.status() == Status::Incomplete {
            format!(
                "a call that rests on positions it never read ({})",
                c.unread.join(", ")
            )
        } else if c.called {
            format!("no single result ({} possible diplotypes)", c.labels.len())
        } else {
            "no result".to_owned()
        };
        let (dip, phen) = (&p.diplotype, p.phenotype.as_str());
        if is_normal(phen) {
            // pypgx gives the default allele where the VCF has no record, so
            // a normal call cannot settle positions PharmCAT never read.
            let phen = mark_legacy(&c.gene, phen.to_owned());
            lines.push(format!(
                "  NOTE: PharmCAT has {what} for {}; pypgx (step 32) called {dip} ({phen}), {PYPGX_NORMAL_UNCONFIRMED}",
                c.gene
            ));
            continue;
        }
        let phen = warned_phenotype(&c.gene, phen);
        lines.push(format!(
            "  WARNING: PharmCAT has {what} for {gene}, but pypgx (step 32) called {dip} ({phen}). The medications above do not cover {gene}.",
            gene = c.gene
        ));
        // Every drug PharmCAT links to the gene, not only the ones whose
        // guidance happened to match another gene of this sample.
        let names = gene_drugs(&c.gene, guidance, related);
        if !names.is_empty() {
            lines.push(format!(
                "    Drugs affected by {}: {}",
                c.gene,
                names.join(", ")
            ));
        }
        lines.push("    Review them with the pypgx call and docs/32-pypgx.md.".to_owned());
    }
    // Emit one neutral NOTE for held PyPGx genes absent from PharmCAT's calls,
    // deduplicated against genes already handled above.
    let mut unmatched: Vec<&str> = pypgx.keys().map(String::as_str).collect();
    unmatched.sort_unstable();
    for gene in unmatched {
        let key = gene.to_ascii_uppercase();
        if noted_held.contains(&key) || held_back.iter().any(|h| h.eq_ignore_ascii_case(gene)) {
            continue;
        }
        if let Some(p) = crate::tables::pypgx_call(pypgx, gene)
            && pypgx_called(gene, &p.diplotype)
            && pypgx_evidence_held(&p.phenotype)
        {
            lines.push(held_note(gene, &p.diplotype));
            noted_held.insert(key);
        }
    }
    lines
}

// --- outside calls (step 36) ---------------------------------------------

/// What step 36's consensus table says of one gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Step36<'a> {
    /// No row names the gene.
    NoRow,
    /// Its rows pass this one result on to PharmCAT.
    Passed(&'a str),
    /// Its rows hold this one result back.
    Withheld(&'a str),
    /// Its rows disagree (in the result, in whether it is passed on, in
    /// the reason or in the evidence), or one of them is damaged. No row
    /// of them stands.
    Conflict,
}

/// A gene's name as the rows of step 36's table are grouped by it: without
/// regard to case, and an HLA gene of the table (`HLA-A`, `HLA-B`) with or
/// without its `HLA-` prefix, so `hla-b` and `B` are rows of HLA-B.
/// [`crate::tables::parse_consensus`] has cut the spaces and the quotes
/// around the name.
///
/// The prefix is read only on those genes. Any other name is itself:
/// `HLA-CYP2D6` is no row of CYP2D6, and must not confirm its call.
fn step36_gene(name: &str) -> String {
    let name = name.to_ascii_uppercase();
    let locus = name.strip_prefix("HLA-").unwrap_or(&name);
    match og_steps::pgx_rules::HLA_GENES
        .iter()
        .find(|gene| gene.strip_prefix("HLA-") == Some(locus))
    {
        Some(gene) => (*gene).to_owned(),
        None => name,
    }
}

/// The rows of step 36's table that name `gene` (`step36_gene`).
pub fn step36_rows_of<'a>(
    rows: &'a [ConsensusRow],
    gene: &str,
) -> impl Iterator<Item = &'a ConsensusRow> + use<'a> {
    let gene = step36_gene(gene);
    rows.iter().filter(move |r| step36_gene(&r.gene) == gene)
}

/// The one verdict of step 36's table on `gene`. Step 36 writes one whole
/// row for a gene, so rows that differ, and a row that is cut short or
/// holds a value step 36 never writes ([`ConsensusRow::malformed`]), come
/// from a damaged or hand-edited table: none of them confirms a call or
/// says why one was held back, whatever their order. Rows differ when one
/// passes a result on and another holds it back, and when they give
/// another result, another reason or other evidence. A reader takes the
/// reason and the evidence of the first row, so they are one text.
pub fn step36_row<'a>(rows: &'a [ConsensusRow], gene: &str) -> Step36<'a> {
    let mut of_gene = step36_rows_of(rows, gene).peekable();
    let Some(first) = of_gene.peek().copied() else {
        return Step36::NoRow;
    };
    let text = |cell: &str| strip(cell, None).to_owned();
    if of_gene.any(|r| {
        r.malformed
            || r.passed != first.passed
            || !og_steps::pgx_rules::same_diplotype(&r.result, &first.result)
            || text(&r.reason) != text(&first.reason)
            || r.evidence.as_deref().map(text) != first.evidence.as_deref().map(text)
    }) {
        return Step36::Conflict;
    }
    if first.passed {
        Step36::Passed(&first.result)
    } else {
        Step36::Withheld(&first.result)
    }
}

/// What the phenotype column says of an outside call step 36 does not
/// confirm.
pub const OUTSIDE_UNCONFIRMED: &str = "outside call not confirmed by step 36";

/// What the phenotype column says of a call of a step 36 gene whose source
/// the report does not give.
pub const SOURCE_UNKNOWN: &str = "call not used: the report does not say where it came from";

/// Marks every call of a step 36 gene that nothing stands behind as not
/// called, and returns their indexes. Such a call must give no drug
/// guidance. PharmCAT's own call (`callSource` `MATCHER`) stands by itself.
/// An outside call stands only when the consensus passes on the same
/// diplotype: a gene whose rows disagree ([`Step36::Conflict`]) confirms
/// nothing, and with no row at all (an empty table, or none given) no
/// outside call of these genes stands. A call whose source the report does
/// not give (`NONE`, no `callSource`, or another value) never stands:
/// nothing shows that it is PharmCAT's own or the one step 36 passed on.
pub fn unconfirm_outside(calls: &mut [GeneCall], rows: &[ConsensusRow]) -> Vec<usize> {
    let mut stale = Vec::new();
    for (i, c) in calls.iter_mut().enumerate() {
        // Step 36's own comparison reads a tandem spelled copy by copy and
        // with a count as one call, so this one does too.
        let confirmed = match step36_row(rows, &c.gene) {
            Step36::Passed(p) => {
                matches_call(c, p)
                    || c.labels
                        .iter()
                        .any(|l| og_steps::pgx_rules::same_diplotype(l, p))
            }
            Step36::NoRow | Step36::Withheld(_) | Step36::Conflict => false,
        };
        if c.needs_step36() && !(c.outside && confirmed) {
            c.called = false;
            c.phenotype = if c.outside {
                OUTSIDE_UNCONFIRMED
            } else {
                SOURCE_UNKNOWN
            }
            .to_owned();
            stale.push(i);
        }
    }
    stale
}

/// `" Drugs affected by GENE: a, b."`, or nothing when there are none.
fn affected(gene: &str, names: &[String]) -> String {
    if names.is_empty() {
        String::new()
    } else {
        format!(" Drugs affected by {gene}: {}.", names.join(", "))
    }
}

/// The warning for each call [`unconfirm_outside`] withdrew. `rows` is the
/// consensus table that was read, or `None` when none was given or it could
/// not be read. The warning says what is known and no more: why the report
/// and the table differ is not known here.
pub fn stale_lines(
    stale: &[&GeneCall],
    guidance: &GuidanceMap,
    related: &Related,
    rows: Option<&[ConsensusRow]>,
) -> Vec<String> {
    let mut lines = Vec::new();
    for c in stale {
        let names = gene_drugs(&c.gene, guidance, related);
        let (gene, diplotype) = (&c.gene, &c.diplotype);
        let (what, recovery) = if !c.outside {
            (
                format!(
                    "the call {gene} {diplotype} and does not say where it came from (its callSource is not MATCHER or OUTSIDE), so the call is not used."
                ),
                "Rerun step 07, then this step.",
            )
        } else {
            match rows.map(|rows| step36_row(rows, gene)) {
                None => (
                    format!(
                        "the outside call {gene} {diplotype}, which cannot be verified: step 36's consensus table was not read."
                    ),
                    "Run step 36, then step 07, then this step.",
                ),
                Some(Step36::Conflict) => (
                    format!(
                        "the outside call {gene} {diplotype}, which cannot be verified: the consensus table's rows for the gene disagree."
                    ),
                    "Run step 36 again, then step 07, then this step.",
                ),
                Some(Step36::NoRow) => (
                    format!(
                        "the outside call {gene} {diplotype}, which the consensus does not pass on: its table has no row for the gene."
                    ),
                    "Rerun step 07, then this step.",
                ),
                Some(Step36::Withheld(now)) => (
                    format!(
                        "the outside call {gene} {diplotype}, which the consensus does not pass on: it holds the gene back ({now})."
                    ),
                    "Rerun step 07, then this step.",
                ),
                Some(Step36::Passed(now)) => (
                    format!(
                        "the outside call {gene} {diplotype}, which the consensus does not pass on: it passes on {now}."
                    ),
                    "Rerun step 07, then this step.",
                ),
            }
        };
        lines.push(format!("  WARNING: PharmCAT's report has {what}"));
        lines.push(format!(
            "           {recovery} No drug guidance is given for {gene} here.{}",
            affected(gene, &names)
        ));
    }
    lines
}

/// The genes step 36 passed to PharmCAT that PharmCAT's report has no
/// outside call for at all (an outside call with another diplotype is
/// [`unconfirm_outside`]'s case). PharmCAT ran without the call, so the gene
/// has no result here.
pub fn passed_not_in_report<'a>(rows: &'a [ConsensusRow], calls: &[GeneCall]) -> Vec<&'a str> {
    rows.iter()
        .filter(|r| {
            r.passed
                && !calls.iter().any(|c| {
                    c.gene == r.gene
                        && (c.outside
                            || (c.undocumented
                                && c.source == crate::report::CallSource::Conflicting))
                })
        })
        .map(|r| r.gene.as_str())
        .collect()
}

/// What other tools gave PharmCAT and what was held back.
pub fn consensus_lines(
    rows: &[ConsensusRow],
    calls: &[GeneCall],
    guidance: &GuidanceMap,
    related: &Related,
) -> Vec<String> {
    let mut lines = Vec::new();
    for r in rows {
        let (gene, result) = (&r.gene, &r.result);
        if r.passed {
            let seen = if calls
                .iter()
                .any(|c| c.gene == *gene && c.outside && c.called)
            {
                "PharmCAT reports it as an outside call"
            } else if calls
                .iter()
                .any(|c| c.gene == *gene && c.outside && c.undocumented)
            {
                "PharmCAT reports it as an outside call, but this result is withheld due to undocumented variation"
            } else if calls.iter().any(|c| {
                c.gene == *gene
                    && c.undocumented
                    && c.source == crate::report::CallSource::Conflicting
            }) {
                "PharmCAT's report has conflicting call-source entries for this gene; the outside call could not be confirmed and the result is withheld"
            } else {
                "PharmCAT's report does not list it as an outside call: rerun step 07"
            };
            lines.push(format!(
                "  {gene:<8} {result:<24} passed to PharmCAT from {}; {seen}.",
                r.reason
            ));
            lines.push(format!(
                "           {}",
                r.evidence.as_deref().unwrap_or("")
            ));
            if passed_not_in_report(std::slice::from_ref(r), calls).contains(&gene.as_str()) {
                // One line: only WARNING lines reach the summary and reports.
                let names = gene_drugs(gene, guidance, related);
                let has_call = calls.iter().any(|c| c.gene == *gene && c.called);
                if has_call {
                    lines.push(format!(
                        "  WARNING: Step 36 passed {gene} {result} to PharmCAT, but PharmCAT's report has no outside call for {gene}: it ran without it (showing PharmCAT's own call instead). Rerun step 07, then this step.{}",
                        affected(gene, &names)
                    ));
                } else {
                    lines.push(format!(
                        "  WARNING: Step 36 passed {gene} {result} to PharmCAT, but PharmCAT's report has no outside call for {gene}: it ran without it. Rerun step 07, then this step. No drug guidance is given for {gene} here.{}",
                        affected(gene, &names)
                    ));
                }
            } else if calls.iter().any(|c| {
                c.gene == *gene
                    && c.undocumented
                    && c.source == crate::report::CallSource::Conflicting
            }) {
                let names = gene_drugs(gene, guidance, related);
                lines.push(format!(
                    "  WARNING: Step 36 passed {gene} {result} to PharmCAT, but PharmCAT's report has conflicting call-source entries for {gene}, so the outside call could not be confirmed and the result is withheld. Confirm with clinical testing. No drug guidance is given for {gene} here.{}",
                    affected(gene, &names)
                ));
            }
            continue;
        }
        lines.push(format!(
            "  {gene:<8} {result:<24} not passed to PharmCAT: {}.",
            r.reason
        ));
        if let Some(ev) = r.evidence.as_deref().filter(|e| *e != "-") {
            lines.push(format!("           {ev}"));
        }
        if result == "indeterminate" {
            let names = gene_drugs(gene, guidance, related);
            lines.push(format!(
                "           No drug guidance is given for {gene} here.{}",
                affected(gene, &names)
            ));
        }
    }
    lines
}

// --- phenoconversion -----------------------------------------------------

/// The genes a medication list is checked for, with the inhibitor table:
/// the FDA's inhibitors of each, and for CYP2D6 the factor CPIC's opioid
/// guideline multiplies the activity score by (0 strong, 0.5 moderate).
pub const PHENOCONVERSION_GENES: [&str; 5] = ["CYP2D6", "CYP2C19", "CYP2C9", "CYP3A4", "CYP3A5"];

/// What the phenotypes table writes for a gene the list leaves alone.
pub const NO_CONVERSION: &str = "-";

/// CPIC's wording of its CYP2D6 rule for a strength.
fn cpic_cyp2d6_rule(strength: &str) -> Option<&'static str> {
    match strength {
        "strong" => Some(
            "for patients on strong CYP2D6 inhibitors, the CYP2D6 activity score is adjusted to 0 and the predicted phenotype is a poor metabolizer.",
        ),
        "moderate" => Some(
            "for patients who are on moderate CYP2D6 inhibitors, the activity score is multiplied by 0.5 and then converted to the predicted phenotype.",
        ),
        _ => None,
    }
}

/// CPIC's CYP2D6 phenotypes, lowest activity first.
const CYP2D6_BANDS: [&str; 4] = [
    "Poor Metabolizer",
    "Intermediate Metabolizer",
    "Normal Metabolizer",
    "Ultrarapid Metabolizer",
];

/// CPIC's CYP2D6 phenotype for an activity score.
pub fn cyp2d6_band(score: f64) -> &'static str {
    if score == 0.0 {
        "Poor Metabolizer"
    } else if score < 1.25 {
        "Intermediate Metabolizer"
    } else if score <= 2.25 {
        "Normal Metabolizer"
    } else {
        "Ultrarapid Metabolizer"
    }
}

/// The scope line of a medication screen whose table lists strong CYP3A
/// inhibitors only, as the shipped one does.
pub const CYP3A_MODERATE_NOT_CHECKED: &str = "  Moderate CYP3A inhibitors (such as fluconazole, diltiazem, verapamil and erythromycin) are not in the table: CYP3A4 and CYP3A5 were checked for strong inhibitors only.";

/// What the screen checked CYP3A4 and CYP3A5 for, by the strengths of their
/// rows in the table that was read (`--inhibitors` can name another one).
fn cyp3a_scope(inhibitors: &Inhibitors) -> String {
    let strengths: BTreeSet<String> = inhibitors
        .iter()
        .filter(|((_, gene), _)| gene.starts_with("CYP3A"))
        .map(|(_, i)| lower(&i.strength))
        .collect();
    let strengths: Vec<&str> = strengths.iter().map(String::as_str).collect();
    match strengths[..] {
        ["strong"] => CYP3A_MODERATE_NOT_CHECKED.to_owned(),
        [] => {
            "  The table lists no CYP3A inhibitor: CYP3A4 and CYP3A5 were not checked.".to_owned()
        }
        _ => format!(
            "  CYP3A4 and CYP3A5 were checked only for the CYP3A inhibitors in the table ({}). Another drug can still inhibit them.",
            strengths.join(", ")
        ),
    }
}

/// The Phenoconverted_phenotype column of each gene the list touches, and
/// the section's lines.
pub struct Phenoconversion {
    pub column: HashMap<&'static str, String>,
    pub lines: Vec<String>,
}

/// The drugs whose CYP3A rows in `assets/pgx_inhibitors.tsv` hold the
/// FDA class of a boosted regimen (`lopinavir and ritonavir`), not of the
/// drug alone: elvitegravir alone, for one, is a weak CYP3A inhibitor.
pub const BOOSTED_PARTNERS: [&str; 6] = [
    "elvitegravir",
    "indinavir",
    "lopinavir",
    "paritaprevir",
    "saquinavir",
    "tipranavir",
];

/// Said after a boosted partner's CYP3A strength.
pub const BOOSTED: &str = "when boosted with ritonavir or cobicistat";

/// What a guideline says about a drug of `gene` that also inhibits `gene`.
enum OwnInhibition {
    /// Its guidance already allows for its own inhibition (the source).
    Allowed(&'static str),
    /// The guideline gives no dosing recommendation on this gene (why).
    NoRecommendation(&'static str),
    /// Nothing here says whether its guidance allows for it.
    NotStated,
}

/// The drug-specific word on an inhibitor that is a drug of its own gene.
/// Only what a guideline states: paroxetine's CYP2D6 recommendations allow
/// for its own CYP2D6 inhibition, and fluoxetine has no CYP2D6-based dosing
/// recommendation (CPIC SSRI guideline, Bousman et al. 2023).
fn own_inhibition(drug: &str, gene: &str) -> OwnInhibition {
    match (lower(drug).as_str(), gene) {
        ("paroxetine", "CYP2D6") => OwnInhibition::Allowed(
            "CPIC's SSRI guideline allows for paroxetine's own CYP2D6 inhibition",
        ),
        ("fluoxetine", "CYP2D6") => OwnInhibition::NoRecommendation(
            "CPIC's SSRI guideline gives no CYP2D6-based dosing recommendation for fluoxetine",
        ),
        _ => OwnInhibition::NotStated,
    }
}

/// One sentence for each drug in `own` (drugs of `gene` that are also
/// inhibitors of it on the list, `hits`): the converted phenotype is for
/// the other drugs taken with the inhibitors, not for the inhibitor itself.
/// Another inhibitor on the list stays named, as its effect is not part of
/// the drug's own guidance.
fn own_inhibitor_notes(gene: &str, own: &[String], hits: &[&str]) -> Vec<String> {
    own.iter()
        .map(|d| {
            let others: Vec<&str> = hits
                .iter()
                .copied()
                .filter(|h| !h.eq_ignore_ascii_case(d))
                .collect();
            let also = if others.is_empty() {
                String::new()
            } else {
                format!(
                    ", taking {} (also on the list, also a {gene} inhibitor) into account",
                    others.join(", ")
                )
            };
            match own_inhibition(d, gene) {
                OwnInhibition::Allowed(source) if others.is_empty() => format!(
                    "Not for {d} itself: {source}, so read its guidance with the genotype phenotype."
                ),
                OwnInhibition::Allowed(source) => format!(
                    "Not for {d} itself: {source}, but not for the other inhibitors; read its guidance with your clinician{also}."
                ),
                OwnInhibition::NoRecommendation(why) => format!(
                    "Not for {d} itself: {why}, so neither phenotype sets its dose."
                ),
                OwnInhibition::NotStated => format!(
                    "Not for {d} itself: whether its {gene} guidance already allows for its own {gene} inhibition is not stated here; read it with your clinician{also}."
                ),
            }
        })
        .collect()
}

/// Phenoconversion by an opt-in medication list. Every drug of a line
/// counts, so a combination product converts by each of its drugs; a line
/// none of whose drugs is in the inhibitor table is listed as not checked. The genotype phenotype is
/// never changed: the converted one sits beside it. With several inhibitors
/// of one gene the strongest counts (CPIC gives no rule for combining them).
///
/// # Errors
///
/// A CYP2D6 row whose strength CPIC has no rule for: `KeyError`, as Python
/// raised, which the report quotes.
pub fn phenoconversion(
    calls: &[GeneCall],
    meds: &[Medication],
    inhibitors: &Inhibitors,
    guidance: &GuidanceMap,
    related: &Related,
) -> Result<Phenoconversion, PyErr> {
    let mut column = HashMap::new();
    let mut lines = Vec::new();
    let mut unknown: Vec<&str> = Vec::new();
    let mut names: Vec<&str> = Vec::new();
    for m in meds {
        // A line is unchecked only when none of its drugs is in the table.
        let known = m
            .names
            .iter()
            .any(|n| inhibitors.keys().any(|(d, _)| d == n));
        if !known && !unknown.contains(&m.text.as_str()) {
            unknown.push(&m.text);
        }
        for n in &m.names {
            if !names.contains(&n.as_str()) {
                names.push(n);
            }
        }
    }
    for gene in PHENOCONVERSION_GENES {
        let hits: Vec<(&str, &str, Option<f64>)> = names
            .iter()
            .filter_map(|n| {
                inhibitors
                    .get(&((*n).to_owned(), gene.to_owned()))
                    .map(|i| (*n, i.strength.as_str(), i.factor))
            })
            .collect();
        if hits.is_empty() {
            continue;
        }
        // The FDA classes CYP3A inhibitors by the pathway (CYP3A4 and
        // CYP3A5 together), not by isozyme.
        let on = hits
            .iter()
            .map(|(n, st, _)| {
                if !gene.starts_with("CYP3A") {
                    format!("{n} ({st} {gene} inhibitor)")
                } else if BOOSTED_PARTNERS.contains(n) {
                    format!("{n} ({st} CYP3A inhibitor {BOOSTED}, FDA class)")
                } else {
                    format!("{n} ({st} CYP3A inhibitor, FDA class)")
                }
            })
            .collect::<Vec<_>>()
            .join(", ");
        let c = calls.iter().find(|c| c.gene == gene);
        let status = c.map(GeneCall::status);
        let Some(c) = c.filter(|_| matches!(status, Some(Status::Normal | Status::NonNormal)))
        else {
            let why = match status {
                None => "the report has no result for the gene".to_owned(),
                Some(s) => format!("the gene is {s} here"),
            };
            column.insert(gene, format!("not converted: {why}"));
            lines.push(format!(
                "  {gene} -- on {on}: not converted, {why}, so there is no genotype phenotype to convert."
            ));
            continue;
        };
        let drugs = gene_drugs(gene, guidance, related);
        // An inhibitor on the list that is also a drug of the gene
        // (paroxetine for CYP2D6) is not among the drugs the converted
        // phenotype is for. What its own guidance says is in the warning.
        let (own, drugs): (Vec<String>, Vec<String>) = drugs
            .into_iter()
            .partition(|d| hits.iter().any(|h| h.0.eq_ignore_ascii_case(d)));
        let hit_names: Vec<&str> = hits.iter().map(|h| h.0).collect();
        let own_notes = own_inhibitor_notes(gene, &own, &hit_names);
        let with_own = |line: String| {
            if own_notes.is_empty() {
                line
            } else {
                format!("{line} {}", own_notes.join(" "))
            }
        };
        if gene == "CYP2D6" {
            // CYP2D6 rows always carry a factor (read_inhibitors checks it).
            let factor = hits
                .iter()
                .filter_map(|h| h.2)
                .fold(f64::INFINITY, f64::min);
            let strongest: Vec<&str> = hits
                .iter()
                .filter(|h| h.2 == Some(factor))
                .map(|h| h.0)
                .collect();
            let strength = hits
                .iter()
                .find(|h| h.2 == Some(factor))
                .map_or("", |h| h.1);
            let scores: Vec<Option<Score>> = c.scores.clone();
            let all: Option<Vec<Score>> = scores.iter().copied().collect();
            // Every phenotype a score can convert to: one, or for a lower
            // bound each band from the bound's up to ultrarapid.
            let bands = |all: &[Score]| {
                let mut out: Vec<&'static str> = Vec::new();
                for s in all {
                    let low = cyp2d6_band(s.value * factor);
                    let from = CYP2D6_BANDS.iter().position(|b| *b == low).unwrap_or(0);
                    let to = if s.at_least {
                        CYP2D6_BANDS.len()
                    } else {
                        from + 1
                    };
                    for b in &CYP2D6_BANDS[from..to] {
                        if !out.contains(b) {
                            out.push(b);
                        }
                    }
                }
                out.sort_by_key(|b| CYP2D6_BANDS.iter().position(|x| x == b));
                out
            };
            let shown = |s: &Score, x: f64| {
                if s.at_least {
                    format!("at least {}", general(x, 6))
                } else {
                    general(x, 6)
                }
            };
            let (converted, how) = if factor == 0.0 {
                (
                    "Poor Metabolizer",
                    "activity score adjusted to 0".to_owned(),
                )
            } else if let Some(all) = all.clone().filter(|a| !a.is_empty() && bands(a).len() == 1) {
                let mut parts: Vec<String> = Vec::new();
                for s in &all {
                    let p = format!(
                        "{} x {} = {}",
                        shown(s, s.value),
                        general(factor, 6),
                        shown(s, s.value * factor)
                    );
                    if !parts.contains(&p) {
                        parts.push(p);
                    }
                }
                (
                    bands(&all)[0],
                    format!("activity score {}", parts.join(", ")),
                )
            } else {
                let why = match &all {
                    None => "the report gives no activity score".to_owned(),
                    Some(a) if a.is_empty() => "the report gives no activity score".to_owned(),
                    Some(a) if a.iter().any(|s| s.at_least) => {
                        let mut bounds: Vec<String> = Vec::new();
                        for s in a {
                            let b = shown(s, s.value);
                            if !bounds.contains(&b) {
                                bounds.push(b);
                            }
                        }
                        format!(
                            "the report gives only a lower bound for the activity score ({}), and multiplied by {} it allows {}",
                            bounds.join(", "),
                            general(factor, 6),
                            bands(a).join(" or ")
                        )
                    }
                    Some(_) => "the possible diplotypes convert to different phenotypes".to_owned(),
                };
                column.insert(gene, format!("not converted: {why}"));
                lines.push(format!("  {gene} -- on {on}: not converted, {why}."));
                continue;
            };
            let label = format!("{converted} (phenoconverted by {})", strongest.join(", "));
            lines.push(with_own(format!(
                "  WARNING: CYP2D6 genotype phenotype {}; phenoconverted phenotype {label}, {how}.",
                c.shown()
            )));
            column.insert(gene, label);
            let rule = cpic_cyp2d6_rule(strength)
                .ok_or_else(|| PyErr::new("KeyError", crate::pyio::repr(strength)))?;
            lines.push(format!("    CPIC: {rule}"));
        } else {
            let why = if gene == "CYP2C19" {
                "CPIC has no CYP2C19 activity score".to_owned()
            } else {
                format!("CPIC gives no rule that converts the {gene} phenotype")
            };
            let inhibiting = hits.iter().map(|h| h.0).collect::<Vec<_>>().join(", ");
            let verb = if hits.len() > 1 {
                "inhibit"
            } else {
                "inhibits"
            };
            column.insert(
                gene,
                format!("not computed: {inhibiting} {verb} {gene}; {why}"),
            );
            let mut first = why.chars();
            let why_cap: String = first
                .next()
                .map(|f| f.to_uppercase().chain(first).collect())
                .unwrap_or_default();
            lines.push(with_own(format!(
                "  WARNING: {gene} genotype phenotype {}; on {on}. {why_cap}, so no converted phenotype is computed.",
                c.shown()
            )));
            // A poor metabolizer (CYP3A5 *3/*3, the usual genotype) already
            // has no or little activity for an inhibitor to lower.
            if !lower(&c.phenotype).contains("poor metabolizer") {
                lines.push(format!(
                    "    The inhibitor can lower {gene} activity below what the genotype predicts."
                ));
            }
        }
        if !drugs.is_empty() {
            lines.push(format!(
                "    Drugs affected by {gene}: {}.",
                drugs.join(", ")
            ));
        }
    }
    // The shipped table holds strong CYP3A inhibitors only (the FDA gives
    // no separate CYP3A5 strength): say what was checked, so silence on
    // CYP3A4 and CYP3A5 for a drug such as fluconazole is not read as no
    // effect.
    if !names.is_empty() {
        lines.push(cyp3a_scope(inhibitors));
    }
    if !unknown.is_empty() {
        lines.push(format!(
            "  Not in the inhibitor table: {}.",
            unknown.join(", ")
        ));
        lines.push("  These were not checked. A drug missing from the table (a brand name, a weak inhibitor, a moderate CYP3A inhibitor)".to_owned());
        lines.push(format!(
            "  can still change the activity of {}.",
            PHENOCONVERSION_GENES.join(", ")
        ));
    }
    Ok(Phenoconversion { column, lines })
}

// --- disease-variant contraindications -----------------------------------

/// One part of CLNSIG (split at `|`, `/` and `,`) is Pathogenic or
/// Likely_pathogenic. `Conflicting_classifications_of_pathogenicity` and
/// `risk_factor` alone do not count.
pub fn is_plp(clnsig: Option<&str>) -> bool {
    clnsig.unwrap_or("").split(['|', '/', ',']).any(|p| {
        matches!(
            lower(strip(p, Some(" _"))).as_str(),
            "pathogenic" | "likely_pathogenic"
        )
    })
}

/// The gene symbols of ClinVar's GENEINFO (`POLG:5428|FOO:1`).
pub fn hit_genes(geneinfo: Option<&str>) -> BTreeSet<String> {
    geneinfo
        .unwrap_or("")
        .split('|')
        .map(|g| strip(g.split(':').next().unwrap_or(""), None))
        .filter(|g| !g.is_empty())
        .map(str::to_owned)
        .collect()
}

/// The same called alternate allele occupies both diploid copies. Step 06
/// masks the other alternate as missing when it splits a multiallelic call.
/// A single row with a missing or different copy cannot establish two copies
/// of the pathogenic allele in that row.
fn both_copies(genotype: &str) -> bool {
    let gt = genotype.trim();
    // The ClinVar hits writer uses hom for a complete diploid ALT/ALT call.
    if gt == "hom" {
        return true;
    }
    let gt = gt.strip_prefix(['/', '|']).unwrap_or(gt);
    let mut alleles = gt.split(['/', '|']);
    let Some(first) = alleles.next().and_then(|copy| copy.parse::<usize>().ok()) else {
        return false;
    };
    first > 0
        && alleles.next().and_then(|copy| copy.parse::<usize>().ok()) == Some(first)
        && alleles.next().is_none()
}

/// The lines for each pathogenic or likely pathogenic hit in a gene of the
/// table. Each associated drug gets a `WARNING:` when the row's genotype
/// rule is met, or a `NOTE:` when the hit leaves the disease unresolved.
/// A recessive gene warns when a genotype shows both copies changed or
/// when it holds two distinct variants; their phase is not known here, so
/// two variants on one copy still warn. An X-linked row warns on a hemizygous
/// or homozygous call, or on two distinct variants in the gene, phase not
/// known; there a combined allele and the parts step 06 marks as its own
/// (`PGP_PART_OF`) count once. A drug whose names hold a name of
/// the medication list is marked as on it. The note paraphrases the linked
/// drug label. Only `WARNING:` lines reach the summary.
pub fn contraindication_lines(
    hits: &[ClinvarHit],
    table: &[Contraindication],
    med_names: &HashSet<String>,
) -> Vec<String> {
    let plp: Vec<(&ClinvarHit, BTreeSet<String>)> = hits
        .iter()
        .filter(|h| is_plp(h.clnsig.as_deref()))
        .map(|h| (h, hit_genes(h.geneinfo.as_deref())))
        .collect();
    // The distinct alleles of each gene, for the two-variant rules: a part
    // of a combined record that is itself a hit of the gene is not counted
    // again.
    let alleles = |gene: &str| -> usize {
        let keys: HashSet<String> = plp
            .iter()
            .filter(|(_, genes)| genes.contains(gene))
            .map(|(h, _)| format!("{}:{}:{}:{}", h.chrom, h.pos, h.ref_, h.alt))
            .collect();
        plp.iter()
            .filter(|(h, genes)| {
                genes.contains(gene)
                    && !h
                        .part_of
                        .as_deref()
                        .is_some_and(|of| of.split('|').any(|k| keys.contains(k)))
            })
            .map(|(h, _)| {
                (
                    h.chrom.as_str(),
                    h.pos.as_str(),
                    h.ref_.as_str(),
                    h.alt.as_str(),
                )
            })
            .collect::<HashSet<_>>()
            .len()
    };
    let mut lines = Vec::new();
    for (h, genes) in &plp {
        for gene in genes {
            let where_ = format!("{gene} {}:{} {}>{}", h.chrom, h.pos, h.ref_, h.alt);
            for r in table.iter().filter(|r| &r.gene == gene) {
                let on_list = r
                    .names
                    .split(',')
                    .filter(|n| !strip(n, None).is_empty())
                    .any(|n| med_names.contains(&norm_drug(n)));
                let on = if on_list {
                    "; ON THE MEDICATION LIST"
                } else {
                    ""
                };
                let head = format!(
                    "{} -- {where_}, genotype {}, ClinVar {}",
                    r.drug,
                    h.genotype,
                    h.clnsig.as_deref().unwrap_or("None")
                );
                match r.report_if {
                    ReportIf::Any => lines.push(format!("  WARNING: {head}{on}.")),
                    ReportIf::HemiOrHomozygous => {
                        let gt = h.genotype.trim();
                        let gt = gt.strip_prefix(['/', '|']).unwrap_or(gt);
                        let m = alleles(gene);
                        if gt.parse::<usize>().is_ok_and(|alt| alt > 0) || both_copies(gt) {
                            lines.push(format!("  WARNING: {head}{on}."));
                        } else if m >= 2 {
                            lines.push(format!(
                                "  WARNING: {head}, {m} variants in {gene} (phase not known){on}."
                            ));
                            lines.push(format!(
                                "    {m} pathogenic variants in {gene} (X-linked recessive): possible HGPRT deficiency if they sit on different X copies, and genotype alone cannot settle it even if they share one because a heterozygous female can have symptoms through skewed X inactivation. Phase and X inactivation are not known here; confirm with a clinician before acting on it."
                            ));
                        } else {
                            lines.push(format!("  NOTE: {head}{on}."));
                            lines.push(format!(
                                "    A pathogenic variant in {gene} was identified. The genotype alone leaves the clinical diagnosis of HGPRT deficiency unresolved."
                            ));
                        }
                    }
                    ReportIf::Biallelic if both_copies(&h.genotype) => {
                        lines.push(format!(
                            "  WARNING: {head}, both copies changed in this recessive gene{on}."
                        ));
                    }
                    // A combined record and its PGP_PART_OF parts are one
                    // event, as for the X-linked rule above.
                    ReportIf::Biallelic if alleles(gene) >= 2 => lines.push(format!(
                        "  WARNING: {head}, {} variants in {gene}, a recessive gene (phase not known){on}.",
                        alleles(gene)
                    )),
                    ReportIf::Biallelic => {
                        lines.push(format!("  NOTE: {head}{on}."));
                        if h.genotype.split(['/', '|']).any(|a| a.trim() == ".") ||
                            !h.genotype.split(['/', '|']).any(|a| a.trim() == "0")
                        {
                            lines.push(format!(
                                "    One pathogenic variant in {gene}. The evidence for a second pathogenic copy is unresolved."
                            ));
                        } else {
                            lines.push(format!(
                                "    One variant in {gene}, a recessive gene: a carrier, not a patient, unless a second variant was missed."
                            ));
                        }
                    }
                }
                lines.push(format!(
                    "    {} (provisional CPIC level {}: no CPIC guideline covers this pair)",
                    r.note, r.cpic_level
                ));
                let source = if r.label_source == "-" {
                    &r.pair_source
                } else {
                    &r.label_source
                };
                lines.push(format!("    {source}"));
            }
        }
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Rows of one gene that disagree confirm nothing, in either order,
    /// also when one of them names the gene with a space after it.
    #[test]
    fn rows_of_a_gene_spelled_with_spaces_disagree_in_either_order() {
        let head = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
        let passed = "CYP2D6\t*4/*4\tyes\tagree\tpypgx, Cyrius\n";
        for spelled in ["CYP2D6 ", " CYP2D6", "CYP2D6\u{a0}", "CYP2D6"] {
            let withheld = format!("{spelled}\tindeterminate\tno\tdisagree\tpypgx, Cyrius\n");
            for table in [
                format!("{head}{passed}{withheld}"),
                format!("{head}{withheld}{passed}"),
            ] {
                let rows = crate::tables::parse_consensus(&table).unwrap();
                assert!(
                    matches!(step36_row(&rows, "CYP2D6"), Step36::Conflict),
                    "{table:?}"
                );
            }
            // The control: the row alone is the gene's one verdict.
            let rows = crate::tables::parse_consensus(&format!("{head}{withheld}")).unwrap();
            assert!(
                matches!(step36_row(&rows, "CYP2D6"), Step36::Withheld(_)),
                "{spelled:?}"
            );
        }
        let rows = crate::tables::parse_consensus(&format!("{head}{passed}")).unwrap();
        assert!(matches!(
            step36_row(&rows, "CYP2D6"),
            Step36::Passed("*4/*4")
        ));
    }

    #[test]
    fn single_position_alleles_match_pypgx() {
        assert_eq!(
            norm_diplotype("rs9923231 reference (C)/rs9923231 variant (T)"),
            norm_diplotype("Reference/rs9923231")
        );
        assert_ne!(
            norm_diplotype("rs12979860 variant (T)/rs12979860 variant (T)"),
            norm_diplotype("Reference/rs12979860")
        );
        assert_eq!(norm_diplotype("*2/*1"), norm_diplotype("*1/*2"));
        assert_eq!(norm_allele(" reference "), "Reference");
        assert_eq!(norm_allele("rs1 variant (TN)"), "rs1 variant (TN)");
    }

    fn call(gene: &str, diplotype: &str) -> GeneCall {
        GeneCall {
            gene: gene.to_owned(),
            outside: false,
            source: crate::report::CallSource::Matcher,
            diplotype: diplotype.to_owned(),
            phenotype: "Intermediate Metabolizer".to_owned(),
            called: true,
            labels: Vec::new(),
            phenotypes: vec!["Intermediate Metabolizer".to_owned()],
            note: None,
            scores: Vec::new(),
            unread: Vec::new(),
            undocumented: false,
            undocumented_sites: Vec::new(),
        }
    }

    #[test]
    fn pypgx_nat2_star_12_is_pharmcats_star_1() {
        let matched = |gene: &str, pharmcat: &str, pypgx: &str| {
            let p = HashMap::from([(
                gene.to_owned(),
                PypgxCall {
                    diplotype: pypgx.to_owned(),
                    phenotype: String::new(),
                    cnv: String::new(),
                },
            )]);
            let rows = compare(&[call(gene, pharmcat)], &p);
            assert_eq!(rows.len(), 1, "{rows:?}");
            assert_eq!(rows[0].pypgx, pypgx, "the report shows pypgx's own names");
            rows[0].matched
        };
        assert_eq!(matched("NAT2", "*1/*4", "*4/*12"), "Yes");
        assert_eq!(matched("NAT2", "*1/*1", "*12/*12"), "Yes");
        assert_eq!(matched("NAT2", "*5/*6", "*4/*12"), "No");
        assert_eq!(matched("NAT2", "*1/*4", "*4/*4"), "No");
        assert_eq!(matched("CYP2C9", "*1/*1", "*12/*12"), "No");
        assert_eq!(matched("CYP2C9", "*1/*12", "*1/*12"), "Yes");
    }

    /// pypgx's rows of a gene differ: it has a result for the gene, and its
    /// summary does not say which. Beside a PharmCAT call the comparison is
    /// unresolved, not a gene that only PharmCAT called.
    #[test]
    fn pypgx_rows_that_differ_leave_the_comparison_unresolved() {
        let compared = |pypgx: &str| {
            let p = HashMap::from([(
                "CYP2C9".to_owned(),
                PypgxCall {
                    diplotype: pypgx.to_owned(),
                    phenotype: String::new(),
                    cnv: String::new(),
                },
            )]);
            let rows = compare(&[call("CYP2C9", "*1/*2")], &p);
            assert_eq!(rows.len(), 1, "{rows:?}");
            (rows[0].matched, rows[0].called_by)
        };
        assert_eq!(
            compared(crate::tables::PYPGX_ROWS_DIFFER),
            ("unresolved", "unresolved")
        );
        // The control: a gene pypgx did not call.
        assert_eq!(
            compared("Indeterminate"),
            ("PharmCAT only", "PharmCAT only")
        );
    }

    #[test]
    fn a_male_g6pd_call_matches_pharmcat_on_one_or_two_x() {
        let pc = |gene: &str, diplotype: &str| {
            GeneCall::single(
                gene.to_owned(),
                diplotype.to_owned(),
                "Normal".to_owned(),
                true,
            )
        };
        for pharmcat in ["B (reference)", "B (reference)/B (reference)"] {
            assert!(matches_call(&pc("G6PD", pharmcat), "B (reference)/MALE"));
            assert!(matches_call(&pc("G6PD", pharmcat), "MALE/B (reference)"));
        }
        // A different allele, or a PharmCAT call with two different alleles,
        // is still a conflict.
        assert!(!matches_call(
            &pc("G6PD", "B (reference)"),
            "A- 202A_376G/MALE"
        ));
        assert!(!matches_call(
            &pc("G6PD", "A- 202A_376G/B (reference)"),
            "B (reference)/MALE"
        ));
        // MALE means one X only for G6PD.
        assert!(!matches_call(&pc("CYP2D6", "*1/*1"), "*1/MALE"));
    }

    /// The comparison of PharmCAT's CYP2D6 call with pypgx's reads a tandem
    /// spelled copy by copy and with a count as one call, in either order
    /// of the two alleles. Another number of copies is another call, and
    /// the rule is CYP2D6's alone.
    #[test]
    fn a_cyp2d6_tandem_spelled_two_ways_is_one_call() {
        let pc = |gene: &str, diplotype: &str| {
            GeneCall::single(
                gene.to_owned(),
                diplotype.to_owned(),
                "Normal".to_owned(),
                true,
            )
        };
        for (pharmcat, pypgx, same) in [
            ("*1/*36+*36+*10", "*1/*36x2+*10", true),
            ("*36x2+*10/*1", "*1/*36+*36+*10", true),
            ("*1/*36+*36+*10", "*1/*36x3+*10", false),
            ("*1/*36+*10", "*1/*36x2+*10", false),
        ] {
            assert_eq!(
                matches_call(&pc("CYP2D6", pharmcat), pypgx),
                same,
                "{pharmcat} and {pypgx}"
            );
        }
        assert!(!matches_call(
            &pc("CYP2C19", "*1/*36+*36+*10"),
            "*1/*36x2+*10"
        ));
    }

    #[test]
    fn cpic_bands() {
        for (s, want) in [
            (0.0, "Poor Metabolizer"),
            (0.25, "Intermediate Metabolizer"),
            (1.0, "Intermediate Metabolizer"),
            (1.25, "Normal Metabolizer"),
            (2.25, "Normal Metabolizer"),
            (2.5, "Ultrarapid Metabolizer"),
        ] {
            assert_eq!(cyp2d6_band(s), want, "{s}");
        }
    }

    #[test]
    fn clinvar_classes_and_genes() {
        assert!(is_plp(Some("Pathogenic/Likely_pathogenic")));
        assert!(is_plp(Some("Likely_pathogenic|risk_factor")));
        assert!(is_plp(Some("_Pathogenic_")));
        assert!(!is_plp(Some(
            "Conflicting_classifications_of_pathogenicity"
        )));
        assert!(!is_plp(Some("risk_factor")));
        assert!(!is_plp(None));
        let g: Vec<String> = hit_genes(Some("POLG:5428| FOO:1|:3")).into_iter().collect();
        assert_eq!(g, ["FOO", "POLG"]);
    }

    #[test]
    fn genotypes_with_both_copies_changed() {
        for gt in ["1/1", "1|1", "/1|1", "2/2"] {
            assert!(both_copies(gt), "{gt}");
        }
        for gt in [
            "0/1", "1|0", "0/.", "./0", "0", "", ".", "./.", "1/2", "2|1", "1", "./1", "1/.",
            ".|1", "1/1/1",
        ] {
            assert!(!both_copies(gt), "{gt}");
        }
    }

    #[test]
    fn cyp2c19_core_evidence_cannot_be_overridden_by_a_legacy_normal_fallback() {
        let call = GeneCall::single(
            "CYP2C19".to_owned(),
            "Indeterminate".to_owned(),
            crate::report::CYP2C19_REVIEW.to_owned(),
            false,
        );
        let pypgx = HashMap::from([(
            "CYP2C19".to_owned(),
            PypgxCall {
                diplotype: "*38/*38".to_owned(),
                phenotype: "Normal Metabolizer".to_owned(),
                cnv: String::new(),
            },
        )]);
        let calls = [call];
        assert!(compare(&calls, &pypgx).is_empty());
        let warnings = pypgx_warnings(
            &calls,
            &pypgx,
            &GuidanceMap::default(),
            &Related::default(),
            &HashSet::new(),
        );
        assert!(warnings.is_empty());
    }

    #[test]
    fn a_label_step_32_already_marked_is_read_once() {
        // Step 32 writes the mark itself; the comparison and the warning
        // read the marked label as the same call.
        let calls = [GeneCall::single(
            "SLCO1B1".to_owned(),
            "Not called".to_owned(),
            String::new(),
            false,
        )];
        let pypgx = |phenotype: &str| {
            HashMap::from([(
                "SLCO1B1".to_owned(),
                PypgxCall {
                    diplotype: "*5/*41".to_owned(),
                    phenotype: phenotype.to_owned(),
                    cnv: String::new(),
                },
            )])
        };
        let marked = pypgx("Possible Decreased Function (legacy pypgx 0.26.0 label)");
        assert_eq!(
            compare(&calls, &marked)[0].pypgx_phenotype,
            "Possible Decreased Function (legacy pypgx 0.26.0 label)"
        );
        let warn = |p: &HashMap<String, PypgxCall>| {
            pypgx_warnings(
                &calls,
                p,
                &GuidanceMap::default(),
                &Related::default(),
                &HashSet::new(),
            )
            .join("\n")
        };
        let text = warn(&marked);
        assert!(
            text.contains("called *5/*41 (phenotype not shown: legacy pypgx 0.26.0 label"),
            "{text}"
        );
        assert!(!text.contains("Decreased"), "{text}");
        let text = warn(&pypgx("Normal Function (legacy pypgx 0.26.0 label)"));
        assert!(
            text.contains("NOTE: PharmCAT has no result for SLCO1B1; pypgx (step 32) called *5/*41 (Normal Function (legacy pypgx 0.26.0 label)), unconfirmed:"),
            "{text}"
        );
    }

    #[test]
    fn a_conflict_leaves_a_legacy_label_out_and_keeps_a_normal_one() {
        let conflict = |phenotype: &str| {
            let calls = [GeneCall::single(
                "SLCO1B1".to_owned(),
                "*1/*5".to_owned(),
                "Normal Function".to_owned(),
                true,
            )];
            let pypgx = HashMap::from([(
                "SLCO1B1".to_owned(),
                PypgxCall {
                    diplotype: "*5/*41".to_owned(),
                    phenotype: phenotype.to_owned(),
                    cnv: String::new(),
                },
            )]);
            pypgx_warnings(
                &calls,
                &pypgx,
                &GuidanceMap::default(),
                &Related::default(),
                &HashSet::new(),
            )
            .join("\n")
        };
        for label in [
            "Possible Decreased Function",
            "Possible Decreased Function (legacy pypgx 0.26.0 label)",
        ] {
            let text = conflict(label);
            assert!(
                text.contains("WARNING: PharmCAT and pypgx (step 32) disagree on SLCO1B1")
                    && text.contains(
                        "pypgx called *5/*41 (phenotype not shown: legacy pypgx 0.26.0 label"
                    ),
                "{text}"
            );
            assert!(!text.contains("Decreased"), "{text}");
        }
        let text = conflict("Normal Function");
        assert!(
            text.contains("NOTE: PharmCAT called SLCO1B1 *1/*5")
                && text.contains("both phenotypes are normal"),
            "{text}"
        );
    }

    #[test]
    fn a_legacy_gene_without_a_diplotype_gets_no_mark() {
        let calls = [GeneCall::single(
            "CYP2B6".to_owned(),
            "*1/*6".to_owned(),
            "Intermediate Metabolizer".to_owned(),
            true,
        )];
        let pypgx = HashMap::from([(
            "CYP2B6".to_owned(),
            PypgxCall {
                diplotype: "Indeterminate".to_owned(),
                phenotype: "Indeterminate".to_owned(),
                cnv: String::new(),
            },
        )]);
        assert_eq!(compare(&calls, &pypgx)[0].pypgx_phenotype, "Indeterminate");
    }

    #[test]
    fn legacy_pypgx_labels_are_marked_and_left_out_of_the_warning() {
        let calls = [GeneCall::single(
            "CYP2B6".to_owned(),
            "Not called".to_owned(),
            String::new(),
            false,
        )];
        let pypgx = |phenotype: &str| {
            HashMap::from([(
                "CYP2B6".to_owned(),
                PypgxCall {
                    diplotype: "*1/*22".to_owned(),
                    phenotype: phenotype.to_owned(),
                    cnv: String::new(),
                },
            )])
        };
        let rapid = pypgx("Rapid Metabolizer");
        let rows = compare(&calls, &rapid);
        assert_eq!(
            rows[0].pypgx_phenotype,
            "Rapid Metabolizer (legacy pypgx 0.26.0 label)"
        );
        let warn = |p: &HashMap<String, PypgxCall>| {
            pypgx_warnings(
                &calls,
                p,
                &GuidanceMap::default(),
                &Related::default(),
                &HashSet::new(),
            )
            .join("\n")
        };
        let text = warn(&rapid);
        assert!(text.contains("WARNING: PharmCAT has no result for CYP2B6, but pypgx (step 32) called *1/*22 (phenotype not shown: legacy pypgx 0.26.0 label"), "{text}");
        assert!(!text.contains("Rapid"), "{text}");
        let text = warn(&pypgx("Normal Metabolizer"));
        assert!(
            text.contains(
                "called *1/*22 (Normal Metabolizer (legacy pypgx 0.26.0 label)), unconfirmed:"
            ),
            "{text}"
        );
        // Other genes keep pypgx's label unmarked.
        let cyp2c9 = HashMap::from([(
            "CYP2C9".to_owned(),
            PypgxCall {
                diplotype: "*1/*3".to_owned(),
                phenotype: "Intermediate Metabolizer".to_owned(),
                cnv: String::new(),
            },
        )]);
        assert_eq!(
            compare(&[], &cyp2c9)[0].pypgx_phenotype,
            "Intermediate Metabolizer"
        );
    }

    #[test]
    fn compare_matches_when_pharmcat_has_multiple_same_phenotype_diplotypes() {
        let call = GeneCall {
            gene: "CYP2C19".to_owned(),
            outside: false,
            source: crate::report::CallSource::Matcher,
            diplotype: "*1/*2 (1 of 2 possible)".to_owned(),
            phenotype: "Intermediate Metabolizer".to_owned(),
            called: true,
            labels: vec!["*1/*2".to_owned(), "*1/*2A".to_owned()],
            phenotypes: vec!["Intermediate Metabolizer".to_owned()],
            note: None,
            scores: Vec::new(),
            unread: Vec::new(),
            undocumented: false,
            undocumented_sites: Vec::new(),
        };
        let mut pypgx = HashMap::new();
        pypgx.insert(
            "CYP2C19".to_owned(),
            PypgxCall {
                diplotype: "*1/*2".to_owned(),
                phenotype: "Intermediate Metabolizer".to_owned(),
                cnv: String::new(),
            },
        );
        let rows = compare(std::slice::from_ref(&call), &pypgx);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].matched, "Yes");
        assert_eq!(rows[0].called_by, "both");

        pypgx.get_mut("CYP2C19").unwrap().diplotype = "*1/*3".to_owned();
        let rows = compare(&[call], &pypgx);
        assert_eq!(rows[0].matched, "No");
    }

    /// Step 36 writes one row for a gene. Rows that differ are from a
    /// damaged or hand-edited table: none confirms the outside call,
    /// whichever comes first.
    #[test]
    fn rows_of_one_gene_that_disagree_confirm_no_outside_call() {
        let call = || GeneCall {
            outside: true,
            source: crate::report::CallSource::Outside,
            ..GeneCall::single(
                "CYP2D6".to_owned(),
                "*1/*4".to_owned(),
                "Intermediate Metabolizer".to_owned(),
                true,
            )
        };
        let row = |result: &str, passed: bool| ConsensusRow {
            gene: "CYP2D6".to_owned(),
            passed,
            result: result.to_owned(),
            reason: "test".to_owned(),
            evidence: None,
            malformed: false,
        };
        let passed = row("*1/*4", true);
        for (what, other) in [
            ("withheld", row("indeterminate", false)),
            ("another pair passed", row("*1/*5", true)),
            ("the same pair withheld", row("*1/*4", false)),
        ] {
            for rows in [
                vec![passed.clone(), other.clone()],
                vec![other.clone(), passed.clone()],
            ] {
                assert_eq!(step36_row(&rows, "CYP2D6"), Step36::Conflict, "{what}");
                let mut calls = vec![call()];
                assert_eq!(unconfirm_outside(&mut calls, &rows), [0], "{what}");
                assert!(!calls[0].called, "{what}");
            }
        }
        // The controls: one row, the same row twice, a tandem spelled two
        // ways, and rows of another gene beside it.
        let rows = vec![passed.clone(), passed.clone()];
        assert_eq!(step36_row(&rows, "CYP2D6"), Step36::Passed("*1/*4"));
        let mut calls = vec![call()];
        assert!(unconfirm_outside(&mut calls, &rows).is_empty());
        assert!(calls[0].called);
        let tandem = vec![row("*36+*36+*10/*1", true), row("*36x2+*10/*1", true)];
        assert_eq!(
            step36_row(&tandem, "CYP2D6"),
            Step36::Passed("*36+*36+*10/*1")
        );
        let mixed = vec![
            passed.clone(),
            ConsensusRow {
                gene: "HLA-B".to_owned(),
                ..row("not typed", false)
            },
        ];
        assert_eq!(step36_row(&mixed, "CYP2D6"), Step36::Passed("*1/*4"));
        assert_eq!(step36_row(&mixed, "HLA-B"), Step36::Withheld("not typed"));
        assert_eq!(step36_row(&mixed, "HLA-A"), Step36::NoRow);
        // No row at all, in an empty table or with none given: the outside
        // call of a step 36 gene does not stand.
        let mut calls = vec![call()];
        assert_eq!(unconfirm_outside(&mut calls, &[]), [0]);
        // PharmCAT's own call of the gene is not step 36's to confirm.
        let mut calls = vec![GeneCall {
            outside: false,
            source: crate::report::CallSource::Matcher,
            ..call()
        }];
        assert!(unconfirm_outside(&mut calls, &[]).is_empty());
        assert!(calls[0].called);
    }

    /// A call of a step 36 gene stands as PharmCAT's own only with the
    /// source `MATCHER`. An outside call stands when the table passes its
    /// diplotype on, and a call with no known source never does, whatever
    /// the table says.
    #[test]
    fn unconfirm_outside_keeps_no_call_of_unknown_source() {
        use crate::report::CallSource::{Matcher, Outside, Unknown};
        let call = |source| GeneCall {
            source,
            outside: source == Outside,
            ..GeneCall::single(
                "CYP2D6".to_owned(),
                "*4/*4".to_owned(),
                "Poor Metabolizer".to_owned(),
                true,
            )
        };
        let row = |result: &str, passed: bool| ConsensusRow {
            gene: "CYP2D6".to_owned(),
            passed,
            result: result.to_owned(),
            reason: String::new(),
            evidence: None,
            malformed: false,
        };
        let tables: [(&str, Vec<ConsensusRow>); 4] = [
            ("passed", vec![row("*4/*4", true)]),
            ("withdrawn", vec![row("indeterminate", false)]),
            ("another", vec![row("*1/*4", true)]),
            ("empty", Vec::new()),
        ];
        for (table, rows) in &tables {
            for (source, stands) in [
                (Matcher, true),
                (Outside, *table == "passed"),
                (Unknown, false),
            ] {
                let mut calls = vec![call(source)];
                let stale = unconfirm_outside(&mut calls, rows);
                assert_eq!(calls[0].called, stands, "{table} {source:?}");
                assert_eq!(stale.is_empty(), stands, "{table} {source:?}");
                if !stands {
                    let want = if source == Outside {
                        OUTSIDE_UNCONFIRMED
                    } else {
                        SOURCE_UNKNOWN
                    };
                    assert_eq!(calls[0].phenotype, want, "{table} {source:?}");
                }
            }
        }
    }

    /// The warning says what is known. Without a table that was read it
    /// says the call cannot be verified, never that the report is older
    /// than a step 36 run: nothing here shows which of the two is older.
    #[test]
    fn the_warning_of_a_withdrawn_call_claims_nothing_it_cannot_know() {
        use crate::report::CallSource::{Outside, Unknown};
        let call = |source| {
            let mut c = GeneCall::single(
                "CYP2D6".to_owned(),
                "*4/*4".to_owned(),
                "Poor Metabolizer".to_owned(),
                true,
            );
            c.source = source;
            c.outside = source == Outside;
            c
        };
        let row = |result: &str, passed: bool| ConsensusRow {
            gene: "CYP2D6".to_owned(),
            passed,
            result: result.to_owned(),
            reason: String::new(),
            evidence: None,
            malformed: false,
        };
        let (guidance, related) = (GuidanceMap::default(), Related::default());
        let lines = |c: &GeneCall, rows: Option<&[ConsensusRow]>| {
            stale_lines(&[c], &guidance, &related, rows).join("\n")
        };
        let outside = call(Outside);
        let no_table = lines(&outside, None);
        assert!(
            no_table.contains("the outside call CYP2D6 *4/*4, which cannot be verified: step 36's consensus table was not read.")
                && no_table.contains("Run step 36, then step 07, then this step. No drug guidance is given for CYP2D6 here."),
            "{no_table}"
        );
        for (rows, want) in [
            (vec![], "its table has no row for the gene."),
            (
                vec![row("indeterminate", false)],
                "it holds the gene back (indeterminate).",
            ),
            (vec![row("*1/*4", true)], "it passes on *1/*4."),
            (
                vec![row("*4/*4", true), row("*1/*4", true)],
                "the consensus table's rows for the gene disagree.",
            ),
        ] {
            let text = lines(&outside, Some(&rows));
            assert!(text.contains(want), "{want}: {text}");
        }
        let unknown = lines(&call(Unknown), Some(&[row("*4/*4", true)]));
        assert!(
            unknown.contains("the call CYP2D6 *4/*4 and does not say where it came from")
                && unknown.contains("so the call is not used."),
            "{unknown}"
        );
        for text in [&no_table, &unknown] {
            assert!(!text.contains("older than"), "{text}");
        }
    }

    #[test]
    fn unconfirm_outside_keeps_confirmed_multi_label_call() {
        let mut calls = vec![GeneCall {
            gene: "CYP2D6".to_owned(),
            outside: true,
            source: crate::report::CallSource::Outside,
            diplotype: "*1/*2 (1 of 2 possible)".to_owned(),
            phenotype: "Normal Metabolizer".to_owned(),
            called: true,
            labels: vec!["*1/*2".to_owned(), "*1/*2A".to_owned()],
            phenotypes: vec!["Normal Metabolizer".to_owned()],
            note: None,
            scores: Vec::new(),
            unread: Vec::new(),
            undocumented: false,
            undocumented_sites: Vec::new(),
        }];
        let rows = vec![ConsensusRow {
            gene: "CYP2D6".to_owned(),
            passed: true,
            result: "*1/*2".to_owned(),
            reason: "confirmed".to_owned(),
            evidence: None,
            malformed: false,
        }];
        let stale = unconfirm_outside(&mut calls, &rows);
        assert!(stale.is_empty());
        assert!(calls[0].called);
        assert_eq!(calls[0].phenotype, "Normal Metabolizer");
    }

    /// A tandem spelled copy by copy (`*36+*36+*10`) and with a count
    /// (`*36x2+*10`) is one call, as step 36 reads it: the outside call is
    /// confirmed. Another count is another call.
    #[test]
    fn unconfirm_outside_reads_a_tandem_spelled_either_way_as_one_call() {
        let call = |label: &str| GeneCall {
            gene: "CYP2D6".to_owned(),
            outside: true,
            source: crate::report::CallSource::Outside,
            diplotype: label.to_owned(),
            phenotype: "Normal Metabolizer".to_owned(),
            called: true,
            labels: vec![label.to_owned()],
            phenotypes: vec!["Normal Metabolizer".to_owned()],
            note: None,
            scores: Vec::new(),
            unread: Vec::new(),
            undocumented: false,
            undocumented_sites: Vec::new(),
        };
        let row = |result: &str| ConsensusRow {
            gene: "CYP2D6".to_owned(),
            passed: true,
            result: result.to_owned(),
            reason: "confirmed".to_owned(),
            evidence: None,
            malformed: false,
        };
        for (label, passed, confirmed) in [
            ("*1/*36+*36+*10", "*1/*36x2+*10", true),
            ("*36x2+*10/*1", "*1/*36+*36+*10", true),
            ("*1/*36+*36+*10", "*1/*36x3+*10", false),
            ("*1/*36+*10", "*1/*36x2+*10", false),
        ] {
            let mut calls = vec![call(label)];
            let stale = unconfirm_outside(&mut calls, &[row(passed)]);
            assert_eq!(stale.is_empty(), confirmed, "{label} against {passed}");
            assert_eq!(calls[0].called, confirmed, "{label} against {passed}");
        }
    }

    /// A held PyPGx call (`PYPGX_EVIDENCE_HOLD`) compares as `unresolved` /
    /// `unresolved`, skips legacy label decoration, and emits exactly one
    /// neutral NOTE (never a drug-action WARNING or conflict line) across all
    /// five PharmCAT states: complete matching, complete differing, incomplete,
    /// no-call, and completely absent.
    #[test]
    fn held_pypgx_call_is_unresolved_with_one_neutral_note_in_every_pharmcat_state() {
        let hold = og_steps::pgx_rules::PYPGX_EVIDENCE_HOLD;
        let call =
            |gene: &str, dip: &str, phen: &str, called: bool, unread: Vec<String>| GeneCall {
                gene: gene.to_owned(),
                outside: false,
                source: crate::report::CallSource::Matcher,
                diplotype: dip.to_owned(),
                phenotype: phen.to_owned(),
                called,
                labels: if called {
                    vec![dip.to_owned()]
                } else {
                    Vec::new()
                },
                phenotypes: if called {
                    vec![phen.to_owned()]
                } else {
                    Vec::new()
                },
                note: None,
                scores: Vec::new(),
                unread,
                undocumented: false,
                undocumented_sites: Vec::new(),
            };
        let pg = |dip: &str| PypgxCall {
            diplotype: dip.to_owned(),
            phenotype: hold.to_owned(),
            cnv: "Normal".to_owned(),
        };
        let calls = vec![
            call("CYP2C19", "*1/*17", "Rapid Metabolizer", true, Vec::new()),
            call("CYP2B6", "*1/*1", "Normal Metabolizer", true, Vec::new()),
            call(
                "SLCO1B1",
                "*1/*5",
                "Decreased Function",
                true,
                vec!["rs4149056".to_owned()],
            ),
            call("DPYD", "Unknown/Unknown", "No Result", false, Vec::new()),
        ];
        let mut pypgx = HashMap::new();
        // 1. complete matching
        pypgx.insert("CYP2C19".to_owned(), pg("*1/*17"));
        // 2. complete differing (CYP2B6 also checks legacy label skip)
        pypgx.insert("CYP2B6".to_owned(), pg("*1/*6x2"));
        // 3. incomplete PharmCAT (SLCO1B1 also checks legacy label skip)
        pypgx.insert("SLCO1B1".to_owned(), pg("*1/*5"));
        // 4. PharmCAT no-call
        pypgx.insert("DPYD".to_owned(), pg("c.1905+1G>A (*2A)/Reference"));
        // 5. Completely absent from PharmCAT `calls`
        pypgx.insert("UGT1A1".to_owned(), pg("*28/*36"));

        let rows = compare(&calls, &pypgx);
        for gene in ["CYP2C19", "CYP2B6", "SLCO1B1", "DPYD", "UGT1A1"] {
            let r = rows
                .iter()
                .find(|r| r.gene == gene)
                .unwrap_or_else(|| panic!("missing comparison row for {gene}"));
            assert_eq!(r.matched, "unresolved", "{gene}: {r:?}");
            assert_eq!(r.called_by, "unresolved", "{gene}: {r:?}");
            assert_eq!(r.pypgx_phenotype, hold, "{gene}: no legacy label added");
        }

        let notes = pypgx_warnings(
            &calls,
            &pypgx,
            &GuidanceMap::new(),
            &Related::new(),
            &HashSet::new(),
        );
        assert_eq!(notes.len(), 5, "one neutral NOTE per held gene: {notes:#?}");
        for line in &notes {
            assert!(line.starts_with("  NOTE:"), "expected neutral NOTE: {line}");
            assert!(!line.contains("WARNING"), "must not emit WARNING: {line}");
        }
        for gene in ["CYP2C19", "CYP2B6", "SLCO1B1", "DPYD", "UGT1A1"] {
            assert_eq!(
                notes.iter().filter(|l| l.contains(gene)).count(),
                1,
                "expected exactly one NOTE for {gene}: {notes:#?}"
            );
        }
    }
}
