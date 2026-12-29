//! The couple table and report: what two partners' findings in one gene
//! mean for a child, gene by gene, then in words.

use crate::cn::SharedCn;
use crate::findings::{Cdna, DEPTH_MIN, Finding, SV_MIN_SIZE};
use crate::list::{CarrierList, Dominant, Gene, Inheritance};
use og_summary::collect::acmg::words;
use og_summary::collect::genes::{CarrierEligibility, OneCopy};
use og_summary::collect::group_c::ONE_PARTNER_NOT_ASSESSED;
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write;

/// The columns of the couple table, in order.
pub const TABLE_COLUMNS: [&str; 14] = [
    "gene",
    "inheritance",
    "lists",
    "condition",
    "result",
    "offspring_risk",
    "partner_a",
    "findings_a",
    "partner_b",
    "findings_b",
    "explanation",
    "genotype_model",
    "cdna_check_a",
    "cdna_check_b",
];

/// What a gene's findings mean for the couple, in table order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Outcome {
    /// Both partners have a finding in the same gene.
    Shared,
    /// A change in an X-linked gene.
    XLinked,
    /// Only one partner has a finding.
    OnePartner,
    /// A partner's only evidence in the gene is unresolved (no change it
    /// supports): listed for review, not counted as carrying a change.
    Unresolved,
}

impl Outcome {
    pub fn code(self) -> &'static str {
        match self {
            Outcome::Shared => "shared",
            Outcome::XLinked => "x_linked",
            Outcome::OnePartner => "one_partner",
            Outcome::Unresolved => "unresolved",
        }
    }
}

/// One row of the couple table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub gene: String,
    pub inheritance: &'static str,
    pub lists: String,
    pub condition: String,
    pub outcome: Outcome,
    pub risk: String,
    pub partner_a: String,
    pub findings_a: String,
    pub partner_b: String,
    pub findings_b: String,
    pub explanation: String,
    pub genotype_model: &'static str,
    /// Step 06's cDNA read check of each partner's ClinVar hits in the gene:
    /// `flagged` when one is, else `not_checked` when one is, else `clear`;
    /// `.` without a ClinVar hit.
    pub cdna_check_a: &'static str,
    pub cdna_check_b: &'static str,
}

impl Row {
    fn cells(&self) -> [&str; 14] {
        [
            &self.gene,
            self.inheritance,
            &self.lists,
            &self.condition,
            self.outcome.code(),
            &self.risk,
            &self.partner_a,
            &self.findings_a,
            &self.partner_b,
            &self.findings_b,
            &self.explanation,
            self.genotype_model,
            self.cdna_check_a,
            self.cdna_check_b,
        ]
    }
}

/// `1 in 4`, `1 in 2`, `every`.
fn odds(quarters: u8) -> &'static str {
    match quarters {
        1 => "1 in 4",
        2 => "1 in 2",
        _ => "every",
    }
}

/// The most doubtful cDNA read check among a partner's findings in a gene.
fn cdna_check(f: &[&Finding]) -> &'static str {
    f.iter()
        .filter_map(|x| x.cdna.as_ref())
        .max_by_key(|c| c.rank())
        .map_or(".", Cdna::code)
}

/// How many findings are ClinVar hits the cDNA read check did not check, and
/// why, each reason once; `None` when there is none.
pub fn unchecked_hits<'a>(f: impl Iterator<Item = &'a Finding>) -> Option<(usize, String)> {
    let why: Vec<&str> = f
        .filter_map(|x| match &x.cdna {
            Some(Cdna::NotChecked(why)) => Some(why.as_str()),
            _ => None,
        })
        .collect();
    let each: BTreeSet<&str> = why.iter().copied().collect();
    (!why.is_empty()).then(|| (why.len(), each.into_iter().collect::<Vec<_>>().join("; ")))
}

/// The chance and the explanation of a row with a hit the cDNA read check did
/// not check: both cells say whose hit it is and that what follows from it
/// holds only if the variant is confirmed, and the chance says why it was not
/// checked. A partner whose own hits were checked is named as not affected.
fn conditional(
    partners: [(&str, &[&Finding]); 2],
    modelled: bool,
    risk: String,
    why: String,
) -> (String, String) {
    let checked: String = partners
        .iter()
        .filter(|(_, f)| !f.is_empty() && unchecked_hits(f.iter().copied()).is_none())
        .map(|(who, _)| {
            format!(" What is said of {who}'s own finding alone does not depend on it.")
        })
        .collect();
    let hits: Vec<(&str, usize, String)> = partners
        .into_iter()
        .filter_map(|(who, f)| {
            unchecked_hits(f.iter().copied()).map(|(n, reason)| (who, n, reason))
        })
        .collect();
    let one = hits.iter().map(|h| h.1).sum::<usize>() == 1;
    let names = hits.iter().map(|h| h.0).collect::<Vec<_>>().join(" and ");
    // One reason for both partners is given once.
    let whose = if hits.iter().all(|h| h.2 == hits[0].2) {
        format!("{names} ({})", hits[0].2)
    } else {
        hits.iter()
            .map(|(who, _, reason)| format!("{who} ({reason})"))
            .collect::<Vec<_>>()
            .join(" and ")
    };
    let confirmed = if one {
        "this variant is confirmed"
    } else {
        "these variants are confirmed"
    };
    let note = format!("not checked by step 06's cDNA read check: {whose}");
    (
        if modelled {
            format!("if {confirmed}: {risk}; {note}")
        } else {
            format!("{risk}; {note}")
        },
        format!(
            "Step 06's cDNA read check did not check the finding{} of {names}, so what follows from {} holds only if {confirmed}.{checked} {why}",
            if one { "" } else { "s" },
            if one { "it" } else { "them" }
        ),
    )
}

fn two_copies(f: &[&Finding]) -> bool {
    f.iter().any(|x| x.copies == 2)
}

/// The two halves step 06 makes of one 1/2 record: the same original
/// multiallelic record (`PGP_SPLIT_FROM`), different original ALT allele
/// indexes, and the alt allele first in one GT and second in the other,
/// so one change on each copy. Without matching provenance, two half-calls
/// at one site prove no phase.
fn split_pair(f: &[&Finding]) -> bool {
    match f {
        [x, y] => matches!(
            (&x.split_half, &y.split_half),
            (Some((o1, i1, a1)), Some((o2, i2, a2))) if o1 == o2 && i1 != i2 && a1 != a2
        ),
        _ => false,
    }
}

/// What a partner's own genotype means when it is that of the condition
/// (both copies changed, or a man's one X): no carrier state, and every
/// child of the named kind inherits a change. It says nothing of symptoms.
/// Nothing for a partner with a hit the cDNA read check did not check: the
/// genotype itself is not confirmed.
fn own_genotype(who: &str, condition: &str, f: &[&Finding]) -> String {
    if unchecked_hits(f.iter().copied()).is_some() {
        return String::new();
    }
    format!(
        " This is the genotype of {condition} itself in {who}, not a carrier state; a genetics professional should assess {who}."
    )
}

/// What two partners' alpha-globin deletions can mean for a child: the number
/// of lost genes decides, and -a3.7 joins HBA2 and HBA1 into one working gene
/// (Harteveld and Higgs 2010, PMC2887799; GeneReviews NBK1435).
const ALPHA_GLOBIN_DELETIONS: &str = " A person has four alpha-globin genes, HBA2 and HBA1 on each \
    chromosome 16, and the number a child loses decides the outcome. The common -a3.7 deletion (about 3.8 kb) is \
    listed under both genes but leaves one working gene on its chromosome. If such deletions \
    are the only alpha-globin changes of both partners, a child can lose at most two of the four: usually alpha-thalassemia trait, a carrier state \
    normally without symptoms, and not HbH disease. HbH disease usually needs three lost genes, for example when one \
    partner has a deletion of both genes on one chromosome. Hb Bart syndrome needs all four. A clinical test has to \
    confirm which deletions the partners have.";

/// The panel supplies a mode for its named disease. Match the complete
/// disease name or an explicitly curated alias/identifier for that pair.
fn panel_condition(g: &Gene, f: &Finding) -> bool {
    let Some(c) = &f.condition else { return false };
    let name = words(&c.name);
    if !name.is_empty() && !g.condition.contains("; and ") && name == words(&g.condition) {
        return true;
    }
    let (aliases, ids): (&[&str], &[&str]) =
        match (g.name.as_str(), g.condition.as_str(), g.inheritance) {
            ("GJB2", "Nonsyndromic hearing loss, recessive (DFNB1A)", Inheritance::Ar) => (
                &[
                    "deafness autosomal recessive 1a",
                    "deafness autosomal recessive 1a dfnb1a",
                    "dfnb1a",
                    // ClinVar's name for OMIM:220290 since it dropped "deafness".
                    "autosomal recessive nonsyndromic hearing loss 1a",
                ],
                &["OMIM:220290"],
            ),
            ("PCDH19", "PCDH19 clustering epilepsy", Inheritance::Xld) => (
                &[
                    "epilepsy female restricted with intellectual disability",
                    "developmental and epileptic encephalopathy 9",
                    "epileptic encephalopathy early infantile 9",
                ],
                &["OMIM:300088"],
            ),
            ("MECP2", "Atypical Rett syndrome; and 4 others", Inheritance::Xld) => {
                (&["rett syndrome"], &["OMIM:312750"])
            }
            ("CFTR", "Cystic fibrosis", Inheritance::Ar) => (&[], &["OMIM:219700"]),
            ("HBB", "Sickle cell disease and beta-thalassemia", Inheritance::Ar) => (
                &["hb ss disease", "sickle cell disease", "beta thalassemia"],
                &["OMIM:603903", "OMIM:613985"],
            ),
            _ => return false,
        };
    aliases.contains(&name.as_str())
        || (name.is_empty() && c.ids.iter().any(|id| ids.contains(&id.as_str())))
}

/// Why one changed copy of an autosomal gene can matter for the person who
/// has it, by the gene's row of the list; an X-linked gene has its own lines.
fn one_copy(g: &Gene) -> Option<OneCopy> {
    let dominant = match g.dominant {
        Dominant::Autosomal => Some("AD"),
        Dominant::XLinked => Some("XLD"),
        Dominant::No => None,
    };
    (g.inheritance == Inheritance::Ar)
        .then(|| {
            CarrierEligibility::of_row(&g.name, g.inheritance.code(), dominant, None).one_copy()
        })
        .flatten()
}

/// Genes in which one changed copy can matter whose condition on the list is
/// a recessive one in OMIM, although its name does not say so.
const RECESSIVE_BY_OMIM: [&str; 17] = [
    "AHI1", "BBS1", "BBS2", "CCDC88C", "CLRN1", "CNGB3", "HBA1", "HBA2", "HBB", "MLC1", "NBN",
    "NEB", "NPHS1", "RNASEH2B", "SCO2", "USH2A", "VHL",
];

/// Whether the finding is named for the condition the list gives the gene,
/// and that condition is a recessive one. When one changed copy of the gene
/// can matter too, the name of the condition or OMIM has to say it.
fn recessive_condition(g: &Gene, f: &Finding) -> bool {
    panel_condition(g, f)
        && (one_copy(g).is_none()
            || RECESSIVE_BY_OMIM.contains(&g.name.as_str())
            || g.condition.to_ascii_lowercase().contains("recessive"))
}

/// Exactly one supported allele per parent avoids a point estimate when
/// phase, call quality, gene–disease assignment, or mechanism is unresolved.
fn supports_model(g: &Gene, f: &[&Finding]) -> bool {
    f.is_empty()
        || matches!(f, [one]
        if one.modelable_gt && !one.low && one.hypomorph.is_none() && panel_condition(g, one))
}

fn ar_row(g: &Gene, fa: &[&Finding], fb: &[&Finding]) -> (String, String) {
    let half = |f: &[&Finding]| if two_copies(f) { 2u8 } else { 1 };
    let quarters = half(fa) * half(fb);
    let risk = if quarters == 4 {
        "both changes in every pregnancy (conditional)".to_owned()
    } else {
        format!("{} inherit both changes (conditional)", odds(quarters))
    };
    let why = format!(
        "This model assumes each parent passes on a confirmed {} allele for {} according to their genotype. The chance of symptoms depends on the allele combination and penetrance.",
        g.name, g.condition
    );
    (risk, why)
}

fn pcdh19_lines(who: &str, sex: Option<&str>, f: &[&Finding]) -> (String, String) {
    let (risk, transmission) = match sex {
        Some("female") if two_copies(f) => (
            "each child inherits a change",
            "Each child inherits a PCDH19 change if both maternal copies carry it.",
        ),
        Some("female") => (
            "each child 1 in 2 to inherit",
            "Each daughter and each son has a 1 in 2 chance of inheriting the maternal PCDH19 change.",
        ),
        Some("male") => (
            "every daughter inherits",
            "Every daughter inherits the paternal PCDH19 change. Sons inherit the paternal Y.",
        ),
        _ => (
            "transmission unresolved",
            "The pedigree lacks the information needed to model transmission.",
        ),
    };
    (
        format!("{who}: {risk}"),
        format!(
            "{who}: {transmission} PCDH19-related epilepsy typically affects heterozygous females and can affect mosaic males. Nonmosaic hemizygous males are usually spared and can pass the change to daughters."
        ),
    )
}

/// The premutation carrier's own adult-onset risks, beside what passes to
/// the children.
const PREMUTATION_CARRIER: &str = "A premutation carrier has an adult-onset risk of fragile X-associated \
tremor/ataxia syndrome (FXTAS), and a woman also of FXPOI; a genetic counsellor can explain it.";

/// The report's line for an FMR1 allele in the intermediate range (45–54
/// CGG): an observation, outside the transmission model.
pub fn fmr1_intermediate(who: &str, sex: Option<&str>, text: &str) -> String {
    let mother = if sex == Some("female") {
        " Passed on by a mother it can, rarely, grow into the premutation range in a child; it does not \
         become a full mutation in one generation. A clinical FMR1 test with AGG analysis gives the exact size."
    } else {
        " A clinical FMR1 test gives the exact size."
    };
    format!(
        "{who}: {text}. An allele of 45–54 CGG is in the intermediate (gray zone) range: not a premutation, so it \
         is not counted as expanded and no risk is modelled.{mother}"
    )
}

fn fmr1_lines(who: &str, sex: Option<&str>, f: &[&Finding]) -> (String, String) {
    let (risk, why) = match (sex, f) {
        (Some("female"), [r]) if r.fmr1_repeat == Some(2) && r.modelable_gt && r.copies > 0 => {
            let transmission = if r.copies == 2 {
                "Each child inherits one of the two expanded maternal alleles"
            } else {
                "Each child has a 1 in 2 chance of inheriting the expanded maternal allele"
            };
            let mut why = format!("{transmission} if the estimate is confirmed.");
            if r.fmr1_premutations > 0 {
                why.push_str(" A maternal premutation can expand to a full mutation. The chance depends on repeat length and AGG interruptions.");
                why.push(' ');
                why.push_str(PREMUTATION_CARRIER);
            }
            if r.copies > r.fmr1_premutations {
                why.push_str(" A maternally inherited full mutation can cause fragile X syndrome.");
            }
            (format!("{who}: expanded allele transmission, conditional"), why)
        }
        (Some("male"), [r]) if r.fmr1_repeat == Some(1) && r.modelable_gt && r.copies == 1 => (
            format!("{who}: paternal X to daughters, conditional"),
            if r.fmr1_premutations == 1 {
                format!(
                    "Each daughter inherits the paternal X, so every daughter inherits the premutation. Sons inherit \
                     the paternal Y and do not inherit it. A paternal premutation usually stays in the premutation \
                     range. A daughter who carries it has a risk of fragile X-associated primary ovarian \
                     insufficiency (FXPOI), and her own children have a risk of expansion to a full mutation, which \
                     depends on her repeat size and AGG interruptions. {PREMUTATION_CARRIER}"
                )
            } else {
                "Each daughter inherits the paternal X. Sons inherit the paternal Y. A paternal full-mutation-range result in blood needs clinical testing before interpreting the transmitted repeat size.".to_owned()
            },
        ),
        _ => (
            format!("{who}: transmission unresolved"),
            "The available call, repeat interval, or pedigree does not support estimating transmission.".to_owned(),
        ),
    };
    (
        risk,
        format!(
            "{who}: {why} A full mutation can cause fragile X syndrome in either sex. Establishing syndrome risk requires clinical repeat sizing and assessment of methylation and mosaicism."
        ),
    )
}

/// X-linked dominant conditions in which a male conceptus who inherits the
/// change usually does not survive (GeneReviews: Focal Dermal Hypoplasia;
/// microphthalmia with linear skin defects syndrome), as the carrier list
/// names gene and condition.
const MALE_LETHAL: [(&str, &str); 4] = [
    ("PORCN", "Focal dermal hypoplasia"),
    ("HCCS", "Microphthalmia with linear skin defects syndrome"),
    ("COX7B", "Microphthalmia with linear skin defects syndrome"),
    (
        "NDUFB11",
        "Microphthalmia with linear skin defects syndrome",
    ),
];

fn male_lethal(g: &Gene) -> bool {
    MALE_LETHAL
        .iter()
        .any(|(name, condition)| g.name == *name && g.condition == *condition)
}

/// One partner's lines for an X-linked dominant gene: the risk and the
/// explanation. A child who inherits the change can be affected, a
/// daughter as well as a son; where male conceptuses usually do not
/// survive, the lines say so instead.
fn xld_lines(
    g: &Gene,
    condition: &str,
    who: &str,
    sex: Option<&str>,
    f: &[&Finding],
) -> (String, String) {
    match sex {
        Some("female") if male_lethal(g) && two_copies(f) => (
            format!("{who}: every pregnancy inherits; male pregnancies usually lost"),
            format!(
                "{who} carries the change in {} on both X chromosomes (X-linked dominant: {}): every pregnancy \
                 inherits it. A daughter can be affected. A male pregnancy usually ends in miscarriage.",
                g.name, condition
            ),
        ),
        Some("female") if male_lethal(g) => (
            format!("{who}: each pregnancy 1 in 2; male pregnancies that inherit it usually lost"),
            format!(
                "{who} carries a change in {} on one X chromosome (X-linked dominant: {}). Each pregnancy has a \
                 1 in 2 chance of inheriting it. A daughter who inherits it can be affected. A male pregnancy \
                 that inherits it usually ends in miscarriage, so the chance of pregnancy loss is higher and a \
                 liveborn son is usually unaffected; {who} can have signs herself.",
                g.name, condition
            ),
        ),
        Some("female") if two_copies(f) => (
            format!("{who}: every child, can be affected"),
            format!(
                "{who} carries the change in {} on both X chromosomes (X-linked dominant: {}): every son and \
                 every daughter inherits it and can be affected.",
                g.name, condition
            ),
        ),
        Some("female") => (
            format!("{who}: each child 1 in 2, can be affected"),
            format!(
                "{who} carries a change in {} on one X chromosome (X-linked dominant: {}). Each child has a 1 in \
                 2 chance of inheriting it, and a daughter or a son who inherits it can be affected; {who} can \
                 have signs herself.",
                g.name, condition
            ),
        ),
        Some("male") => (
            format!("{who}: every daughter, can be affected"),
            format!(
                "{who} has a change in {} on his X chromosome (X-linked dominant: {}). Every daughter inherits it \
                 and can be affected; a son gets his Y chromosome, not this X.",
                g.name, condition
            ),
        ),
        _ => (
            format!("{who}: sex unknown"),
            format!(
                "{who} has a change in {} (X-linked dominant: {}). The pedigree gives no sex for {who}, so the \
                 chance for sons and daughters cannot be said.",
                g.name, condition
            ),
        ),
    }
}

/// Heterozygous females can have signs of some X-linked "recessive"
/// conditions (OTC, DMD, ABCD1, F8, F9): skewed X inactivation.
const XL_FEMALE_SIGNS: &str = "Females with one changed copy can have signs of some X-linked conditions; ask a clinician about health implications for carriers.";

/// One partner's lines for a supported X-linked recessive condition.
fn xlr_lines(g: &Gene, who: &str, sex: Option<&str>, f: &[&Finding]) -> (String, String) {
    match sex {
        Some("female") if two_copies(f) => (
            format!("{who}: every child inherits"),
            format!(
                "{who} has a change on both X chromosomes. Every child inherits a change. Sons can develop {} and daughters' symptoms depend on their genotype and expression.{}",
                g.condition,
                own_genotype(who, &g.condition, f)
            ),
        ),
        Some("female") => (
            format!("{who}: each child 1 in 2 to inherit"),
            format!(
                "{who} has a change in {} on one X chromosome. Each child has a 1 in 2 chance of inheriting it. Sons who inherit it can develop {}. {XL_FEMALE_SIGNS}",
                g.name, g.condition
            ),
        ),
        Some("male") => (
            format!("{who}: every daughter inherits"),
            format!(
                "{who} has a change in {} on his X chromosome. Every daughter inherits it. Sons inherit the paternal Y. {XL_FEMALE_SIGNS}{}",
                g.name,
                own_genotype(who, &g.condition, f)
            ),
        ),
        _ => (
            format!("{who}: transmission unresolved"),
            format!(
                "The pedigree gives no sex for {who}, so transmission of the X chromosome is unresolved."
            ),
        ),
    }
}

/// The daughters' risk when a female and a male partner both carry a change
/// in one X-linked recessive gene: each daughter gets the father's X, so she
/// is affected when she also gets a changed X from her mother. `None` for
/// any other pair, and for an X-linked dominant gene, whose lines already
/// say a daughter can be affected.
fn xlr_both(
    g: &Gene,
    partners: [(&str, Option<&str>, &Vec<&Finding>); 2],
) -> Option<(String, String)> {
    if g.inheritance == Inheritance::Xld
        || matches!(g.name.as_str(), "FMR1" | "PCDH19")
        || partners.iter().any(|(_, _, f)| f.is_empty())
    {
        return None;
    }
    let of = |want: &str| {
        partners
            .iter()
            .find(|(_, s, _)| *s == Some(want))
            .map(|(w, _, f)| (*w, f.as_slice()))
    };
    let ((mother, fm), (father, _)) = (of("female")?, of("male")?);
    Some(if two_copies(fm) {
        (
            "every daughter can be affected".to_owned(),
            format!(
                "Both partners carry a change in {}: every daughter inherits a changed X from each parent and \
                 can have {}.",
                g.name, g.condition
            ),
        )
    } else {
        (
            "daughters 1 in 2, can be affected".to_owned(),
            format!(
                "Both partners carry a change in {}: every daughter inherits {father}'s changed X, and has a 1 \
                 in 2 chance of inheriting {mother}'s too; a daughter with both can have {}.",
                g.name, g.condition
            ),
        )
    })
}

fn joined(f: &[&Finding]) -> String {
    if f.is_empty() {
        ".".to_owned()
    } else {
        f.iter()
            .map(|x| x.text.as_str())
            .collect::<Vec<_>>()
            .join("; ")
    }
}

/// The rows of the couple table: shared genes first, then X-linked, then
/// the rest, each by gene. A hypomorph is included for review if the other
/// partner has a finding in the same gene.
pub fn screen_couple(
    a: &str,
    b: &str,
    sexes: &HashMap<String, Option<String>>,
    unresolved: &HashMap<String, String>,
    found: &HashMap<String, Vec<Finding>>,
    list: &CarrierList,
) -> Vec<Row> {
    let none = Vec::new();
    let of = |s: &str| found.get(s).unwrap_or(&none);
    let full = |s: &str| -> BTreeSet<&str> {
        of(s)
            .iter()
            .filter(|x| x.hypomorph.is_none())
            .map(|x| x.gene.as_str())
            .collect()
    };
    let (full_a, full_b) = (full(a), full(b));
    // A partner whose DNA does not show the pedigree's sex, or shows no XX
    // or XY sex, has no sex to model X-linked transmission with.
    let sex = |s: &str| {
        if unresolved.contains_key(s) {
            None
        } else {
            sexes.get(s).and_then(|x| x.as_deref())
        }
    };
    let mut rows = Vec::new();
    for name in full_a.union(&full_b) {
        let Some(g) = list.get(name) else { continue };
        let pick = |s: &str, other: &BTreeSet<&str>| -> Vec<&Finding> {
            of(s)
                .iter()
                .filter(|x| x.gene == *name && (x.hypomorph.is_none() || other.contains(name)))
                .collect()
        };
        let (fa, fb) = (pick(a, &full_b), pick(b, &full_a));
        // Unresolved-only evidence is no change: it never makes a gene shared
        // or a one-partner result, it is listed for review.
        let confirmed = |f: &[&Finding]| f.iter().any(|x| !x.unconfirmed);
        let shared = confirmed(&fa) && confirmed(&fb);
        let unclear: Vec<&str> = [(a, &fa), (b, &fb)]
            .into_iter()
            .filter(|(_, f)| !f.is_empty() && !confirmed(f))
            .map(|(who, _)| who)
            .collect();
        let x_linked = g.inheritance.x_linked();
        let outcome = if x_linked {
            Outcome::XLinked
        } else if !unclear.is_empty() {
            Outcome::Unresolved
        } else if shared {
            Outcome::Shared
        } else {
            Outcome::OnePartner
        };
        // An XL row with a separate dominant flag does not identify the
        // applicable X-linked mode for every disorder in that gene.
        let supported = !(g.inheritance == Inheritance::Xl && g.dominant == Dominant::XLinked)
            && supports_model(g, &fa)
            && supports_model(g, &fb);
        let condition =
            if g.name == "MECP2" && g.condition == "Atypical Rett syndrome; and 4 others" {
                "Rett syndrome"
            } else {
                g.condition.as_str()
            };
        let repeat = g.name == "FMR1" && fa.iter().chain(&fb).any(|f| f.fmr1_repeat.is_some());
        let (cdna_a, cdna_b) = (cdna_check(&fa), cdna_check(&fb));
        let any = |state: &str| cdna_a == state || cdna_b == state;
        // A flagged hit already sends the row to review, whatever the check
        // says of the other partner's.
        let unchecked = any("not_checked") && !any("flagged");
        let genotype_model = if supported
            && !unchecked
            && !x_linked
            && shared
            && fa.iter().chain(&fb).all(|f| recessive_condition(g, f))
            && !two_copies(&fa)
            && !two_copies(&fb)
        {
            "ar_het_cross"
        } else {
            "."
        };
        let (risk, why) = if repeat || (supported && x_linked && g.name != "FMR1") {
            let mut parts: Vec<(String, String)> = [(a, &fa), (b, &fb)]
                .into_iter()
                .filter(|(_, f)| !f.is_empty())
                .map(|(who, f)| {
                    if let Some(why) = unresolved.get(who) {
                        (
                            format!("{who}: transmission unresolved"),
                            format!(
                                "{who}: transmission unresolved, the genetic sex does not match the pedigree's or \
                                 is not XX or XY: {why}."
                            ),
                        )
                    } else if repeat {
                        fmr1_lines(who, sex(who), f)
                    } else if g.name == "PCDH19" {
                        pcdh19_lines(who, sex(who), f)
                    } else if g.inheritance == Inheritance::Xld {
                        xld_lines(g, condition, who, sex(who), f)
                    } else {
                        xlr_lines(g, who, sex(who), f)
                    }
                })
                .collect();
            if !repeat && let Some(part) = xlr_both(g, [(a, sex(a), &fa), (b, sex(b), &fb)]) {
                parts.push(part);
            }
            (
                parts
                    .iter()
                    .map(|p| p.0.as_str())
                    .collect::<Vec<_>>()
                    .join("; "),
                parts
                    .iter()
                    .map(|p| p.1.as_str())
                    .collect::<Vec<_>>()
                    .join(" "),
            )
        } else if supported && shared && !x_linked {
            let (risk, mut why) = ar_row(g, &fa, &fb);
            for (who, f) in [(a, &fa), (b, &fb)] {
                if two_copies(f) {
                    let _ = write!(
                        why,
                        " {who} has the change on both copies of {}.{}",
                        g.name,
                        own_genotype(who, condition, f)
                    );
                }
            }
            (risk, why)
        } else if supported && !x_linked && unclear.is_empty() {
            let (who, f) = if fa.is_empty() { (b, &fb) } else { (a, &fa) };
            let own = if two_copies(f) {
                format!(
                    " {who} has it on both copies of {}.{} Every child inherits a changed copy.",
                    g.name,
                    own_genotype(who, condition, f)
                )
            } else {
                String::new()
            };
            (
                "one partner with a finding".to_owned(),
                format!(
                    "{who} has a finding for {}.{own} A recessive assessment also depends on what the other partner carries and what this screen can detect.",
                    g.condition
                ),
            )
        } else {
            let mut why = format!(
                "Review the {} findings for disease-specific classification, inheritance and allele compatibility before estimating reproductive risk.",
                g.name
            );
            // Only a ClinVar hit has a cDNA check: the rest here are deletions.
            if shared
                && matches!(g.name.as_str(), "HBA1" | "HBA2")
                && fa.iter().chain(&fb).all(|f| f.cdna.is_none())
            {
                why.push_str(ALPHA_GLOBIN_DELETIONS);
            }
            if fa.iter().chain(&fb).any(|f| f.hypomorph.is_some()) {
                why.push_str(" A low-function allele needs condition- and haplotype-specific interpretation.");
            }
            if fa.iter().chain(&fb).any(|f| f.low) {
                why.push_str(" A low-confidence call needs confirmation.");
            }
            if (fa.len() > 1 && !split_pair(&fa)) || (fb.len() > 1 && !split_pair(&fb)) {
                why.push_str(" Multiple findings in one partner may require phasing.");
            }
            let xlr = g.inheritance == Inheritance::Xl
                && g.dominant != Dominant::XLinked
                && g.name != "FMR1";
            for (who, f) in [(a, &fa), (b, &fb)] {
                if split_pair(f) {
                    let _ = write!(
                        why,
                        " {who} has two different changes at one site in {}, one on each copy: step 06 split one 1/2 call in two.",
                        g.name
                    );
                    if !x_linked
                        && f.iter().all(|x| {
                            x.call_eligible
                                && !x.low
                                && x.hypomorph.is_none()
                                && recessive_condition(g, x)
                        })
                    {
                        why.push_str(&own_genotype(who, &g.condition, f));
                        why.push_str(" Every child inherits one of the two changes.");
                    }
                } else if !f.is_empty() && supports_model(g, f) {
                    if !x_linked && two_copies(f) {
                        let _ = write!(
                            why,
                            " {who} has the change on both copies of {}.{} Every child inherits a changed copy.",
                            g.name,
                            own_genotype(who, condition, f)
                        );
                    } else if xlr {
                        match sex(who) {
                            Some("female") if two_copies(f) => {
                                let _ = write!(
                                    why,
                                    " {who} has a change on both X chromosomes in {}.{} Every child inherits a change.",
                                    g.name,
                                    own_genotype(who, &g.condition, f)
                                );
                            }
                            Some("male") => {
                                let _ = write!(
                                    why,
                                    " {who} has a change in {} on his X chromosome.{} Every daughter inherits it.",
                                    g.name,
                                    own_genotype(who, &g.condition, f)
                                );
                            }
                            _ => {}
                        }
                    }
                }
            }
            if x_linked {
                for (who, f) in [(a, &fa), (b, &fb)] {
                    if let Some(w) = unresolved.get(who).filter(|_| !f.is_empty()) {
                        why.push_str(&format!(
                            " X-linked transmission from {who} is unresolved: {w}."
                        ));
                    }
                }
            }
            if !x_linked && !unclear.is_empty() {
                why.push_str(&format!(
                    " The {} call of {} is unresolved: no allele has the evidence to count as changed, so it \
                     is neither counted as a change nor ruled out; a clinical test resolves it.",
                    g.name,
                    unclear.join(" and ")
                ));
            }
            ("condition-specific review".to_owned(), why)
        };
        // A modelled finding can still be the reason for a condition of the
        // partner who has it, unless the name of its condition says recessive.
        let why = match one_copy(g).filter(|_| supported) {
            Some(reason)
                if reason == OneCopy::Risk
                    || !fa.iter().chain(&fb).all(|f| recessive_condition(g, f)) =>
            {
                format!(
                    "{why} One changed copy of {} {}, so the finding can matter for the partner who has it too.",
                    g.name,
                    reason.effect()
                )
            }
            _ => why,
        };
        let (risk, why) = if any("not_checked") {
            let partners = [(a, fa.as_slice()), (b, fb.as_slice())];
            let (chance, why) = conditional(partners, supported || repeat, risk.clone(), why);
            (if unchecked { chance } else { risk }, why)
        } else {
            (risk, why)
        };
        rows.push(Row {
            gene: (*name).to_owned(),
            inheritance: if repeat {
                "X-repeat"
            } else if supported {
                g.inheritance.code()
            } else {
                "."
            },
            lists: g.lists.clone(),
            condition: if supported || repeat {
                condition.to_owned()
            } else {
                "Condition-specific review".to_owned()
            },
            outcome,
            risk,
            partner_a: a.to_owned(),
            findings_a: joined(&fa),
            partner_b: b.to_owned(),
            findings_b: joined(&fb),
            explanation: why,
            genotype_model,
            cdna_check_a: cdna_a,
            cdna_check_b: cdna_b,
        });
    }
    rows.sort_by(|x, y| (x.outcome, &x.gene).cmp(&(y.outcome, &y.gene)));
    rows
}

/// Qualifies each one-partner row of `gene` whose partner without a finding
/// has a gap there (`gaps` by sample): that partner was not fully assessed,
/// so the row cannot say only one partner carries a change. The risk ends
/// with [`ONE_PARTNER_NOT_ASSESSED`] and the explanation names the gap. An
/// unresolved row beside a partner with no finding and such a gap is
/// qualified the same way: its empty partner cell is no assessed negative.
/// Returns, for the step's own output, one line per row so qualified: the
/// gene, the condition, the partner by role ("the first partner" for
/// `partner_a`, "the second partner" for `partner_b`, never the sample ID)
/// and the gap.
pub fn note_partner_gaps(
    rows: &mut [Row],
    gene: &str,
    gaps: &HashMap<String, String>,
) -> Vec<String> {
    let mut said = Vec::new();
    for r in rows.iter_mut().filter(|r| {
        matches!(r.outcome, Outcome::OnePartner | Outcome::Unresolved) && r.gene == gene
    }) {
        let (other, role) = match (r.findings_a.as_str(), r.findings_b.as_str()) {
            (".", _) => (r.partner_a.clone(), "the first partner"),
            (_, ".") => (r.partner_b.clone(), "the second partner"),
            _ => continue,
        };
        let Some(gap) = gaps.get(&other) else {
            continue;
        };
        r.risk.push_str(ONE_PARTNER_NOT_ASSESSED);
        r.explanation.push_str(&format!(
            " {gene} was not fully assessed for {other}: {gap}. This is not evidence that {other} carries no \
             {gene} change; a change there could make this a shared gene."
        ));
        said.push(format!(
            "{} ({}): {role} not fully assessed: {gap}",
            r.gene, r.condition
        ));
    }
    said
}

/// The couple table as text: a header, then a line per row. A tab or a
/// newline inside a cell reads as a space.
pub fn table(rows: &[Row]) -> String {
    let mut out = TABLE_COLUMNS.join("\t");
    out.push('\n');
    for r in rows {
        let cells: Vec<String> = r
            .cells()
            .iter()
            .map(|c| c.replace(['\t', '\n'], " "))
            .collect();
        out.push_str(&cells.join("\t"));
        out.push('\n');
    }
    out
}

/// What the screen does not see, whatever the inputs.
fn residual() -> [String; 10] {
    [
        "Changes ClinVar does not list as pathogenic or likely pathogenic: a new loss-of-function change, or one \
         of uncertain significance, is not counted."
            .to_owned(),
        "Genes outside the carrier list (assets/carrier_genes.tsv).".to_owned(),
        "SMN1 silent carriers: two copies on one chromosome and none on the other read as two copies.".to_owned(),
        "Changes in genes with a near-identical copy (HBA1 and HBA2, CYP21A2, GBA1, SMN1): short reads place them \
         poorly, and a gene conversion is not seen. A deletion there counts only when Delly calls it; for CYP21A2, \
         step 35's table (--cyp21a2) adds the 30 kb chimeric deletion and conversions at six of its pseudogene \
         variant sites, nothing else."
            .to_owned(),
        "Repeat expansions other than FMR1 and FXN, and the exact size of a long FMR1 or FXN allele: short reads \
         do not span it."
            .to_owned(),
        format!(
            "Deletions Delly does not call, deletions longer than {DEPTH_MIN} bp that read depth (Delly's RDCN) does \
             not confirm, duplications, inversions and insertions."
        ),
        format!(
            "Delly deletions shorter than {SV_MIN_SIZE} bp: they count only when the small-variant caller also calls \
             them and ClinVar lists them, so one it misses is missed here."
        ),
        format!(
            "With AnnotSV's benign set, a deletion that matches a common one there (1% or more, {}% reciprocal \
             overlap) is not counted. A pathogenic deletion at the same place as a common one is missed, also a \
             common one. Deletions over HBA1 and HBA2 are kept. Step 35 counts the alpha-globin genes.",
            crate::findings::COMMON_OVERLAP_PERCENT
        ),
        "Low-level mosaicism, and whether two changes of one person in one gene sit on the same copy.".to_owned(),
        "A variant both partners inherited from a common ancestor: partners who are related, or who come from \
         the same small community, can share one that is rare, private to the family or of uncertain \
         significance, and only ClinVar's pathogenic and likely pathogenic changes in the listed genes count \
         here. For partners who are second cousins or closer, ACMG suggests broader carrier testing (its tier \
         4, near the whole exome) than this screen of listed genes."
            .to_owned(),
    ]
}

const COUNSEL: &str = "This is a screen, not a diagnosis, and not medical advice. Before acting on a result, or on \
its absence, see a genetic counsellor: a clinical carrier test confirms a finding, and the counsellor can say what a \
negative screen leaves out for your ancestry.";

/// What was read for one partner, for the report's table.
#[derive(Debug, Clone, Default)]
pub struct Assessed {
    pub clinvar: String,
    pub delly: String,
    pub smn: String,
    pub eh: String,
    /// "not assessed (why)" when FMR1 was not looked at, else empty.
    pub fmr1: String,
}

/// Everything the report of one couple says.
pub struct Report<'a> {
    pub a: &'a str,
    pub b: &'a str,
    pub sexes: &'a HashMap<String, Option<String>>,
    pub rows: &'a [Row],
    pub assessed: &'a HashMap<String, Assessed>,
    pub gaps: &'a [String],
    pub genes: usize,
    pub common: &'a str,
    pub cn: &'a [String],
    pub shared_cn: &'a [SharedCn],
    /// One line per partner with an FMR1 allele in or possibly in the
    /// intermediate range, paired with whether the intermediate band is confirmed.
    pub fmr1_intermediate: &'a [(String, bool)],
    /// The note for partners who are related ([`crate::related`]), or None.
    pub ancestry: Option<&'a str>,
    /// The relatedness somalier measured for the two, or None.
    pub relatedness: Option<&'a crate::related::Measured>,
}

impl Report<'_> {
    fn section(&self, out: &mut Vec<String>, title: &str, keep: Outcome, none: &str) {
        self.section_with(out, title, None, keep, none);
    }

    /// [`Self::section`] with the line `lead` under the heading.
    fn section_with(
        &self,
        out: &mut Vec<String>,
        title: &str,
        lead: Option<&str>,
        keep: Outcome,
        none: &str,
    ) {
        out.push(format!("## {title}"));
        out.push(String::new());
        if let Some(lead) = lead {
            out.push(lead.to_owned());
            out.push(String::new());
        }
        let sel: Vec<&Row> = self.rows.iter().filter(|r| r.outcome == keep).collect();
        if sel.is_empty() {
            out.push(none.to_owned());
            out.push(String::new());
            return;
        }
        for r in sel {
            out.push(format!(
                "- **{}** ({}; {}): {}",
                r.gene, r.condition, r.lists, r.risk
            ));
            for (p, f) in [(&r.partner_a, &r.findings_a), (&r.partner_b, &r.findings_b)] {
                if f != "." {
                    out.push(format!("  - {p}: {f}"));
                }
            }
            out.push(format!("  - {}", r.explanation));
        }
        out.push(String::new());
    }

    /// The report as Markdown.
    pub fn markdown(&self) -> String {
        let sx = |s: &str| {
            self.sexes
                .get(s)
                .and_then(|x| x.as_deref())
                .unwrap_or("sex unknown")
                .to_owned()
        };
        let (a, b) = (self.a, self.b);
        let mut out = vec![
            format!("# Couple carrier screen: {a} and {b}"),
            String::new(),
            format!(
                "{a} ({}) and {b} ({}), partners in the pedigree. The screen covers {} genes of autosomal \
                 recessive and X-linked conditions (assets/carrier_genes.tsv: the ACMG and ACOG carrier screening \
                 genes and the recessive and X-linked genes of Orphanet).",
                sx(a),
                sx(b),
                self.genes
            ),
            String::new(),
        ];
        if let Some(note) = self.ancestry {
            out.push(note.to_owned());
            out.push(String::new());
        }
        out.push(COUNSEL.to_owned());
        out.push(String::new());
        let shared_none = if self.shared_cn.is_empty() {
            "No listed non-X-linked gene has findings in both partners."
        } else {
            "No listed non-X-linked gene has findings in both partners in the gene table. See the read-depth candidates below."
        };
        let mut shared_title = "Shared findings in non-X-linked genes".to_owned();
        if let Some(close) = self.relatedness.and_then(|m| m.close.as_ref()) {
            shared_title += &format!(" (related partners: {close})");
        }
        self.section_with(
            &mut out,
            &shared_title,
            self.relatedness.map(|m| m.line.as_str()),
            Outcome::Shared,
            shared_none,
        );
        for (held, head) in [
            (
                false,
                "Possible shared risk from read depth (step 35's carrier deletion alleles, not in the gene table):",
            ),
            (
                true,
                "For clinical review, not counted as a possible shared risk (step 35's carrier deletion alleles, not in the gene table):",
            ),
        ] {
            let mut pairs = self.shared_cn.iter().filter(|x| x.held == held).peekable();
            if pairs.peek().is_some() {
                out.push(head.to_owned());
                out.push(String::new());
                out.extend(pairs.map(|x| format!("- {}", x.text)));
                out.push(String::new());
            }
        }
        // An empty X-linked list says only that the inputs screened hold no
        // qualifying finding; name the X-linked checks a partner lacks.
        let mut x_none = "No qualifying X-linked finding in the inputs screened.".to_owned();
        let lacking: Vec<String> = [a, b]
            .into_iter()
            .flat_map(|s| {
                let x = &self.assessed[s];
                [("FMR1 repeats", &x.fmr1), ("deletions", &x.delly)]
                    .into_iter()
                    .filter_map(move |(what, v)| {
                        v.strip_prefix("not assessed ")
                            .map(|why| format!("{what} of {s} {why}"))
                    })
            })
            .collect();
        if !lacking.is_empty() {
            x_none.push_str(&format!(
                " Not assessed: {} (see What was assessed).",
                lacking.join("; ")
            ));
        }
        self.section(&mut out, "X-linked findings", Outcome::XLinked, &x_none);
        if !self.fmr1_intermediate.is_empty() {
            let all_confirmed = self.fmr1_intermediate.iter().all(|(_, c)| *c);
            let any_confirmed = self.fmr1_intermediate.iter().any(|(_, c)| *c);
            let heading = if all_confirmed {
                "FMR1 repeats in the intermediate range (45–54 CGG), not counted as findings:"
            } else if any_confirmed {
                "FMR1 repeats in or possibly in the intermediate range (45–54 CGG), not counted as findings:"
            } else {
                "FMR1 repeats possibly in the intermediate range (45–54 CGG), not counted as findings:"
            };
            out.push(heading.to_owned());
            out.push(String::new());
            out.extend(self.fmr1_intermediate.iter().map(|(x, _)| format!("- {x}")));
            out.push(String::new());
        }
        self.section(
            &mut out,
            "Genes with findings in one partner",
            Outcome::OnePartner,
            "None.",
        );
        if self.rows.iter().any(|r| r.outcome == Outcome::Unresolved) {
            self.section(
                &mut out,
                "Unresolved findings, not counted as a change",
                Outcome::Unresolved,
                "None.",
            );
        }
        if !self.cn.is_empty() {
            out.push(
                "## Carrier deletion alleles and AZF regions (read depth, step 35)".to_owned(),
            );
            out.push(String::new());
            out.push(
                "Each allele is present, absent or not assessable from the read depth over it. A present deletion \
                 needs a clinical test. The AZF regions are read on a male partner only. The three beta-globin rows \
                 overlap: the Sicilian deletion covers both HBB rows, and the 619 bp and exon 3 rows share 487 bp, \
                 so one deletion can read as present on two or three of them; only a clinical test tells which \
                 allele it is."
                    .to_owned(),
            );
            out.push(String::new());
            out.extend(self.cn.iter().cloned());
            out.push(String::new());
        }
        out.push("## What was assessed".to_owned());
        out.push(String::new());
        out.push(
            "| Partner | ClinVar hits (in listed genes / all) | Deletions | SMN1 | FMR1 and FXN repeats |".to_owned(),
        );
        out.push("|---|---|---|---|---|".to_owned());
        for s in [a, b] {
            let x = &self.assessed[s];
            out.push(format!(
                "| {s} | {} | {} | {} | {} |",
                x.clinvar, x.delly, x.smn, x.eh
            ));
        }
        out.push(String::new());
        out.push(format!(
            "Deletions shorter than {SV_MIN_SIZE} bp are left to the small-variant caller. Common deletions: {}.",
            self.common
        ));
        out.push(String::new());
        out.push("## What this screen does not see".to_owned());
        out.push(String::new());
        out.extend(
            self.gaps
                .iter()
                .cloned()
                .chain(residual())
                .map(|g| format!("- {g}")),
        );
        out.push(String::new());
        out.push(
            "A result without shared findings leaves residual risk for the screened conditions."
                .to_owned(),
        );
        out.push(String::new());
        out.join("\n")
    }
}
