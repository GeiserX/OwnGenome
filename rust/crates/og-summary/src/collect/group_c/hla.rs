//! Step 08 (T1K): the HLA alleles per gene with their qualities, the
//! candidate cap, the HFE label, the coeliac DQ haplotypes and the table
//! alleles marked present or absent; OptiType's concordance and the KIR
//! pass when they ran. The rules are docs/08-hla-typing.md's "What the
//! report derives".

use super::util::{Obj, base, bin_rows, count, key_error, lines, s, strs, table};
use super::{Ctx, Out};
use og_steps::pgx_rules::{Allele, HLA_GENES, pharmcat_ambiguity, same_t1k_evidence};
use pycompat::json::Value;
use sha2::{Digest, Sha256};
use std::collections::HashMap;

/// A quality-0 allele with more candidates than this is "no confident call".
pub const MAX_CANDIDATES: usize = 3;
const HFE_LABEL: &str = "T1K sequence allele, not the HFE C282Y/H63D genotype: that genotype comes from the variant calls (ClinVar section)";

/// One gene's row of T1K's genotype table.
#[derive(Debug, Clone)]
pub struct Locus {
    pub gene: String,
    pub alleles: Vec<String>,
    pub quality: Vec<String>,
    pub low_confidence: bool,
    pub candidates: Vec<usize>,
    pub one_allele_type: bool,
    conflicting_t1k_rows: bool,
    /// One of T1K's allele fields, as T1K wrote it, holds a candidate
    /// that is no allele name of this gene (`og_steps::pgx_rules::hla_slot`).
    no_allele_name: bool,
    /// Step 36's decision for this gene: passed to PharmCAT, and why.
    step36: Option<(bool, String)>,
}

/// Step 36's reason for one T1K allele without OptiType.
const ONE_ALLELE: &str = "T1K reports one allele: homozygous or a missing second copy";

impl Locus {
    /// Step 36's T1K rules: HLA-A or HLA-B is not passed to PharmCAT when
    /// an allele has quality 0 or below, or when its tied candidates or an
    /// expression suffix leave an allele PharmCAT acts on uncertain
    /// ([`pharmcat_ambiguity`]).
    fn withheld_from_pharmcat(&self) -> bool {
        if !HLA_GENES.contains(&self.gene.as_str()) {
            return false;
        }
        let names: Vec<String> = self
            .alleles
            .iter()
            .map(|a| {
                candidates(a)
                    .iter()
                    .map(|c| format!("HLA-{c}"))
                    .collect::<Vec<_>>()
                    .join(",")
            })
            .collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        self.conflicting_t1k_rows
            || self.low_confidence
            || self.no_allele_name
            || pharmcat_ambiguity(&self.gene, &names).is_some()
            || self.other_reason().is_some()
    }

    /// Why step 36 withholds HLA-A or HLA-B when T1K's call itself is
    /// clear: its own row says so, or, without its table, T1K reports one
    /// allele (step 36 passes that only when OptiType calls two copies).
    fn other_reason(&self) -> Option<String> {
        if !HLA_GENES.contains(&self.gene.as_str()) {
            return None;
        }
        match &self.step36 {
            Some((false, why)) if why.trim().is_empty() => {
                Some("withheld by step 36 (no reason given)".to_owned())
            }
            Some((false, why)) => Some(why.clone()),
            Some((true, _)) => None,
            None if self.alleles.len() == 1 => Some(ONE_ALLELE.to_owned()),
            None => None,
        }
    }

    fn json(&self) -> Value {
        let mut o = Obj::new()
            .set("gene", s(&self.gene))
            .set("alleles", strs(&self.alleles))
            .set("quality", strs(&self.quality))
            .set("low_confidence", Value::Bool(self.low_confidence))
            .set(
                "withheld_from_pharmcat",
                Value::Bool(self.withheld_from_pharmcat()),
            )
            .set(
                "candidates",
                Value::Array(self.candidates.iter().map(|n| count(*n)).collect()),
            )
            .set("one_allele_type", Value::Bool(self.one_allele_type));
        if let Some(why) = self.other_reason() {
            o.put("pharmcat_reason", s(&why));
        }
        if self.conflicting_t1k_rows {
            o.put("conflicting_t1k_rows", Value::Bool(true));
        }
        if name(&self.gene) == "HFE" {
            o.put("label", s(HFE_LABEL));
        }
        o.val()
    }
}

/// T1K's quality as a number; one that is not a finite number counts as -1:
/// step 36 withholds its gene too.
pub fn quality(q: &str) -> f64 {
    pycompat::num::parse_float(q)
        .ok()
        .filter(|q| q.is_finite())
        .unwrap_or(-1.0)
}

/// `HLA-DQB1*02:01:01` or `DQB1*02:01:01` is `DQB1*02:01:01`.
fn name(x: &str) -> &str {
    let x = pycompat::num::py_strip(x);
    x.strip_prefix("HLA-").unwrap_or(x)
}

/// T1K's allele field: one allele, or equally likely candidates separated
/// by commas.
fn candidates(allele: &str) -> Vec<&str> {
    allele
        .split(',')
        .map(name)
        .filter(|a| !a.is_empty())
        .collect()
}

/// The alleles and their qualities of columns 3 and 6 (`.` is no allele).
fn alleles(c: &[&str], skip_empty: bool) -> (Vec<String>, Vec<String>) {
    let (mut a, mut q) = (Vec::new(), Vec::new());
    for i in [2, 5] {
        let x = c.get(i).copied().unwrap_or("");
        if (skip_empty && x.is_empty()) || x == "." || x.is_empty() {
            continue;
        }
        a.push(x.to_owned());
        q.push(c.get(i + 2).copied().unwrap_or("").to_owned());
    }
    (a, q)
}

/// One locus with the candidate cap, the candidate counts and whether T1K
/// typed one allele.
fn locus(gene: &str, alleles: Vec<String>, quals: Vec<String>, n_diff: &str) -> Locus {
    // Step 36's rule: an allele quality of 0 or below withholds the gene.
    let low = quals.iter().any(|q| quality(q) <= 0.0);
    let mut counts = Vec::new();
    let mut kept = Vec::new();
    // Asked of T1K's whole fields, before a long tie is cut below.
    let no_allele_name = alleles
        .iter()
        .any(|a| og_steps::pgx_rules::hla_slot(gene, a).is_none());
    for (i, a) in alleles.iter().enumerate() {
        let q = quals.get(i).map_or("", String::as_str);
        let cands = candidates(a);
        counts.push(cands.len());
        kept.push(if quality(q) <= 0.0 && cands.len() > MAX_CANDIDATES {
            cands[..MAX_CANDIDATES].join(",")
        } else {
            a.clone()
        });
    }
    let one = pycompat::num::py_strip(n_diff) == "1" && kept.len() == 1;
    Locus {
        gene: gene.to_owned(),
        alleles: kept,
        quality: quals,
        low_confidence: low,
        candidates: counts,
        one_allele_type: one,
        conflicting_t1k_rows: false,
        no_allele_name,
        step36: None,
    }
}

/// `yes` when every candidate of the allele is in the group, `no` when
/// none is, `mixed` when only some are.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Match {
    Yes,
    No,
    Mixed,
}

/// Whether an allele name has fewer fields than the group and fits it as
/// far as it goes (`B*57` for `B*57:01`): it may be the group or another
/// subtype.
fn fewer_fields(name: &str, group: &str) -> bool {
    group.starts_with(&format!("{name}:"))
}

/// How T1K's allele field stands to the group, by the one rule step 36
/// and the export read an allele with (`og_steps::pgx_rules::hla_slot_match`).
/// A candidate in the group counts only when it is expressed: a null form
/// of a group (`B*57:01N` or `B*57:01:01N` for `B*57:01`) makes the allele
/// uncertain. So does a candidate typed to fewer fields than the group,
/// and a field with a candidate that is no allele name of the gene
/// (`B*?`, `B*57:xx`, `B*57:1`, a `C` allele in the row of `B`).
fn matches(allele: &str, group: &str) -> Match {
    use og_steps::pgx_rules::{HlaMatch, hla_slot_match};
    match hla_slot_match(allele, group) {
        HlaMatch::Yes => Match::Yes,
        HlaMatch::No => Match::No,
        HlaMatch::Mixed => Match::Mixed,
    }
}

/// An observed allele can establish presence. T1K's single-allele
/// output can also mean a missing second copy, so it cannot establish absence.
fn carries(l: &Locus, group: &str) -> Match {
    let m: Vec<Match> = l.alleles.iter().map(|a| matches(a, group)).collect();
    if m.contains(&Match::Yes) {
        Match::Yes
    } else if m.contains(&Match::Mixed) || l.alleles.len() < 2 {
        Match::Mixed
    } else {
        Match::No
    }
}

/// Subtypes of a one-field table group for which the group's association
/// was not found in the populations studied, with the study.
const SUBTYPE_EXCEPTIONS: &[(&str, &str)] = &[
    ("B*27:06", "L\u{f3}pez-Larrea 1995, Tissue Antigens"),
    ("B*27:09", "D'Amato 1995, Eur J Immunol"),
];

/// The expressed two-field subtypes of a one-field group that the locus's
/// calls name, ties included.
fn subtypes(l: &Locus, group: &str) -> Vec<String> {
    let Some(group) = og_steps::pgx_rules::HlaName::parse(group) else {
        return Vec::new();
    };
    let mut out: Vec<String> = l
        .alleles
        .iter()
        .filter_map(|a| og_steps::pgx_rules::hla_slot(&l.gene, a))
        .flatten()
        .filter(|n| {
            n.fields.len() >= 2
                && n.fields.starts_with(&group.fields)
                && n.suffix.is_none_or(|s| s == 'L')
        })
        .map(|n| format!("{}*{}:{}", n.locus, n.fields[0], n.fields[1]))
        .collect();
    out.sort();
    out.dedup();
    out
}

/// Why a usable locus leaves a table allele uncertain, when T1K reported
/// one allele type there: that is a homozygote or a copy T1K did not
/// detect, so a group the one allele does not match is not ruled out. A
/// tied or null candidate of the one allele that fits the group is named
/// too. Empty for a locus with two alleles.
fn one_allele_reason(l: &Locus, group: &str) -> String {
    if l.alleles.len() != 1 {
        return String::new();
    }
    let one = "T1K reported one allele type: homozygous, or a second copy not detected";
    if matches(&l.alleles[0], group) == Match::Mixed {
        format!("tied candidates or a null or questionable-expression form fit; {one}")
    } else {
        one.to_owned()
    }
}

/// A table allele at a locus held back as low confidence, judged on the
/// alleles T1K typed with a finite quality above 0 (T1K's authors say to ignore an
/// allele of quality 0 or below, not the gene). One such allele of the
/// group is present: one copy is enough for a drug-risk allele. Otherwise
/// the weak allele leaves the group uncertain. The locus comes back with
/// those alleles only, so a subtype is named from them alone. None when no
/// allele has a finite quality above 0.
fn confident_alleles(l: &Locus, group: &str) -> Option<(&'static str, Locus)> {
    let mut good = l.clone();
    (good.alleles, good.quality) = l
        .alleles
        .iter()
        .cloned()
        .zip(l.quality.iter().cloned())
        .filter(|(_, q)| quality(q) > 0.0)
        .unzip();
    if good.alleles.is_empty() {
        return None;
    }
    let present = good.alleles.iter().any(|a| matches(a, group) == Match::Yes);
    Some((if present { "present" } else { "uncertain" }, good))
}

fn both(a: Match, b: Match) -> &'static str {
    if a == Match::Yes && b == Match::Yes {
        "present"
    } else if a == Match::No || b == Match::No {
        "absent"
    } else {
        "uncertain"
    }
}

/// Why a locus with a text that is no allele name rules no allele out.
const NO_ALLELE_NAME: &str = "T1K gives a text that is no HLA allele name of this gene";
/// The end of every reason T1K's pair alone shows no allele to be absent.
const TAIL: &str = "T1K's call alone does not rule this allele out";
/// Step 36's reason for a gene the two callers type differently.
const DISAGREE: &str = "T1K and OptiType disagree";
/// Step 08's note for a difference that is only T1K's expression suffix.
const SUFFIX_ONLY: &str = "T1K's call has an expression suffix";

/// The genes at which OptiType types another pair than T1K, by step 36's
/// row or by step 08's comparison, with why T1K's pair alone then does not
/// show that a table allele is absent: either caller may be the one that
/// is right. A difference of an expression suffix alone is none.
fn disputed(loci: &[Locus], optitype: Option<&Value>) -> HashMap<String, String> {
    let mut out = HashMap::new();
    for l in loci {
        if let Some((false, why)) = &l.step36
            && why.starts_with(DISAGREE)
        {
            out.insert(
                name(&l.gene).to_owned(),
                format!("{DISAGREE} at two fields; {TAIL}"),
            );
        } else if let Some((false, why)) = &l.step36
            && [ROWS_DIFFER, ROW_DAMAGED, TABLE_UNREADABLE].contains(&why.as_str())
        {
            // One of the rows may be the one that says the callers
            // disagree, and a damaged row or table may have held that
            // reason: nothing here shows that they agree.
            out.insert(name(&l.gene).to_owned(), format!("{why}; {TAIL}"));
        } else if let Some((false, why)) = &l.step36
            && !og_steps::pgx_rules::hla_reason_keeps_t1k_pair(why)
        {
            // Step 36 withholds the gene for a reason that is not one of
            // those T1K's own table shows here (an allele that is no
            // allele name, a reason this reader does not know, or none).
            // The pair may be the thing step 36 does not trust, so it
            // rules no allele out. An allele T1K did type stays present.
            let why = match why.trim() {
                "" => "step 36 withholds this gene and gives no reason".to_owned(),
                why => format!("step 36 withholds this gene ({why})"),
            };
            out.insert(name(&l.gene).to_owned(), format!("{why}; {TAIL}"));
        }
        // With any row of step 36 or with none: a text in the place of an
        // allele that is no allele name of the gene (`HLA-B*?`,
        // `HLA-B*57:xx`, `HLA-B*57:1`, a `C` allele) says nothing of the
        // copy it stands for.
        if l.no_allele_name {
            out.entry(name(&l.gene).to_owned())
                .or_insert_with(|| format!("{NO_ALLELE_NAME}; {TAIL}"));
        }
    }
    let genes = match optitype {
        Some(Value::Object(o)) => match o.get("genes") {
            Some(Value::Array(genes)) => genes.as_slice(),
            _ => &[],
        },
        _ => &[],
    };
    for g in genes {
        let text = |k: &str| match g {
            Value::Object(g) => match g.get(k) {
                Some(Value::Str(t)) => t.as_str(),
                _ => "",
            },
            _ => "",
        };
        if text("agree") != "no" || text("note").starts_with(SUFFIX_ONLY) {
            continue;
        }
        let other = match text("optitype") {
            "" => String::new(),
            pair => format!(" (OptiType calls {pair})"),
        };
        out.insert(
            name(text("gene")).to_owned(),
            format!("{DISAGREE} at two fields{other}; {TAIL}"),
        );
    }
    out
}

/// What two copies of one half of DQ2.5 say about its phase: with two
/// DQA1*05 copies every DQB1*02 copy shares a chromosome with one, and the
/// same the other way round. The caller has both halves present, so two
/// copies of one half are enough: when the dose of the other half is not
/// known (its gene has one reported allele, which may be two copies or a
/// missed second one), at least one copy of it is still in cis. `None` for
/// one copy of each, or with neither dose at two: the genotype then forces
/// nothing.
fn forced_cis(dqa1_05: Option<usize>, dqb1_02: Option<usize>) -> Option<&'static str> {
    match (dqa1_05, dqb1_02) {
        (Some(2), Some(2)) => Some("cis on both chromosomes (two DQA1*05 and two DQB1*02 copies)"),
        (Some(2), Some(1)) => {
            Some("cis (two DQA1*05 copies, so the DQB1*02 copy shares a chromosome with one)")
        }
        (Some(1), Some(2)) => {
            Some("cis (two DQB1*02 copies, so the DQA1*05 copy shares a chromosome with one)")
        }
        (Some(2), None) => Some(
            "cis for at least one copy (two DQA1*05 copies, so every DQB1*02 copy shares a chromosome with one; the number of DQB1*02 copies is not known)",
        ),
        (None, Some(2)) => Some(
            "cis for at least one copy (two DQB1*02 copies, so every DQA1*05 copy shares a chromosome with one; the number of DQA1*05 copies is not known)",
        ),
        _ => None,
    }
}

/// The DQ haplotypes, the DQB1*02 and DQA1*05 doses and each table allele
/// present or absent. `disputed`: the genes of [`disputed`].
fn derived(
    loci: &[Locus],
    table: &[indexmap::IndexMap<String, String>],
    disputed: &HashMap<String, String>,
) -> Result<Value, String> {
    let mut by: indexmap::IndexMap<&str, &Locus> = indexmap::IndexMap::new();
    for l in loci {
        by.entry(name(&l.gene)).or_insert(l);
    }
    let usable = |gene: &str| -> (Option<&Locus>, String) {
        match by.get(gene) {
            Some(l) if l.conflicting_t1k_rows => {
                (None, format!("HLA-{gene} has conflicting T1K rows"))
            }
            Some(l) if !l.alleles.is_empty() => {
                if l.low_confidence {
                    (None, format!("HLA-{gene} low confidence"))
                } else {
                    (Some(*l), String::new())
                }
            }
            _ => (None, format!("HLA-{gene} not typed")),
        }
    };
    let (dqa, ra) = usable("DQA1");
    let (dqb, rb) = usable("DQB1");
    let reason = [ra, rb]
        .into_iter()
        .filter(|r| !r.is_empty())
        .collect::<Vec<_>>()
        .join("; ");
    let mut co = Obj::new()
        .set("status", s("not_determined"))
        .set("reason", s(&reason))
        .set("dq2_5", Value::Null)
        .set("dq2_5_phase", Value::Null)
        .set("dq2_2", Value::Null)
        .set("dq8", Value::Null);
    // The copies of each half of DQ2.5. A DQ2/DQ8-negative coeliac patient
    // almost always carries one half (Karell 2003), so both doses are shown.
    let mut doses: HashMap<&str, usize> = HashMap::new();
    for (l, group, key) in [
        (dqb, "DQB1*02", "dqb1_02_dose"),
        (dqa, "DQA1*05", "dqa1_05_dose"),
    ] {
        co.put(key, Value::Null);
        if let Some(l) = l.filter(|l| l.alleles.len() == 2) {
            let m: Vec<Match> = l.alleles.iter().map(|a| matches(a, group)).collect();
            if !m.contains(&Match::Mixed) {
                let n = m.iter().filter(|x| **x == Match::Yes).count();
                co.put(key, count(n));
                doses.insert(key, n);
            }
        }
    }
    // Whether DQA1*05 is there, by the allele-group rule of the DQ lines:
    // one reported DQA1*05 allele shows it even when the dose stays unknown.
    co.put(
        "dqa1_05",
        match dqa.map(|l| carries(l, "DQA1*05")) {
            Some(Match::Yes) => s("present"),
            Some(Match::No) => s("absent"),
            Some(Match::Mixed) => s("uncertain"),
            None => Value::Null,
        },
    );
    if let (Some(dqa), Some(dqb)) = (dqa, dqb) {
        co.put("status", s("derived"));
        co.put("reason", s(""));
        let dq25 = both(carries(dqa, "DQA1*05"), carries(dqb, "DQB1*02"));
        co.put("dq2_5", s(dq25));
        co.put(
            "dq2_2",
            s(both(carries(dqa, "DQA1*02"), carries(dqb, "DQB1*02"))),
        );
        co.put(
            "dq8",
            s(both(carries(dqa, "DQA1*03"), carries(dqb, "DQB1*03:02"))),
        );
        if dq25 == "present" {
            // Two copies of one half settle the phase by themselves. DRB1*03
            // is a hint only for one copy of each: it travels with the cis
            // haplotype, and says nothing against a genotype that forces cis.
            let forced = forced_cis(
                doses.get("dqa1_05_dose").copied(),
                doses.get("dqb1_02_dose").copied(),
            );
            let phase = match forced {
                Some(cis) => cis.to_owned(),
                None => {
                    let (drb1, why) = usable("DRB1");
                    match drb1.map(|l| carries(l, "DRB1*03")) {
                        Some(Match::Yes) => "likely cis (DRB1*03 present)".to_owned(),
                        Some(Match::No) => "possible trans (no DRB1*03)".to_owned(),
                        _ => format!(
                            "phase unknown ({})",
                            if why.is_empty() {
                                "DRB1*03 uncertain"
                            } else {
                                &why
                            }
                        ),
                    }
                }
            };
            co.put("dq2_5_phase", s(&phase));
        }
    }
    let mut alleles = Vec::new();
    for r in table {
        let cell = |k: &str| r.get(k).cloned().ok_or_else(|| key_error(k));
        let allele = cell("allele")?;
        let gene = allele.split('*').next().unwrap_or_default();
        let (l, mut why) = usable(gene);
        let mut state = match l.map(|l| carries(l, &allele)) {
            Some(Match::Yes) => "present",
            Some(Match::No) => "absent",
            Some(Match::Mixed) => "uncertain",
            None => "not_determined",
        };
        let mut typed = l.cloned();
        if let Some(weak) = by
            .get(gene)
            .filter(|l| l.low_confidence && !l.conflicting_t1k_rows)
            && let Some((judged, good)) = confident_alleles(weak, &allele)
        {
            state = judged;
            typed = Some(good);
            // The weak partner's own quality: 0, below 0, or none at all.
            let weak_quality = weak
                .quality
                .iter()
                .map(|q| pycompat::num::py_strip(q))
                .find(|q| quality(q) <= 0.0)
                .unwrap_or_default();
            why = if weak_quality.is_empty() {
                format!("other HLA-{gene} allele low confidence (no T1K quality)")
            } else {
                format!("other HLA-{gene} allele low confidence (T1K quality {weak_quality})")
            };
        }
        // An allele on limited evidence (the other HLA-B75 alleles with
        // carbamazepine) is listed only when T1K may have called it.
        if cell("kind")? == "drug-limited" && !matches!(state, "present" | "uncertain") {
            continue;
        }
        let mut why = match l {
            Some(l) if state == "uncertain" => one_allele_reason(l, &allele),
            _ => why,
        };
        if state == "uncertain"
            && why.is_empty()
            && let Some(short) = l.and_then(|l| {
                l.alleles
                    .iter()
                    .flat_map(|a| candidates(a))
                    .find(|c| fewer_fields(c, &allele))
            })
        {
            why = format!("T1K typed {short} to fewer fields than {allele}");
        }
        if state == "uncertain" && why.is_empty() && l.is_some_and(|l| l.no_allele_name) {
            why = format!("{NO_ALLELE_NAME}; {TAIL}");
        }
        // T1K's pair does not hold the allele, but the second caller types
        // another pair at this gene: not absent. This comes after the rule
        // for limited evidence, which lists an allele only when T1K itself
        // may have called it.
        if state == "absent"
            && let Some(dispute) = disputed.get(gene)
        {
            state = "uncertain";
            why = dispute.clone();
        }
        let association = cell("association")?;
        let mut row = Obj::new()
            .set("allele", s(&allele))
            .set("kind", s(&cell("kind")?))
            .set("association", s(&association))
            .set("pmids", s(&cell("pmids")?))
            .set("citation", s(&cell("citation")?))
            .set("state", s(state))
            .set("reason", s(&why));
        // A one-field group (B*27) names the subtype carried: its
        // association can differ by subtype.
        let subs = match &typed {
            Some(l) if !allele.contains(':') => subtypes(l, &allele),
            _ => Vec::new(),
        };
        if !subs.is_empty() {
            let notes: Vec<String> = SUBTYPE_EXCEPTIONS
                .iter()
                .filter(|(sub, _)| subs.iter().any(|c| c == sub))
                .map(|(sub, study)| {
                    format!(
                        "{sub} showed little or no association with {association} in the populations studied ({study})"
                    )
                })
                .collect();
            row.put(
                "subtypes",
                Value::Array(subs.iter().map(|c| s(c)).collect()),
            );
            if !notes.is_empty() {
                let mut note = notes.join("; ");
                // The exception is for the subtype typed: an unresolved
                // second allele can still be one that carries the association.
                if typed.as_ref().is_some_and(|l| l.alleles.len() == 1) {
                    note.push_str(&format!(
                        "; the other HLA-{gene} allele is unresolved and could be an associated {allele} subtype"
                    ));
                }
                row.put("subtype_note", s(&note));
            }
        }
        // A common allele of a rare condition: how common, so a present
        // line does not read as a disease marker. An older table has no
        // such column.
        if let Some(context) = r.get("context").filter(|c| !c.trim().is_empty()) {
            row = row.set("context", s(context));
        }
        alleles.push(row.val());
    }
    Ok(Obj::new()
        .set("coeliac", co.val())
        .set("alleles", Value::Array(alleles))
        .val())
}

/// Why a gene is withheld when step 36's table holds rows of it that
/// differ.
const ROWS_DIFFER: &str = "step 36's table holds rows of this gene that differ";
/// Why a gene is withheld when a row of it in step 36's table is cut short
/// or holds a value step 36 never writes.
const ROW_DAMAGED: &str = "step 36's table holds a damaged row of this gene";
/// Why a gene is withheld when step 36's table cannot be read as a table.
const TABLE_UNREADABLE: &str = "step 36's table cannot be read";

/// Step 36's HLA rows: gene (`B`) to (passed to PharmCAT, reason).
///
/// The table is read by `og_pgx::tables::parse_consensus` and each gene is
/// judged by `og_pgx::sections::step36_row`, the parser and the rule the
/// export reads the table with, so the two give one answer for one table:
/// a quoted gene name is the gene, and a row cut short is a row of it.
/// Step 36 writes one whole row for a gene. Rows of a gene that differ
/// (one passes a result on and another holds it back, or they give other
/// results, other reasons or other evidence) are no result, whatever their
/// order: the gene is withheld for [`ROWS_DIFFER`]. One reason must not be
/// chosen over another by its place in the file, because only some reasons
/// say that the callers disagree. A damaged row is withheld for
/// [`ROW_DAMAGED`], and a table that cannot be read withholds both genes.
fn step36_rows(text: &str) -> std::collections::HashMap<String, (bool, String)> {
    use og_pgx::sections::{Step36, step36_row, step36_rows_of};
    let genes = HLA_GENES.iter().map(|gene| name(gene));
    // A table without one of these columns is not one of step 36's: it
    // says nothing of a gene, as before.
    let missing = og_pgx::tables::consensus_missing_columns(text);
    if ["Gene", "Outside_call", "Reason"]
        .iter()
        .any(|key| missing.contains(key))
    {
        return Default::default();
    }
    let Ok(rows) = og_pgx::tables::parse_consensus(text) else {
        return genes
            .map(|gene| (gene.to_owned(), (false, TABLE_UNREADABLE.to_owned())))
            .collect();
    };
    genes
        .filter_map(|gene| {
            let first = step36_rows_of(&rows, gene).next()?;
            let said = match step36_row(&rows, gene) {
                Step36::NoRow => return None,
                Step36::Conflict if step36_rows_of(&rows, gene).any(|r| r.malformed) => {
                    (false, ROW_DAMAGED.to_owned())
                }
                Step36::Conflict => (false, ROWS_DIFFER.to_owned()),
                Step36::Passed(_) | Step36::Withheld(_) => (first.passed, first.reason.clone()),
            };
            Some((gene.to_owned(), said))
        })
        .collect()
}

/// The first `#` line of a file step 08 wrote instead of a result.
fn first_comment(path: &str) -> Result<String, String> {
    Ok(lines(path)?
        .iter()
        .find(|l| l.starts_with('#'))
        .map(|l| pycompat::num::py_strip(l.trim_start_matches('#')).to_owned())
        .unwrap_or_default())
}

/// OptiType's concordance with T1K per class I gene, or why it did not run.
fn optitype(c: &Ctx<'_>) -> Result<Option<Value>, String> {
    let conc = c.find1(format!("hla_optitype/{}_hla_concordance.tsv", c.s()));
    let res = c.find1(format!("hla_optitype/{}_optitype_result.tsv", c.s()));
    let Some(conc) = conc else {
        let Some(res) = res else { return Ok(None) };
        let why = first_comment(&res.path)?;
        let why = if why.is_empty() {
            "no concordance table: step 08 did not compare the callers".to_owned()
        } else {
            why
        };
        return Ok(Some(
            Obj::new()
                .set("genes", Value::Array(Vec::new()))
                .set("reason", s(&why))
                .val(),
        ));
    };
    let mut genes = Vec::new();
    for r in table(&conc.path, false)?.rows {
        let cell = |k: &str| pycompat::num::py_strip(r.get(k).flatten().unwrap_or("")).to_owned();
        if !cell("Gene").is_empty() {
            genes.push(
                Obj::new()
                    .set("gene", s(&cell("Gene")))
                    .set("t1k", s(&cell("T1K")))
                    .set("optitype", s(&cell("OptiType")))
                    .set("agree", s(&cell("Agree")))
                    .set("note", s(&cell("Note")))
                    .val(),
            );
        }
    }
    let reason = if genes.is_empty() {
        "the concordance table has no rows"
    } else {
        ""
    };
    Ok(Some(
        Obj::new()
            .set("genes", Value::Array(genes))
            .set("reason", s(reason))
            .val(),
    ))
}

/// The genes a KIR genotype table gives a confident allele: an allele of
/// quality above 0. A gene row whose two allele cells are empty or `.` is
/// a gene T1K typed no allele for. A row whose alleles all have quality 0
/// or below holds only T1K's tied candidates, which the KIR section (`kir`)
/// marks low confidence: no call either. A `#` line is a note.
pub fn kir_typed_genes(path: &str) -> Result<std::collections::HashSet<String>, String> {
    Ok(lines(path)?
        .iter()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|c| {
            c.len() >= 3
                && !c[0].starts_with('#')
                && alleles(c, true).1.iter().any(|q| quality(q) > 0.0)
        })
        .map(|c| c[0].to_owned())
        .collect())
}

/// The same for the HLA genotype table, each gene as `HLA-<name>`. T1K writes
/// a row for each gene, so a file with no row at all is not its table.
pub fn hla_typed_genes(path: &str) -> Result<std::collections::HashSet<String>, String> {
    let mut rows = 0;
    let mut typed = std::collections::HashSet::new();
    for l in lines(path)? {
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() < 3 || c[0].starts_with('#') {
            continue;
        }
        rows += 1;
        if alleles(&c, true).1.iter().any(|q| quality(q) > 0.0) {
            typed.insert(format!("HLA-{}", name(c[0])));
        }
    }
    if rows == 0 {
        return Err(format!("{} has no gene row", base(path)));
    }
    Ok(typed)
}

/// The KIR pass: the genes T1K gave an allele, with each quality, and the
/// genes it gave none.
fn kir(c: &Ctx<'_>) -> Result<Option<Value>, String> {
    let s_ = c.s();
    let Some(p) = c.find(&[
        format!("kir_t1k/{s_}_kir_genotype.tsv"),
        format!("kir/{s_}_kir_genotype.tsv"),
    ]) else {
        return Ok(None);
    };
    let (mut typed, mut not_called) = (Vec::new(), Vec::new());
    for l in lines(&p.path)? {
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() < 3 || c[0].starts_with('#') {
            continue;
        }
        let (a, q) = alleles(&c, true);
        if a.is_empty() {
            not_called.push(c[0].to_owned());
        } else {
            // The HLA rule: an allele of quality 0 or below is not a
            // confident call, and its long candidate list is capped.
            let l = locus(c[0], a, q, "");
            let mut row = Obj::new()
                .set("gene", s(c[0]))
                .set("alleles", strs(&l.alleles))
                .set("quality", strs(&l.quality));
            if l.low_confidence {
                row.put("low_confidence", Value::Bool(true));
                row.put(
                    "candidates",
                    Value::Array(l.candidates.iter().map(|n| count(*n)).collect()),
                );
            }
            typed.push(row.val());
        }
    }
    let reason = if !typed.is_empty() || !not_called.is_empty() {
        String::new()
    } else {
        let why = first_comment(&p.path)?;
        if why.is_empty() {
            "the KIR genotype file has no gene rows".to_owned()
        } else {
            why
        }
    };
    Ok(Some(
        Obj::new()
            .set("typed", Value::Array(typed))
            .set("not_called", strs(&not_called))
            .set("reason", s(&reason))
            .val(),
    ))
}

/// `bin/hla_alleles.tsv`: in the tables folder ([`super::util::default_tables`]),
/// else in the `bin/` of the install root, the folder that holds the
/// assets the run reads. A binary outside the checkout falls back to a
/// relative `bin`, which only resolves from the repository root; the
/// assets folder (`--assets`) names the install root from any folder.
fn allele_table(c: &Ctx<'_>) -> String {
    let t = c.table("hla_alleles.tsv");
    if crate::is_file(&t) {
        return t;
    }
    std::path::Path::new(c.assets)
        .parent()
        .map(|root| root.join("bin").join("hla_alleles.tsv"))
        .filter(|p| p.is_file())
        .map_or(t, |p| p.display().to_string())
}

/// Recognize unresolved rows in a current summary and disagreements between
/// the duplicate genotype rows retained by older summaries.
pub fn saved_t1k_rows_conflict(loci: &[Value], gene: &str) -> bool {
    let mut first: Option<Vec<Allele>> = None;
    for row in loci {
        let Value::Object(fields) = row else { continue };
        if !matches!(fields.get("gene"), Some(Value::Str(recorded)) if name(recorded) == name(gene))
        {
            continue;
        }
        if fields.get("conflicting_t1k_rows") == Some(&Value::Bool(true)) {
            return true;
        }
        let evidence: Vec<_> = match fields.get("alleles") {
            Some(Value::Array(alleles)) => alleles
                .iter()
                .enumerate()
                .filter_map(|(i, allele)| {
                    let Value::Str(name) = allele else {
                        return None;
                    };
                    let q = match fields.get("quality") {
                        Some(Value::Array(values)) => match values.get(i) {
                            Some(Value::Str(value)) => quality(value),
                            Some(Value::Int(value)) => *value as f64,
                            Some(Value::Float(value)) => *value,
                            _ => -1.0,
                        },
                        _ => -1.0,
                    };
                    Some(Allele {
                        name: name.clone(),
                        quality: q,
                    })
                })
                .collect(),
            _ => Vec::new(),
        };
        if let Some(first) = &first {
            if !same_t1k_evidence(first, &evidence) {
                return true;
            }
        } else {
            first = Some(evidence);
        }
    }
    false
}

/// Step 08's T1K genotype table, the derived calls, and OptiType and KIR
/// when they ran.
pub fn hla(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find(&[
        format!("hla_t1k/{s_}_hla_genotype.tsv"),
        format!("hla/{s_}_hla_genotype.tsv"),
        "hla/*_hla_genotype.tsv".to_owned(),
    ]) else {
        return Ok(None);
    };
    let mut calls: indexmap::IndexMap<String, (Locus, Option<Vec<Allele>>)> =
        indexmap::IndexMap::new();
    for l in lines(&p.path)? {
        let c: Vec<&str> = l.split('\t').collect();
        if c.len() < 3 || c[0].starts_with('#') {
            continue;
        }
        let (a, q) = alleles(&c, false);
        let evidence: Vec<_> = a
            .iter()
            .zip(&q)
            .map(|(name, q)| Allele {
                name: name.clone(),
                quality: quality(q),
            })
            .collect();
        let gene = name(c[0]);
        if let Some((_, first)) = calls.get_mut(gene) {
            if first
                .as_ref()
                .is_some_and(|first| !same_t1k_evidence(first, &evidence))
            {
                *first = None;
            }
        } else {
            calls.insert(
                gene.to_owned(),
                (
                    locus(c[0], a, q, c.get(1).copied().unwrap_or("")),
                    Some(evidence),
                ),
            );
        }
    }
    let consensus = format!("pgx_consensus/{s_}_pgx_consensus.tsv");
    let found = c.find1(consensus);
    let step36 = found
        .as_ref()
        .and_then(|f| std::fs::read_to_string(&f.path).ok())
        .map(|t| step36_rows(&t))
        .unwrap_or_default();
    let loci: Vec<_> = calls
        .into_values()
        .map(|(mut row, evidence)| {
            if evidence.is_none() {
                row = locus(&row.gene, Vec::new(), Vec::new(), "");
                row.conflicting_t1k_rows = true;
            }
            row.step36 = step36.get(name(&row.gene)).cloned();
            row
        })
        .collect();
    let table = bin_rows(&allele_table(c))?;
    let optitype = optitype(c)?;
    let disputed = disputed(&loci, optitype.as_ref());
    let mut out = Obj::new()
        .set("loci", Value::Array(loci.iter().map(Locus::json).collect()))
        .set("derived", derived(&loci, &table, &disputed)?);
    if let Some(o) = optitype {
        out.put("optitype", o);
    }
    if let Some(k) = kir(c)? {
        out.put("kir", k);
    }
    // Bind any later marker inference to the consensus present when this
    // summary captured the HLA typing and caller comparison.
    if let Some(found) = found
        && let Ok(contents) = std::fs::read(found.path)
    {
        let digest: String = Sha256::digest(contents)
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect();
        out.put("step36_sha256", s(&digest));
    }
    Ok(Some((p, out.val())))
}

#[cfg(test)]
mod tests {
    use super::super::super::{Group, Input, collect};
    use crate::testutil::Dir;
    use pycompat::json::Value;

    const REPO_TABLE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin/hla_alleles.tsv");

    /// Group c of folder `d`, its install root `d` (`d/assets`, `d/bin`),
    /// with the tables folder a binary outside the checkout falls back to:
    /// `bin`, relative, which the test's working folder (the crate) lacks.
    fn hla(d: &Dir, genotype: &str) -> Value {
        d.put("bin/hla_alleles.tsv", std::fs::read(REPO_TABLE).unwrap());
        d.put("assets/.keep", "");
        d.put("S/hla_t1k/S_hla_genotype.tsv", genotype);
        let input = Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: d.path("assets"),
            group: Group::C,
            tables: "bin".into(),
        };
        assert!(!std::path::Path::new("bin/hla_alleles.tsv").exists());
        let v = collect(&input).unwrap().to_json();
        let Value::Object(m) = v else { panic!() };
        let Some(Value::Object(s)) = m.get("sections") else {
            panic!()
        };
        s.get("hla").unwrap().clone()
    }

    fn get<'a>(v: &'a Value, k: &str) -> &'a Value {
        match v {
            Value::Object(m) => m.get(k).unwrap_or_else(|| panic!("no {k} in {v:?}")),
            _ => panic!("{k} of {v:?}"),
        }
    }

    #[test]
    fn a_conflicting_duplicate_t1k_locus_stays_unresolved_in_the_summary() {
        let d = Dir::new("hla-duplicate-summary");
        let first = "HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t60\n";
        let last = "HLA-B\t2\tHLA-B*57:01:01\t10\t60\tHLA-B*08:01:01\t9\t60\n";
        let b57_state = |genotype: &str| {
            let section = hla(&d, genotype);
            let rows = list(get(get(get(&section, "data"), "derived"), "alleles"));
            let marker = rows
                .iter()
                .find(|r| get(r, "allele") == &super::s("B*57:01"))
                .unwrap();
            get(marker, "state").clone()
        };
        assert_eq!(b57_state(&format!("{last}{last}")), super::s("present"));
        assert_eq!(
            b57_state(&format!("{first}{last}")),
            super::s("not_determined")
        );
        assert_eq!(
            b57_state(&format!("{last}{first}")),
            super::s("not_determined")
        );
    }

    /// At a low-confidence locus the call rests on the alleles of good
    /// quality alone, and an infinite quality is no evidence, as in step 36.
    #[test]
    fn an_infinite_quality_is_not_the_good_allele_of_a_weak_locus() {
        let d = Dir::new("hla-quality-finite");
        for (q, expect) in [
            ("inf", "not_determined"),
            ("1e999", "not_determined"),
            ("60", "present"),
        ] {
            let sec = hla(
                &d,
                &format!("HLA-B\t2\tHLA-B*57:01:01\t10\t{q}\tHLA-B*08:01:01\t9\t0\n"),
            );
            assert_eq!(state(&sec, "B*57:01").0, super::s(expect), "{q}");
        }
    }

    /// A quality that is not a finite number is no quality, as in step 36:
    /// it marks its gene low confidence beside a good allele too, and the
    /// allele that carries it is not present.
    #[test]
    fn a_quality_that_is_not_finite_marks_its_gene_low_confidence() {
        let d = Dir::new("hla-quality-not-finite");
        for (q, low, expect) in [
            ("nan", true, "uncertain"),
            ("inf", true, "uncertain"),
            ("60", false, "present"),
        ] {
            let row = |gene: &str, a: &str, b: &str| {
                format!("{gene}\t2\t{gene}*{a}\t10\t{q}\t{gene}*{b}\t9\t60\n")
            };
            d.put("S/kir_t1k/S_kir_genotype.tsv", row("KIR2DL1", "001", "002"));
            let sec = hla(&d, &row("HLA-B", "57:01:01", "08:01:01"));
            let data = get(&sec, "data");
            let locus = &list(get(data, "loci"))[0];
            assert_eq!(get(locus, "low_confidence"), &Value::Bool(low), "{q}");
            assert_eq!(state(&sec, "B*57:01").0, super::s(expect), "{q}");
            let Value::Object(kir) = &list(get(get(data, "kir"), "typed"))[0] else {
                panic!("not an object")
            };
            assert_eq!(kir.contains_key("low_confidence"), low, "{q}");
        }
    }

    /// KIR rows follow the HLA confidence rule: an allele of quality 0 or
    /// below marks the gene low confidence, and its long candidate list is
    /// capped with the count kept; a confident gene is written as before.
    #[test]
    fn a_quality_0_kir_allele_is_low_confidence_and_capped() {
        let d = Dir::new("kir-quality");
        d.put(
            "S/kir_t1k/S_kir_genotype.tsv",
            "KIR2DL1\t2\tKIR2DL1*001\t30\t40\tKIR2DL1*002\t20\t35\n\
             KIR3DL2\t1\tKIR3DL2*001,KIR3DL2*002,KIR3DL2*003,KIR3DL2*004,KIR3DL2*005\t5\t0\t.\t0\t-1\n",
        );
        let sec = hla(&d, "HLA-B\t1\tHLA-B*07:02:01\t10\t60\t.\t.\t.\n");
        let typed = list(get(get(get(&sec, "data"), "kir"), "typed"));
        let gene = |name: &str| {
            typed
                .iter()
                .find(|g| get(g, "gene") == &super::s(name))
                .unwrap()
                .clone()
        };
        let Value::Object(sure) = gene("KIR2DL1") else {
            panic!("not an object")
        };
        assert!(!sure.contains_key("low_confidence"), "{sure:?}");
        let weak = gene("KIR3DL2");
        assert_eq!(get(&weak, "low_confidence"), &Value::Bool(true));
        assert_eq!(
            get(&weak, "alleles"),
            &Value::Array(vec![super::s("KIR3DL2*001,KIR3DL2*002,KIR3DL2*003")])
        );
        assert_eq!(
            get(&weak, "candidates"),
            &Value::Array(vec![super::count(5)])
        );
    }

    #[test]
    fn hla_records_the_consensus_snapshot() {
        let d = Dir::new("hla-consensus");
        d.put("S/pgx_consensus/S_pgx_consensus.tsv", "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t*07:02/*07:02\tyes\tjoined\tT1K\n");
        let section = hla(&d, "HLA-B\t1\tHLA-B*07:02:01\t10\t60\t.\t.\t.\n");
        assert_eq!(
            get(get(&section, "data"), "step36_sha256"),
            &super::s("076a9feb30c619b70d576f9c29d2563fd19d84a22f9fbccf1850e49b10922ebb")
        );
    }

    fn list(v: &Value) -> &[Value] {
        match v {
            Value::Array(a) => a,
            _ => panic!("not a list: {v:?}"),
        }
    }

    /// The state of a table allele (`B*57:01`) and HLA-B's withheld flag.
    fn state(sec: &Value, allele: &str) -> (Value, Value) {
        let data = get(sec, "data");
        let row = list(get(get(data, "derived"), "alleles"))
            .iter()
            .find(|r| get(r, "allele") == &Value::Str(allele.into()))
            .unwrap();
        let b = list(get(data, "loci"))
            .iter()
            .find(|l| get(l, "gene") == &Value::Str("HLA-B".into()))
            .unwrap();
        (
            get(row, "state").clone(),
            get(b, "withheld_from_pharmcat").clone(),
        )
    }

    #[test]
    fn one_t1k_allele_is_withheld_unless_step_36_passed_it() {
        let d = Dir::new("hla-one-allele");
        let one = "HLA-B\t1\tHLA-B*07:02:01\t10\t60\t.\t.\t.\n";
        let reason = |sec: &Value| {
            let b = list(get(get(sec, "data"), "loci"))
                .iter()
                .find(|l| get(l, "gene") == &Value::Str("HLA-B".into()))
                .unwrap()
                .clone();
            match b {
                Value::Object(m) => m.get("pharmcat_reason").cloned(),
                _ => None,
            }
        };
        // Without step 36's table: step 36 withholds one allele unless
        // OptiType calls two copies.
        let sec = hla(&d, one);
        assert_eq!(state(&sec, "B*57:01").1, Value::Bool(true));
        assert_eq!(
            reason(&sec),
            Some(super::s(
                "T1K reports one allele: homozygous or a missing second copy"
            ))
        );
        // Step 36 passed it (OptiType agreed): not withheld.
        d.put(
            "S/pgx_consensus/S_pgx_consensus.tsv",
            "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t*07:02/*07:02\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K\n",
        );
        let sec = hla(&d, one);
        assert_eq!(state(&sec, "B*57:01").1, Value::Bool(false));
        assert_eq!(reason(&sec), None);
        // Step 36 withheld a clear pair: the summary says so, with its reason.
        d.put(
            "S/pgx_consensus/S_pgx_consensus.tsv",
            "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K\n",
        );
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n",
        );
        assert_eq!(state(&sec, "B*57:01").1, Value::Bool(true));
        assert_eq!(
            reason(&sec),
            Some(super::s("T1K and OptiType disagree at two fields"))
        );
    }

    #[test]
    fn an_s_c_or_a_suffix_allele_is_uncertain_and_l_is_expressed() {
        let d = Dir::new("hla-suffix");
        for (allele, want) in [
            ("HLA-B*57:01:01S", "uncertain"),
            ("HLA-B*57:01:01C", "uncertain"),
            ("HLA-B*57:01:01A", "uncertain"),
            ("HLA-B*57:01:01L", "present"),
        ] {
            let sec = hla(
                &d,
                &format!("HLA-B\t2\tHLA-B*07:02:01\t10\t60\t{allele}\t9\t48\n"),
            );
            assert_eq!(state(&sec, "B*57:01").0, super::s(want), "{allele}");
        }
    }

    #[test]
    fn the_allele_table_is_read_from_the_install_root_in_any_folder() {
        let d = Dir::new("hla-root");
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*57:01:01\t10\t60\tHLA-B*07:02:01\t9\t48\n",
        );
        assert_eq!(get(&sec, "state"), &Value::Str("ok".into()), "{sec:?}");
        let (b5701, withheld) = state(&sec, "B*57:01");
        assert_eq!(b5701, Value::Str("present".into()));
        assert_eq!(withheld, Value::Bool(false));
    }

    /// CPIC names B*15:08, *15:11 and *15:21, the other HLA-B75 alleles, as
    /// reported with carbamazepine SJS/TEN on limited evidence. A call of
    /// one is listed with that wording; B*15:02 stays absent; without one
    /// no such line is written.
    #[test]
    fn another_b75_allele_is_listed_with_its_limited_evidence() {
        let d = Dir::new("hla-b75");
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*15:11:01\t10\t60\tHLA-B*07:02:01\t9\t60\n",
        );
        assert_eq!(state(&sec, "B*15:11").0, Value::Str("present".into()));
        assert_eq!(state(&sec, "B*15:02").0, Value::Str("absent".into()));
        let rows = list(get(get(get(&sec, "data"), "derived"), "alleles"));
        let b1511 = rows
            .iter()
            .find(|r| get(r, "allele") == &super::s("B*15:11"))
            .unwrap();
        let Value::Str(assoc) = get(b1511, "association") else {
            panic!("no association")
        };
        assert!(
            assoc.contains("carbamazepine") && assoc.contains("limited evidence"),
            "{assoc}"
        );
        let names = |sec: &Value| -> Vec<Value> {
            list(get(get(get(sec, "data"), "derived"), "alleles"))
                .iter()
                .map(|r| get(r, "allele").clone())
                .collect()
        };
        assert!(!names(&sec).contains(&super::s("B*15:21")));
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*08:01:01\t10\t60\tHLA-B*07:02:01\t9\t60\n",
        );
        for a in ["B*15:08", "B*15:11", "B*15:21"] {
            assert!(!names(&sec).contains(&super::s(a)), "{a}");
        }
    }

    const CONSENSUS: &str = "S/pgx_consensus/S_pgx_consensus.tsv";
    const CONCORDANCE: &str = "S/hla_optitype/S_hla_concordance.tsv";

    /// The state and the reason of a table allele's derived row.
    fn marker(sec: &Value, allele: &str) -> (String, String) {
        let row = list(get(get(get(sec, "data"), "derived"), "alleles"))
            .iter()
            .find(|r| get(r, "allele") == &Value::Str(allele.into()))
            .unwrap_or_else(|| panic!("no {allele} row"));
        let text = |k: &str| match get(row, k) {
            Value::Str(t) => t.clone(),
            other => panic!("{k}: {other:?}"),
        };
        (text("state"), text("reason"))
    }

    /// T1K types HLA-B *07:02/*08:01 while OptiType calls *57:01/*08:01, so
    /// step 36 withholds the gene. T1K's pair alone then does not show that
    /// an HLA-B marker is absent: the second caller may be the one that is
    /// right. The marker reads uncertain, with the disagreement as the
    /// reason, from step 36's row and from step 08's comparison alike.
    #[test]
    fn a_marker_is_not_absent_while_the_second_caller_disagrees_at_its_locus() {
        let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
                   HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
        let agreed = "T1K and OptiType (step 08), which agree at two fields\tT1K, OptiType";
        let consensus = |b: &str| {
            format!(
                "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-A\t*01:01/*02:01\tyes\t{agreed}\n{b}\n"
            )
        };
        let concordance = |b: &str| {
            format!(
                "Gene\tT1K\tOptiType\tAgree\tNote\nHLA-A\t*01:01/*02:01\t*01:01/*02:01\tyes\t-\n{b}\n"
            )
        };
        let withheld =
            "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K, OptiType";
        let passed = format!("HLA-B\t*07:02/*08:01\tyes\t{agreed}");
        let differ = "HLA-B\t*07:02/*08:01\t*57:01/*08:01\tno\tthe callers disagree at two fields; step 36 does not pass it to PharmCAT";
        let agree = "HLA-B\t*07:02/*08:01\t*07:02/*08:01\tyes\t-";
        // An expression suffix alone is no disagreement on the fields.
        let suffix = "HLA-B\t*07:02/*08:01N\t*07:02/*08:01\tno\tT1K's call has an expression suffix, which OptiType never calls; step 36 passes it to PharmCAT without the suffix";
        for (name, step36, compared, disputed) in [
            ("none", None, None, false),
            ("agree", Some(passed.as_str()), Some(agree), false),
            ("suffix", Some(passed.as_str()), Some(suffix), false),
            ("both", Some(withheld), Some(differ), true),
            ("step36", Some(withheld), None, true),
            ("compared", None, Some(differ), true),
        ] {
            let d = Dir::new(&format!("hla-disputed-{name}"));
            if let Some(row) = step36 {
                d.put(CONSENSUS, consensus(row));
            }
            if let Some(row) = compared {
                d.put(CONCORDANCE, concordance(row));
            }
            let sec = hla(&d, t1k);
            for allele in ["B*57:01", "B*58:01", "B*15:02", "B*27"] {
                let (state, reason) = marker(&sec, allele);
                if disputed {
                    assert_eq!(state, "uncertain", "{name} {allele}");
                    assert!(
                        reason.contains("T1K and OptiType disagree"),
                        "{name} {allele}: {reason}"
                    );
                } else {
                    assert_eq!(
                        (state.as_str(), reason.as_str()),
                        ("absent", ""),
                        "{name} {allele}"
                    );
                }
            }
            // OptiType's own pair is named when the comparison gives it.
            if compared == Some(differ) {
                assert!(
                    marker(&sec, "B*57:01")
                        .1
                        .contains("OptiType calls *57:01/*08:01"),
                    "{name}: {}",
                    marker(&sec, "B*57:01").1
                );
            }
            // The disagreement is at HLA-B: an HLA-A marker keeps T1K's answer.
            assert_eq!(marker(&sec, "A*31:01").0, "absent", "{name}");
            // An allele on limited evidence is listed only when T1K may have
            // called it, and the disagreement does not list it.
            let listed = list(get(get(get(&sec, "data"), "derived"), "alleles"))
                .iter()
                .any(|r| get(r, "allele") == &super::s("B*15:11"));
            assert!(!listed, "{name}");
        }
        // A marker T1K itself calls stays present: the disagreement takes
        // no observed allele away.
        let d = Dir::new("hla-disputed-present");
        d.put(CONSENSUS, consensus(withheld));
        d.put(CONCORDANCE, concordance(differ));
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*57:01:01\t10\t60\tHLA-B*08:01:01\t9\t48\n",
        );
        assert_eq!(marker(&sec, "B*57:01").0, "present");
    }

    /// Step 36 writes one row for a gene. Rows of HLA-B that differ are no
    /// result, whatever their order: the last one must not stand for the
    /// gene. T1K's pair alone then does not show that a marker of the gene
    /// is absent, because one of the rows may be the one that says the
    /// second caller disagrees.
    #[test]
    fn step36_rows_of_a_gene_that_differ_leave_its_markers_uncertain_in_either_order() {
        let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
                   HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
        let agreed = "T1K and OptiType (step 08), which agree at two fields\tT1K, OptiType";
        let head = format!(
            "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-A\t*01:01/*02:01\tyes\t{agreed}\n"
        );
        let passed = format!("HLA-B\t*07:02/*08:01\tyes\t{agreed}\n");
        let spaced = format!("HLA-B \t*07:02/*08:01\tyes\t{agreed}\n");
        let withheld =
            "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K, OptiType\n"
                .to_owned();
        let other = format!("HLA-B\t*57:01/*08:01\tyes\t{agreed}\n");
        let held = "HLA-B\t*07:02/*08:01\tno\tT1K's quality is low\tT1K\n".to_owned();
        let markers = |name: &str, rows: &[&String]| {
            let d = Dir::new(&format!("hla-rows-{name}"));
            let rows: String = rows.iter().map(|r| r.as_str()).collect();
            d.put(CONSENSUS, format!("{head}{rows}"));
            let sec = hla(&d, t1k);
            let b: Vec<(String, String)> = ["B*57:01", "B*58:01", "B*15:02", "B*27"]
                .iter()
                .map(|allele| marker(&sec, allele))
                .collect();
            (b, marker(&sec, "A*31:01").0)
        };
        for (name, rows) in [
            ("pass-withheld", [&passed, &withheld]),
            ("withheld-pass", [&withheld, &passed]),
            ("pass-other", [&passed, &other]),
            ("other-pass", [&other, &passed]),
            ("pass-held", [&passed, &held]),
            ("held-pass", [&held, &passed]),
            ("spaced-withheld", [&spaced, &withheld]),
            ("withheld-spaced", [&withheld, &spaced]),
        ] {
            let (b, a) = markers(name, &rows);
            for (state, reason) in b {
                assert_eq!(state, "uncertain", "{name}");
                assert_eq!(
                    reason,
                    "step 36's table holds rows of this gene that differ; T1K's call alone does not rule this allele out",
                    "{name}"
                );
            }
            // The rows that differ are of HLA-B: HLA-A keeps T1K's answer.
            assert_eq!(a, "absent", "{name}");
        }
        // The control: one row, and rows that say the same.
        for (name, rows) in [
            ("one", vec![&passed]),
            ("twice", vec![&passed, &passed]),
            ("spaced", vec![&passed, &spaced]),
        ] {
            let (b, _) = markers(name, &rows);
            for (state, reason) in b {
                assert_eq!((state.as_str(), reason.as_str()), ("absent", ""), "{name}");
            }
        }
    }

    /// An allele typed to fewer fields than the marker (`B*57` against
    /// `B*57:01`) may be the marker or another subtype: uncertain, never
    /// absent.
    #[test]
    fn an_allele_typed_to_fewer_fields_than_the_marker_is_uncertain() {
        let d = Dir::new("hla-fewer-fields");
        for (allele, want) in [
            ("HLA-B*57", "uncertain"),
            ("HLA-B*57:01", "present"),
            ("HLA-B*57:01:01:02", "present"),
            ("HLA-B*57:02", "absent"),
            ("HLA-B*58:01:01", "absent"),
        ] {
            let sec = hla(
                &d,
                &format!("HLA-B\t2\tHLA-B*07:02:01\t10\t60\t{allele}\t9\t48\n"),
            );
            assert_eq!(marker(&sec, "B*57:01").0, want, "{allele}");
        }
        // A one-field allele still matches a one-field table group.
        let sec = hla(&d, "HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*27\t9\t48\n");
        assert_eq!(marker(&sec, "B*27").0, "present");
        assert_eq!(marker(&sec, "B*57:01").0, "absent");
    }

    /// Two copies of one half of DQ2.5 with at least one of the other put
    /// both halves on one chromosome, whatever DRB1 is: that is cis by the
    /// genotype itself. DRB1*03 is only a hint for one copy of each.
    #[test]
    fn two_copies_of_one_half_of_dq2_5_put_it_in_cis() {
        // `b` empty: T1K reports one allele, which is two copies or a missed
        // second one.
        let row = |gene: &str, a: &str, b: &str| {
            if b.is_empty() {
                format!("HLA-{gene}\t1\tHLA-{gene}*{a}\t10\t60\t.\t0\t-1\n")
            } else {
                format!("HLA-{gene}\t2\tHLA-{gene}*{a}\t10\t60\tHLA-{gene}*{b}\t9\t60\n")
            }
        };
        let phase =
            |name: &str, dqa: (&str, &str), dqb: (&str, &str), drb1: Option<(&str, &str)>| {
                let d = Dir::new(&format!("hla-dq-phase-{name}"));
                let mut genotype = row("DQA1", dqa.0, dqa.1) + &row("DQB1", dqb.0, dqb.1);
                if let Some((a, b)) = drb1 {
                    genotype += &row("DRB1", a, b);
                }
                let sec = hla(&d, &genotype);
                let co = get(get(get(&sec, "data"), "derived"), "coeliac");
                assert_eq!(get(co, "dq2_5"), &super::s("present"), "{name}");
                match get(co, "dq2_5_phase") {
                    Value::Str(t) => t.clone(),
                    other => panic!("{name}: {other:?}"),
                }
            };
        let with_03 = Some(("03:01:01", "04:01:01"));
        let without_03 = Some(("01:01:01", "04:01:01"));
        for (i, drb1) in [with_03, without_03, None].into_iter().enumerate() {
            let forced = [
                (
                    "a2b1",
                    ("05:01:01", "05:05:01"),
                    ("02:01:01", "03:01:01"),
                    "cis (two DQA1*05 copies, so the DQB1*02 copy shares a chromosome with one)",
                ),
                (
                    "a1b2",
                    ("05:01:01", "01:01:01"),
                    ("02:01:01", "02:02:01"),
                    "cis (two DQB1*02 copies, so the DQA1*05 copy shares a chromosome with one)",
                ),
                (
                    "a2b2",
                    ("05:01:01", "05:05:01"),
                    ("02:01:01", "02:02:01"),
                    "cis on both chromosomes (two DQA1*05 and two DQB1*02 copies)",
                ),
                // One reported allele of the other half: its dose is not
                // known, and one copy of it is in cis whatever DRB1 says.
                (
                    "a2bx",
                    ("05:01:01", "05:05:01"),
                    ("02:01:01", ""),
                    "cis for at least one copy (two DQA1*05 copies, so every DQB1*02 copy shares a chromosome with one; the number of DQB1*02 copies is not known)",
                ),
                (
                    "axb2",
                    ("05:01:01", ""),
                    ("02:01:01", "02:02:01"),
                    "cis for at least one copy (two DQB1*02 copies, so every DQA1*05 copy shares a chromosome with one; the number of DQA1*05 copies is not known)",
                ),
            ];
            for (name, dqa, dqb, want) in forced {
                assert_eq!(phase(&format!("{name}-{i}"), dqa, dqb, drb1), want);
            }
        }
        // One copy of each: the genotype forces nothing, and DRB1*03 hints.
        let one = |name: &str, drb1| {
            phase(
                name,
                ("05:01:01", "01:01:01"),
                ("02:01:01", "03:01:01"),
                drb1,
            )
        };
        assert_eq!(one("a1b1-03", with_03), "likely cis (DRB1*03 present)");
        assert_eq!(one("a1b1-no03", without_03), "possible trans (no DRB1*03)");
        assert_eq!(
            one("a1b1-nodrb1", None),
            "phase unknown (HLA-DRB1 not typed)"
        );
    }

    #[test]
    fn a_tie_or_a_null_of_a_drug_allele_is_withheld_and_uncertain() {
        let d = Dir::new("hla-tie");
        for tie in [
            "HLA-B*57:01:01,HLA-B*58:01:01",
            "HLA-B*58:01:01,HLA-B*57:01:01",
        ] {
            let sec = hla(
                &d,
                &format!("HLA-B\t2\tHLA-B*07:02:01\t10\t60\t{tie}\t9\t48\n"),
            );
            for a in ["B*57:01", "B*58:01"] {
                let (st, withheld) = state(&sec, a);
                assert_eq!(st, Value::Str("uncertain".into()), "{tie} {a}");
                assert_eq!(withheld, Value::Bool(true), "{tie}");
            }
        }
        // A null form of B*57:01 (hypothetical name) is not B*57:01 present.
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*57:01:99N\t9\t48\n",
        );
        let (st, withheld) = state(&sec, "B*57:01");
        assert_eq!(st, Value::Str("uncertain".into()));
        assert_eq!(withheld, Value::Bool(true));
        // A null on the other copy hides nothing: B*57:01 stays present.
        let sec = hla(
            &d,
            "HLA-B\t2\tHLA-B*08:67:01N\t10\t60\tHLA-B*57:01:01\t9\t48\n",
        );
        let (st, withheld) = state(&sec, "B*57:01");
        assert_eq!(st, Value::Str("present".into()));
        assert_eq!(withheld, Value::Bool(false));
    }
}
