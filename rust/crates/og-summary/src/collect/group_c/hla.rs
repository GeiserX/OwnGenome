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

/// A null (`N`) or questionable-expression (`Q`) allele name: the letter
/// right after the last digit (`B*57:01:01N`).
fn not_expressed(name: &str) -> bool {
    let mut rev = name.chars().rev();
    matches!(
        (rev.next(), rev.next()),
        (Some('N' | 'Q' | 'S' | 'C' | 'A'), Some(d)) if d.is_ascii_digit()
    )
}

/// A candidate in the group counts only when it is expressed: a null form
/// of a group (`B*57:01:01N` for `B*57:01`) makes the allele uncertain.
fn matches(allele: &str, group: &str) -> Match {
    let prefix = format!("{group}:");
    let hits: Vec<Match> = candidates(allele)
        .iter()
        .map(|c| {
            if *c != group && !c.starts_with(&prefix) {
                Match::No
            } else if not_expressed(c) {
                Match::Mixed
            } else {
                Match::Yes
            }
        })
        .collect();
    if !hits.is_empty() && hits.iter().all(|h| *h == Match::Yes) {
        Match::Yes
    } else if hits.iter().any(|h| *h != Match::No) {
        Match::Mixed
    } else {
        Match::No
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
    let prefix = format!("{group}:");
    let mut out: Vec<String> = l
        .alleles
        .iter()
        .flat_map(|a| candidates(a))
        .filter(|c| c.starts_with(&prefix) && !not_expressed(c))
        .map(|c| c.split(':').take(2).collect::<Vec<_>>().join(":"))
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

/// The DQ haplotypes, the DQB1*02 and DQA1*05 doses and each table allele
/// present or absent.
fn derived(loci: &[Locus], table: &[indexmap::IndexMap<String, String>]) -> Result<Value, String> {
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
            let (drb1, why) = usable("DRB1");
            let phase = match drb1.map(|l| carries(l, "DRB1*03")) {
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
        let why = match l {
            Some(l) if state == "uncertain" => one_allele_reason(l, &allele),
            _ => why,
        };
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

/// Step 36's HLA rows: gene (`B`) to (passed to PharmCAT, reason).
fn step36_rows(text: &str) -> std::collections::HashMap<String, (bool, String)> {
    let mut rows = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let Some(head) = rows.next() else {
        return Default::default();
    };
    let col = |k: &str| head.iter().position(|h| *h == k);
    let (Some(g), Some(o), Some(r)) = (col("Gene"), col("Outside_call"), col("Reason")) else {
        return Default::default();
    };
    rows.filter_map(|c| {
        let gene = name(c.get(g)?);
        let passed = *c.get(o)? == "yes";
        let why = (*c.get(r)?).to_owned();
        HLA_GENES
            .contains(&format!("HLA-{gene}").as_str())
            .then(|| (gene.to_owned(), (passed, why)))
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
    let mut out = Obj::new()
        .set("loci", Value::Array(loci.iter().map(Locus::json).collect()))
        .set("derived", derived(&loci, &table)?);
    if let Some(o) = optitype(c)? {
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
