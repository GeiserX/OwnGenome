//! Cancer predisposition (step 17, CPSR): the class counts, and CPSR's own
//! class beside the final class and ClinVar's, so a final P/LP class that
//! ClinVar set over CPSR's own benign call is not hidden.

use super::acmg::ClinicalVcf;
use super::carrier::{joined_note, matches_condition, names_only_own_condition};
use super::clinvar::{
    CdnaKey, Floor, Hit, HitsVcf, VarKey, cdna_checks, check_word, names_dominant_condition,
    not_in_table, opt_int,
};
use super::genes::{self, CarrierEligibility, OneCopy};
use super::model::opt_s;
use super::text::{self, cell, digits, stripped};
use crate::gene_place::held_for;
use indexmap::IndexMap;
use og_bam::cdna::{cpsr_variant, norm_class};
use pycompat::csv::DictRow;
use pycompat::json::Value;
use std::collections::HashMap;

const PLP: [&str; 2] = ["pathogenic", "likely pathogenic"];
const CLASS_COLUMNS: [&str; 3] = [
    "CLASSIFICATION",
    "FINAL_CLASSIFICATION",
    "CPSR_CLASSIFICATION",
];

/// Is this CPSR label pathogenic or likely pathogenic?
pub fn is_pathogenic_class(class: &str) -> bool {
    PLP.contains(&norm_class(Some(class)).as_str())
}

/// Whether one heterozygous P/LP variant of this CPSR row can be read as
/// carrier status, for the reports and the live page alike: the gene is
/// recessive in the panel ([`is_recessive`]), and one changed copy of it has
/// no other reading ([`genes::recessive_only`]), whatever the panel says.
pub fn is_recessive_only(gene: &str, variant: &str, inheritance: &str) -> bool {
    is_recessive(variant, inheritance)
        && CarrierEligibility::of_gene_field(gene, None).is_unaffected_ar_carrier()
}

/// Why one heterozygous P/LP variant of a CPSR row is not read as carrier
/// status, by what step 06's `hits` say of the same allele: ClinVar gives it to
/// another gene too, in which one changed copy can matter, or names a dominant
/// condition for it, the allele is put together from separate calls, or its
/// call has to be confirmed. CPSR's table names one gene and none of this.
/// `None` when no hit of the allele says so.
///
/// `hits` are all the hits a summary saved, not only those a page lists, so
/// the reports and the live page read a new and an older summary alike.
pub fn not_a_carrier_result(gene: &str, variant: &str, hits: &[Value]) -> Option<String> {
    reasons(gene, same_allele(variant, hits))
}

/// [`not_a_carrier_result`] of a saved row of the carrier list, which has the
/// marks of its own call under the names a hit has them.
pub fn not_a_carrier_row(row: &Value, hits: &[Value]) -> Option<String> {
    let hits = same_allele(hit_text(row, "variant"), hits);
    reasons(hit_text(row, "gene"), hits.chain([row]))
}

fn reasons<'a>(gene: &str, records: impl Iterator<Item = &'a Value>) -> Option<String> {
    let mut why: Vec<String> = Vec::new();
    for reason in records.flat_map(|record| hit_reasons(gene, record)) {
        if !why.contains(&reason) {
            why.push(reason);
        }
    }
    (!why.is_empty()).then(|| why.join("; "))
}

/// Another gene ClinVar gives `variant` of `gene` to in which one changed copy
/// can matter, and how, by the `hits` of [`not_a_carrier_result`].
pub fn shared_gene<'a>(gene: &str, variant: &str, hits: &'a [Value]) -> Option<(&'a str, OneCopy)> {
    same_allele(variant, hits).find_map(|hit| other_gene(gene, hit))
}

/// The hits of the allele `variant` names as `CHROM:POS REF>ALT`.
fn same_allele<'a>(variant: &str, hits: &'a [Value]) -> impl Iterator<Item = &'a Value> {
    let allele = || {
        let (chrom, rest) = variant.trim().split_once(':')?;
        let (pos, change) = rest.split_once(' ')?;
        let (reference, alt) = change.split_once('>')?;
        Some(trimmed(chrom, pos.parse().ok()?, reference, alt))
    };
    let allele = allele();
    hits.iter().filter(move |hit| {
        let text = |key| hit_text(hit, key);
        match (&allele, hit_field(hit, "pos")) {
            (Some(allele), Some(Value::Int(pos))) => {
                trimmed(text("chrom"), *pos, text("ref"), text("alt")) == *allele
            }
            _ => false,
        }
    })
}

fn hit_field<'a>(hit: &'a Value, key: &str) -> Option<&'a Value> {
    match hit {
        Value::Object(fields) => fields.get(key),
        _ => None,
    }
}

fn hit_text<'a>(hit: &'a Value, key: &str) -> &'a str {
    match hit_field(hit, key) {
        Some(Value::Str(text)) => text,
        _ => "",
    }
}

/// An allele without the bases REF and ALT share at either end, so two files
/// that pad one indel differently name one allele.
fn trimmed(chrom: &str, pos: i128, reference: &str, alt: &str) -> VarKey {
    let (mut r, mut a) = (reference.to_ascii_uppercase(), alt.to_ascii_uppercase());
    let long = |r: &str, a: &str| r.len() > 1 && a.len() > 1 && r.is_ascii() && a.is_ascii();
    while long(&r, &a) && r.as_bytes().last() == a.as_bytes().last() {
        r.pop();
        a.pop();
    }
    let mut start = 0;
    while long(&r[start..], &a[start..]) && r.as_bytes()[start] == a.as_bytes()[start] {
        start += 1;
    }
    let chrom = chrom.trim();
    let bare = match chrom.get(..3) {
        Some(head) if head.eq_ignore_ascii_case("chr") => &chrom[3..],
        _ => chrom,
    };
    (
        bare.to_ascii_uppercase(),
        pos + start as i128,
        r[start..].to_owned(),
        a[start..].to_owned(),
    )
}

fn hit_reasons(gene: &str, hit: &Value) -> Vec<String> {
    let text = |key| hit_text(hit, key);
    let on = |key| hit_field(hit, key) == Some(&Value::Bool(true));
    let mut why = Vec::new();
    if let Some((other, one_copy)) = other_gene(gene, hit) {
        why.push(format!(
            "ClinVar gives this change to {other} too, and one changed copy of {other} {}",
            one_copy.effect()
        ));
    }
    if names_dominant_condition(text("clinvar_condition")) {
        why.push("ClinVar names a dominant or semidominant condition for this change".to_owned());
    }
    if on("phase_unresolved") || og_clinvar::unphased_combined(text("combined_allele")) {
        why.push(
            "the change is put together from separate calls that are not phased, so its parts may \
             sit on different copies of the gene"
                .to_owned(),
        );
    } else if on("joined") || joined_note(text("combined_allele")) {
        why.push(
            "the change is put together from separate calls, and no read count of its own supports it"
                .to_owned(),
        );
    }
    let flagged = hit_field(hit, "cdna").and_then(check_word) == Some("flagged");
    match (text("call_evidence"), text("call_doubt")) {
        ("", doubt) if on("low_confidence") => why.push(if doubt.is_empty() {
            "step 06 marks its call low-confidence".to_owned()
        } else {
            format!("step 06 marks its call low-confidence ({doubt})")
        }),
        ("", _) => {}
        (reason, _) => why.push(format!("step 06 holds its call ({reason})")),
    }
    if flagged {
        why.push("the cDNA read check flagged its call".to_owned());
    }
    why
}

/// Another gene ClinVar gives the hit to in which one changed copy can matter,
/// and how. ClinVar naming only the condition of a gene of the row settles
/// that the change is known for that one, as the carrier list reads it. A gene
/// the variant does not lie in is not read.
fn other_gene<'a>(row: &str, hit: &'a Value) -> Option<(&'a str, OneCopy)> {
    let own: Vec<&str> = genes::symbols(row).collect();
    let labels = || hit_text(hit, "clinvar_condition").split(" / ");
    let names = |gene: &str| {
        genes::condition(gene)
            .is_some_and(|panel| labels().any(|name| matches_condition(gene, panel, name)))
    };
    let only_own = own.iter().any(|gene| {
        genes::condition(gene).is_some_and(|panel| names_only_own_condition(gene, panel, labels()))
    });
    genes::symbols(hit_text(hit, "gene"))
        .filter(|gene| !own.contains(gene) && !held_for(hit, gene))
        .find_map(|gene| {
            genes::one_copy(gene)
                .filter(|_| !only_own || names(gene))
                .map(|why| (gene, why))
        })
}

/// Whether CPSR's panel gives this row an autosomal recessive gene. `CPG_MOI`
/// alone does not say it: cpsr 2.3.0 writes "AR" for every gene of its panel
/// that is neither AD nor mosaic, so the 18 X-linked genes (GLA, WAS, DKC1
/// and others) read "AR" too, and a gene that is AD/AR reads "AD". So the
/// variant must also lie on an autosome.
pub fn is_recessive(variant: &str, inheritance: &str) -> bool {
    let autosome = variant
        .split_once(':')
        .and_then(|(chrom, _)| {
            chrom
                .strip_prefix("chr")
                .unwrap_or(chrom)
                .parse::<u8>()
                .ok()
        })
        .is_some_and(|n| (1..=22).contains(&n));
    inheritance == "AR" && autosome
}

/// Whether two available classifications disagree on pathogenicity.
pub fn classifications_disagree(a: &str, b: &str) -> bool {
    let a = norm_class(Some(a));
    let b = norm_class(Some(b));
    !a.is_empty() && !b.is_empty() && PLP.contains(&a.as_str()) != PLP.contains(&b.as_str())
}

#[derive(Debug, Clone, PartialEq)]
pub struct Cpsr {
    pub html_report: bool,
    /// The class column and the counts, when the table was read.
    pub table: Option<Table>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    /// `None`: the table has no class column.
    pub column: Option<String>,
    pub classification: IndexMap<String, usize>,
    pub compare: Option<Compare>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Compare {
    pub plp: Vec<Value>,
    pub disagreements: Vec<Value>,
    pub own_benign: usize,
    pub own: Option<String>,
    pub floor_dp: i128,
    pub cdna: bool,
}

/// Where the inputs beside the CPSR table are.
pub struct Inputs {
    pub hide_secondary: bool,
    pub html: Option<String>,
    /// The classification table (full path).
    pub tsv: Option<String>,
    /// Step 06's floor, the default without a hits VCF; an error is the
    /// note of a hits VCF that cannot be read.
    pub floor: Result<Floor, String>,
    /// Step 17's cDNA read check (full path).
    pub cdna: Option<String>,
}

impl Cpsr {
    pub fn read(i: &Inputs) -> Result<Cpsr, String> {
        Self::read_with_call_evidence(i, None, None, false)
    }

    pub(super) fn read_with_call_evidence(
        i: &Inputs,
        hits: Option<&HitsVcf>,
        clinical: Option<&ClinicalVcf>,
        array: bool,
    ) -> Result<Cpsr, String> {
        let html_report = !i.hide_secondary && i.html.is_some();
        let Some(tsv) = &i.tsv else {
            return Ok(Cpsr {
                html_report,
                table: None,
            });
        };
        let mut rows = text::rows(tsv).map_err(|e| match e {
            text::ReadError::Os(_) => e.unreadable(tsv),
            text::ReadError::Other(n) => n,
        })?;
        let header = if i.hide_secondary {
            let header = rows.first().cloned();
            rows.retain(|r| {
                !genes::symbols(stripped(r, "SYMBOL")).any(crate::secondary_findings::hides)
            });
            header
        } else {
            None
        };
        // `rows[0].keys()`: the header, and the None key of a long first row.
        let cols: Vec<&str> = header
            .as_ref()
            .or_else(|| rows.first())
            .map(|r| r.iter().map(|(k, _)| k).collect())
            .unwrap_or_default();
        let col = CLASS_COLUMNS.iter().find(|c| cols.contains(c)).copied();
        let Some(col) = col else {
            return Ok(Cpsr {
                html_report,
                table: Some(Table {
                    column: None,
                    classification: IndexMap::new(),
                    compare: None,
                }),
            });
        };
        let mut counts: IndexMap<String, usize> = IndexMap::new();
        for r in &rows {
            let k = cell(r, col).filter(|v| !v.is_empty()).unwrap_or(".");
            *counts.entry(k.to_owned()).or_default() += 1;
        }
        counts.sort_by(|_, a, _, b| b.cmp(a));
        let compare = compare(
            i,
            &rows,
            &cols,
            col,
            &unverified_alleles(hits, clinical),
            &doubted_alleles(hits),
            array,
        )?;
        Ok(Cpsr {
            html_report,
            table: Some(Table {
                column: Some(col.to_owned()),
                classification: counts,
                compare: Some(compare),
            }),
        })
    }

    pub fn to_json(&self) -> Value {
        let mut m: IndexMap<String, Value> = IndexMap::new();
        m.insert("html_report".into(), Value::Bool(self.html_report));
        let Some(t) = &self.table else {
            return Value::Object(m);
        };
        m.insert("classification_column".into(), opt_s(t.column.as_deref()));
        if t.column.is_some() {
            m.insert(
                "classification".into(),
                Value::Object(
                    t.classification
                        .iter()
                        .map(|(k, v)| (k.clone(), Value::Int(*v as i128)))
                        .collect(),
                ),
            );
        }
        if let Some(c) = &t.compare {
            let field = |x: &Value, k: &str| match x {
                Value::Object(m) => m.get(k).cloned(),
                _ => None,
            };
            let low = c
                .plp
                .iter()
                .filter(|x| field(x, "low_confidence") == Some(Value::Bool(true)))
                .count();
            m.insert("plp".into(), Value::Array(c.plp.clone()));
            m.insert(
                "disagreements".into(),
                Value::Array(c.disagreements.clone()),
            );
            m.insert(
                "final_plp_own_benign".into(),
                Value::Int(c.own_benign as i128),
            );
            m.insert("own_class_column".into(), opt_s(c.own.as_deref()));
            m.insert("low_confidence".into(), Value::Int(low as i128));
            m.insert("call_floor_dp".into(), Value::Int(c.floor_dp));
            if c.cdna {
                let flagged = c
                    .plp
                    .iter()
                    .filter(|x| field(x, "cdna").as_ref().and_then(check_word) == Some("flagged"))
                    .count();
                m.insert("cdna_flagged".into(), Value::Int(flagged as i128));
            }
        }
        Value::Object(m)
    }
}

fn allele_key(chrom: &str, pos: i128, reference: &str, alt: &str) -> VarKey {
    (
        chrom.strip_prefix("chr").unwrap_or(chrom).to_owned(),
        pos,
        reference.to_owned(),
        alt.to_owned(),
    )
}

/// Review-only step 06 and HIGH-impact calls keyed by exact allele.
/// Only the display prefix on the chromosome may differ between files.
fn unverified_alleles(
    hits: Option<&HitsVcf>,
    clinical: Option<&ClinicalVcf>,
) -> HashMap<VarKey, &'static str> {
    let mut out = HashMap::new();
    if let Some(high) = clinical.and_then(|file| file.high.as_ref().ok()) {
        for ((chrom, pos, reference, alt), call) in high {
            if let Some(reason) = call.call_evidence() {
                out.insert(allele_key(chrom, *pos, reference, alt), reason);
            }
        }
    }
    if let Some((floor, rows)) = hits.and_then(|file| file.read.as_ref().ok()) {
        for row in rows {
            if let Ok(hit) = Hit::parse(row, *floor)
                && let Some(reason) = hit.call_evidence
            {
                let entry = out.entry(allele_key(&hit.chrom, hit.pos, &hit.reference, &hit.alt));
                if reason == og_clinvar::ARRAY_REVIEW {
                    entry.insert_entry(reason);
                } else {
                    entry.or_insert(reason);
                }
            }
        }
    }
    out
}

/// Step 06's low-confidence calls keyed by exact allele. CPSR's table gives
/// only the depth of a call, not its GQ, its filter or its allele depths.
fn doubted_alleles(hits: Option<&HitsVcf>) -> HashMap<VarKey, Hit> {
    let Some((floor, rows)) = hits.and_then(|file| file.read.as_ref().ok()) else {
        return HashMap::new();
    };
    rows.iter()
        .filter_map(|row| Hit::parse(row, *floor).ok())
        .filter(|hit| hit.low_confidence && hit.call_evidence.is_none())
        .map(|hit| {
            let key = allele_key(&hit.chrom, hit.pos, &hit.reference, &hit.alt);
            (key, hit)
        })
        .collect()
}

/// `cpsr_compare`.
fn compare(
    i: &Inputs,
    rows: &[DictRow],
    cols: &[&str],
    col: &str,
    unverified: &HashMap<VarKey, &'static str>,
    doubted: &HashMap<VarKey, Hit>,
    array: bool,
) -> Result<Compare, String> {
    let own = (cols.contains(&"CPSR_CLASSIFICATION") && col != "CPSR_CLASSIFICATION")
        .then_some("CPSR_CLASSIFICATION");
    let floor = i.floor.clone()?;
    // A table that cannot be read takes no row away: they are not checked.
    let cdna: Option<HashMap<CdnaKey, Value>> =
        i.cdna.as_ref().map(|p| cdna_checks(p).unwrap_or_default());
    let has_clinvar_col = cols.contains(&"CLINVAR_CLASSIFICATION");
    let (mut plp, mut disagree, mut own_benign) = (Vec::new(), Vec::new(), 0);
    for r in rows {
        let final_ = norm_class(cell(r, col));
        let mine = own.map(|o| norm_class(cell(r, o))).unwrap_or_default();
        let authority = stripped(r, "ASSERTION_AUTHORITY");
        let clinvar_raw = if has_clinvar_col {
            stripped(r, "CLINVAR_CLASSIFICATION")
        } else if authority.to_lowercase() == "clinvar" {
            stripped(r, col)
        } else {
            ""
        };
        let clinvar = norm_class(Some(clinvar_raw));
        let is = |c: &str| PLP.contains(&c);
        if is(&final_) && matches!(mine.as_str(), "benign" | "likely benign") {
            own_benign += 1;
        }
        // The final class is the reported call: a row whose final class is
        // set and not P/LP, but that CPSR's own rules call P/LP (ClinVar
        // overrode them), is a disagreement, not a P/LP row. A row with no
        // final class keeps CPSR's own P/LP call.
        let final_set = !final_.is_empty();
        let final_plp = is(&final_) || (!final_set && is(&mine));
        let own_only_plp = final_set && is(&mine) && !is(&final_);
        let differ = classifications_disagree(&clinvar, &mine) || own_only_plp;
        if !(final_plp || differ) {
            continue;
        }
        let v = cpsr_variant(cell(r, "VAR_ID"), cell(r, "GENOMIC_CHANGE"))
            .map_err(|e| format!("ValueError: {e}"))?;
        let dp = digits(Some(stripped(r, "DP_CONTROL")));
        let key = v
            .as_ref()
            .map(|h| allele_key(&h.chrom, i128::from(h.pos), &h.reference, &h.alt));
        let call_evidence = if array {
            Some(og_clinvar::ARRAY_REVIEW)
        } else {
            key.as_ref().and_then(|key| unverified.get(key).copied())
        };
        let doubt = key.as_ref().and_then(|key| doubted.get(key));
        let or_dot =
            |x: Option<&str>| Value::Str(x.filter(|v| !v.is_empty()).unwrap_or(".").to_owned());
        let mut x: IndexMap<String, Value> = IndexMap::new();
        x.insert(
            "variant".into(),
            match &v {
                Some(h) => Value::Str(format!("{}:{} {}>{}", h.chrom, h.pos, h.reference, h.alt)),
                None => or_dot(cell(r, "GENOMIC_CHANGE")),
            },
        );
        let symbols: Vec<&str> = genes::symbols(stripped(r, "SYMBOL")).collect();
        x.insert("gene".into(), or_dot(Some(&symbols.join(","))));
        for (field, column) in [("genotype", "GENOTYPE"), ("inheritance", "CPG_MOI")] {
            let value = stripped(r, column);
            if !matches!(value, "" | "." | "NA") {
                x.insert(field.into(), Value::Str(value.to_owned()));
            }
        }
        x.insert("final".into(), or_dot(cell(r, col)));
        x.insert(
            "cpsr".into(),
            own.map_or(Value::Null, |o| or_dot(cell(r, o))),
        );
        x.insert(
            "clinvar".into(),
            if clinvar.is_empty() {
                Value::Null
            } else {
                Value::Str(clinvar_raw.to_owned())
            },
        );
        x.insert(
            "authority".into(),
            opt_s(Some(authority).filter(|a| !a.is_empty())),
        );
        x.insert(
            "acmg_codes".into(),
            opt_s(Some(stripped(r, "ACMG_CODE")).filter(|a| !a.is_empty())),
        );
        x.insert("dp".into(), opt_int(dp));
        x.insert(
            "low_confidence".into(),
            Value::Bool(
                call_evidence.is_some() || doubt.is_some() || dp.is_some_and(|d| d < floor.dp),
            ),
        );
        if let Some(hit) = doubt {
            x.insert("gq".into(), opt_int(hit.gq));
            if let Some(why) = &hit.call_doubt {
                x.insert("call_doubt".into(), Value::Str(why.clone()));
            }
        }
        if let Some(reason) = call_evidence {
            x.insert("call_evidence".into(), Value::Str(reason.to_owned()));
        }
        if let Some(t) = &cdna
            && (final_plp || own_only_plp)
        {
            let found = v.as_ref().and_then(|h| {
                t.get(&(
                    Some(h.chrom.clone()),
                    i128::from(h.pos),
                    Some(h.reference.clone()),
                    Some(h.alt.clone()),
                ))
            });
            x.insert(
                "cdna".into(),
                found
                    .filter(|c| pycompat::value::truthy(c))
                    .cloned()
                    .unwrap_or_else(not_in_table),
            );
        }
        let x = Value::Object(x);
        if differ {
            disagree.push(x.clone());
        }
        if final_plp {
            plp.push(x);
        }
    }
    Ok(Compare {
        plp,
        disagreements: disagree,
        own_benign,
        own: own.map(str::to_owned),
        floor_dp: floor.dp,
        cdna: cdna.is_some(),
    })
}
