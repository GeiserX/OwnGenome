//! Cancer predisposition (step 17, CPSR): the class counts, and CPSR's own
//! class beside the final class and ClinVar's, so a final P/LP class that
//! ClinVar set over CPSR's own benign call is not hidden.

use super::acmg::ClinicalVcf;
use super::clinvar::{
    CdnaKey, Floor, Hit, HitsVcf, VarKey, cdna_checks, check_word, not_in_table, opt_int, opt_s,
};
use super::text::{self, cell, digits, format_map, stripped};
use indexmap::IndexMap;
use og_bam::cdna::{cpsr_variant, norm_class};
use pycompat::csv::DictRow;
use pycompat::json::Value;
use std::collections::HashMap;

/// The end of a reason for a P/LP row whose genotype no one read (no
/// sample VCF, an allele not resolved, no usable GT): not a weak call.
pub const UNCHECKED_CALL: &str = ": call not checked";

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
    /// The failed checks of the sample's own call of each P/LP allele, by
    /// trimmed allele: step 06's and step 23's rows of the same allele
    /// read the same call, so they carry the failure too.
    pub failed_calls: HashMap<VarKey, Vec<String>>,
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
    /// The sample VCF CPSR read (full path), for the call's own GQ, DP,
    /// allele depths and filters; an error says why it cannot be read
    /// (step 17 recorded an input the sample folder does not hold).
    pub vcf: Option<Result<String, String>>,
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
            rows.retain(|r| !crate::secondary_findings::hides(stripped(r, "SYMBOL")));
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
            &weak_alleles(hits, clinical),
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

    /// The failed checks of the sample's own call of each P/LP allele.
    pub(super) fn failed_calls(&self) -> Option<&HashMap<VarKey, Vec<String>>> {
        Some(&self.table.as_ref()?.compare.as_ref()?.failed_calls)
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
            // A reason ending in UNCHECKED_CALL is a genotype no one read,
            // not a weak one: the two are counted apart.
            let reasons = |x: &Value, unread: bool| match field(x, "call_check") {
                Some(Value::Array(why)) => why
                    .iter()
                    .any(|w| matches!(w, Value::Str(t) if t.ends_with(UNCHECKED_CALL) == unread)),
                _ => false,
            };
            let weak = c.plp.iter().filter(|x| reasons(x, false)).count();
            if weak > 0 {
                m.insert("weak_calls".into(), Value::Int(weak as i128));
            }
            let not_read = c.plp.iter().filter(|x| reasons(x, true)).count();
            if not_read > 0 {
                m.insert("call_unchecked".into(), Value::Int(not_read as i128));
            }
            let unchecked = c
                .plp
                .iter()
                .filter(|x| field(x, "depth_checked") == Some(Value::Bool(false)))
                .count();
            if unchecked > 0 {
                m.insert("depth_unchecked".into(), Value::Int(unchecked as i128));
            }
            // Counted apart from the other reasons, as the report counts it.
            let below = c
                .plp
                .iter()
                .filter(|x| matches!(field(x, "dp"), Some(Value::Int(d)) if d < c.floor_dp))
                .count();
            if below > 0 {
                m.insert("below_depth_floor".into(), Value::Int(below as i128));
            }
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

/// An allele with the bases its REF and ALT share trimmed, first at the
/// end and then at the start (keeping one base each), so an allele of a
/// multi-allelic record meets CPSR's split and trimmed one.
pub(super) fn trimmed_key(chrom: &str, pos: i128, reference: &str, alt: &str) -> VarKey {
    let (mut r, mut a, mut pos) = (reference.as_bytes(), alt.as_bytes(), pos);
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    while r.len() > 1 && a.len() > 1 && r[0] == a[0] {
        r = &r[1..];
        a = &a[1..];
        pos += 1;
    }
    allele_key(
        chrom,
        pos,
        &String::from_utf8_lossy(r),
        &String::from_utf8_lossy(a),
    )
}

/// The weak-call reasons step 06 and step 23 give an exact allele: a
/// measured GQ or DP below step 06's floor, an allele balance or depth
/// step 23's genotype check fails. Calls held as unverified are left to
/// [`unverified_alleles`].
fn weak_alleles(
    hits: Option<&HitsVcf>,
    clinical: Option<&ClinicalVcf>,
) -> HashMap<VarKey, Vec<String>> {
    let mut out: HashMap<VarKey, Vec<String>> = HashMap::new();
    let mut add = |key: VarKey, why: Vec<String>| {
        let have = out.entry(key).or_default();
        for w in why {
            if !have.contains(&w) {
                have.push(w);
            }
        }
    };
    if let Some(high) = clinical.and_then(|file| file.high.as_ref().ok()) {
        for ((chrom, pos, reference, alt), call) in high {
            if call.weak && call.call_evidence().is_none() {
                add(trimmed_key(chrom, *pos, reference, alt), call.why.clone());
            }
        }
    }
    if let Some((floor, rows)) = hits.and_then(|file| file.read.as_ref().ok()) {
        for row in rows {
            if let Ok(hit) = Hit::parse(row, *floor)
                && hit.low_confidence
                && hit.call_evidence.is_none()
            {
                let mut why = Vec::new();
                if let Some(g) = hit.gq.filter(|g| *g < floor.gq) {
                    why.push(format!("GQ {g} < {}", floor.gq));
                }
                if let Some(d) = hit.dp.filter(|d| *d < floor.dp) {
                    why.push(format!("DP {d} < {}", floor.dp));
                }
                add(
                    trimmed_key(&hit.chrom, hit.pos, &hit.reference, &hit.alt),
                    why,
                );
            }
        }
    }
    out
}

/// The sample's own call of one CPSR allele, from the VCF CPSR read.
struct SampleCall {
    gq: Option<i128>,
    dp: Option<i128>,
    why: Vec<String>,
    /// The checked genotype's zygosity for this ALT, in CPSR's words
    /// (`het`, `hom_alt`, or `hemi` for a one-copy call), and its GT.
    zygosity: Option<(&'static str, String)>,
}

/// One ALT's share of the reads in a FORMAT/AD value (`allele` 1 for the
/// first ALT); `None` when AD is missing, not all numbers, or zero.
fn allele_share(ad: Option<&str>, allele: usize) -> Option<f64> {
    let n: Vec<i128> = ad?
        .split(',')
        .map(|x| crate::int(x).ok().filter(|v| *v >= 0))
        .collect::<Option<_>>()?;
    let tot: i128 = n.iter().sum();
    if n.len() < 2 || tot <= 0 {
        return None;
    }
    Some(*n.get(allele)? as f64 / tot as f64)
}

/// CPSR's `GENOTYPE` (`het`, `hom_alt`, `hom_ref`; `undefined` when it
/// could not tell) as a zygosity to compare with the sample's call. A
/// one-copy call and a homozygous one both hold no reference allele, which
/// CPSR calls `hom_alt`.
fn cpsr_zygosity(genotype: &str) -> Option<&'static str> {
    match genotype.to_ascii_lowercase().as_str() {
        "het" | "heterozygous" => Some("het"),
        "hom_alt" | "homalt" | "hom" | "homozygous" | "hemi" | "hemizygous" => Some("hom_alt"),
        "hom_ref" => Some("hom_ref"),
        _ => None,
    }
}

/// One pass over the sample VCF for the wanted alleles: step 23's
/// genotype check (GQ, DP, allele balance) on each, and a failed FILTER
/// or FORMAT/FT, or a genotype without the allele.
fn sample_calls(
    path: &str,
    wanted: &std::collections::HashSet<VarKey>,
    floor: &super::acmg::ClinicalFloor,
) -> Result<HashMap<VarKey, SampleCall>, String> {
    use std::collections::{BTreeMap, BTreeSet};
    let mut at: BTreeMap<&str, BTreeSet<i128>> = BTreeMap::new();
    for (chrom, pos, ..) in wanted {
        at.entry(chrom.as_str()).or_default().insert(*pos);
    }
    let mut out = HashMap::new();
    let read = text::each_line(path, |l| {
        if l.starts_with('#') || out.len() == wanted.len() {
            return;
        }
        let mut f = l.splitn(5, '\t');
        let (Some(chrom), Some(pos), _, Some(reference)) = (f.next(), f.next(), f.next(), f.next())
        else {
            return;
        };
        let chrom = chrom.strip_prefix("chr").unwrap_or(chrom);
        let Some(pos) = digits(Some(pos)) else {
            return;
        };
        let span = pos..pos + reference.len().max(1) as i128;
        if at.get(chrom).is_none_or(|p| p.range(span).next().is_none()) {
            return;
        }
        let r: Vec<&str> = l.trim_end_matches(['\r', '\n']).split('\t').collect();
        if r.len() < 5 {
            return;
        }
        for (k, alt) in r[4].split(',').enumerate() {
            let key = trimmed_key(chrom, pos, reference, alt);
            if !wanted.contains(&key) || out.contains_key(&key) {
                continue;
            }
            let (fmt, sample) = (
                r.get(8).copied().unwrap_or(""),
                r.get(9).copied().unwrap_or(""),
            );
            let (_, mut why, gq, dp, _) =
                super::acmg::call_check_allele(fmt, sample, floor, Some(k as u32 + 1));
            let filter = r.get(6).copied().unwrap_or(".");
            if !matches!(filter, "PASS" | "." | "") {
                why.push(format!("FILTER {filter}"));
            }
            let values = format_map(fmt, sample);
            if let Some(ft) = values
                .get("FT")
                .filter(|v| !matches!(**v, "PASS" | "." | ""))
            {
                why.push(format!("FT {ft}"));
            }
            // Only a complete haploid or diploid GT whose alleles the record
            // has shows the call (VCF 4.5 section 1.6.2): a missing copy
            // (`1/.`) or an allele index past the ALTs leaves it unread.
            let alts = r[4].split(',').count();
            let mut zygosity = None;
            let gt = values.get("GT").copied();
            match gt.and_then(|gt| Some((gt, og_vcf::Gt::parse(gt.as_bytes())?))) {
                None => why.push(format!("no usable GT{UNCHECKED_CALL}")),
                Some((gt, parsed)) => {
                    let ploidy = parsed.alleles.len();
                    let copies = parsed
                        .alleles
                        .iter()
                        .filter(|a| **a == Some(k as u32 + 1))
                        .count();
                    if parsed.alleles.iter().any(Option::is_none) {
                        why.push(format!(
                            "no usable GT ({gt} has a missing allele){UNCHECKED_CALL}"
                        ));
                    } else if parsed.alleles.iter().flatten().any(|a| *a as usize > alts) {
                        why.push(format!(
                            "no usable GT ({gt} names an allele the record lacks){UNCHECKED_CALL}"
                        ));
                    } else if !(1..=2).contains(&ploidy) {
                        why.push(format!(
                            "no usable GT ({gt} has ploidy {ploidy}){UNCHECKED_CALL}"
                        ));
                    } else if copies == 0 {
                        why.push(format!("genotype {gt} does not carry this allele"));
                    } else if ploidy == 1 {
                        zygosity = Some(("hemi", gt.to_owned()));
                        // A one-copy call holds only this ALT's reads, as a
                        // homozygous one does.
                        if let Some(ab) = allele_share(values.get("AD").copied(), k + 1)
                            && ab < floor.hom_ab
                        {
                            why.push(format!(
                                "alt reads {} of the depth on a hemizygous call",
                                pycompat::fmt::fixed(ab, 2)
                            ));
                        }
                    } else {
                        let z = if copies == 1 { "het" } else { "hom_alt" };
                        zygosity = Some((z, gt.to_owned()));
                    }
                }
            }
            out.insert(
                key,
                SampleCall {
                    gq,
                    dp,
                    why,
                    zygosity,
                },
            );
        }
    });
    read.map_err(|e| match e {
        text::ReadError::Os(_) => e.unreadable(path),
        text::ReadError::Other(n) => n,
    })?;
    Ok(out)
}

/// `cpsr_compare`.
fn compare(
    i: &Inputs,
    rows: &[DictRow],
    cols: &[&str],
    col: &str,
    unverified: &HashMap<VarKey, &'static str>,
    weak: &HashMap<VarKey, Vec<String>>,
    array: bool,
) -> Result<Compare, String> {
    let own = (cols.contains(&"CPSR_CLASSIFICATION") && col != "CPSR_CLASSIFICATION")
        .then_some("CPSR_CLASSIFICATION");
    let floor = i.floor.clone()?;
    let cdna: Option<HashMap<CdnaKey, Value>> = match &i.cdna {
        Some(p) => Some(cdna_checks(p)?),
        None => None,
    };
    let has_clinvar_col = cols.contains(&"CLINVAR_CLASSIFICATION");
    let classes = |r: &DictRow| {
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
        let is_plp = PLP.contains(&final_.as_str()) || PLP.contains(&mine.as_str());
        let differ = classifications_disagree(&clinvar, &mine);
        (
            final_,
            mine,
            authority.to_owned(),
            clinvar_raw.to_owned(),
            clinvar,
            is_plp,
            differ,
        )
    };
    // The sample's own call of every listed allele: CPSR's table gives
    // only its depth, which says nothing of the genotype's quality.
    let sample: Option<Result<HashMap<VarKey, SampleCall>, String>> = match &i.vcf {
        Some(Err(why)) if !array => Some(Err(why.clone())),
        Some(Ok(path)) if !array => {
            let mut wanted = std::collections::HashSet::new();
            for r in rows {
                let (.., is_plp, differ) = classes(r);
                if (is_plp || differ)
                    && let Ok(Some(h)) = cpsr_variant(cell(r, "VAR_ID"), cell(r, "GENOMIC_CHANGE"))
                {
                    wanted.insert(trimmed_key(
                        &h.chrom,
                        i128::from(h.pos),
                        &h.reference,
                        &h.alt,
                    ));
                }
            }
            let check = super::acmg::ClinicalFloor {
                call: floor,
                ..Default::default()
            };
            (!wanted.is_empty()).then(|| {
                sample_calls(path, &wanted, &check).map_err(|_| "sample VCF unreadable".to_owned())
            })
        }
        _ => None,
    };
    let (mut plp, mut disagree, mut own_benign) = (Vec::new(), Vec::new(), 0);
    let mut failed_calls = HashMap::new();
    for r in rows {
        let (final_, mine, authority, clinvar_raw, clinvar, is_plp, differ) = classes(r);
        let (authority, clinvar_raw) = (authority.as_str(), clinvar_raw.as_str());
        if PLP.contains(&final_.as_str()) && matches!(mine.as_str(), "benign" | "likely benign") {
            own_benign += 1;
        }
        if !(is_plp || differ) {
            continue;
        }
        let v = cpsr_variant(cell(r, "VAR_ID"), cell(r, "GENOMIC_CHANGE"))
            .map_err(|e| format!("ValueError: {e}"))?;
        let dp = digits(Some(stripped(r, "DP_CONTROL")));
        let trimmed = v
            .as_ref()
            .map(|h| trimmed_key(&h.chrom, i128::from(h.pos), &h.reference, &h.alt));
        // Weak-call reasons: step 06's and step 23's verdict on the
        // allele, then the sample VCF's own call of it.
        let mut why: Vec<String> = trimmed
            .as_ref()
            .and_then(|k| weak.get(k))
            .cloned()
            .unwrap_or_default();
        let mut gq = None;
        let mut call_dp = None;
        // CPSR's GENOTYPE, unless the checked call shows another one.
        let saved = stripped(r, "GENOTYPE");
        let mut genotype = Some(saved).filter(|g| !matches!(*g, "" | "." | "NA"));
        match (&sample, &trimmed) {
            (Some(Ok(calls)), Some(k)) => match calls.get(k) {
                Some(call) => {
                    gq = call.gq;
                    call_dp = call.dp;
                    if is_plp && !call.why.is_empty() {
                        failed_calls.insert(k.clone(), call.why.clone());
                    }
                    for w in &call.why {
                        if !why.contains(w) {
                            why.push(w.clone());
                        }
                    }
                    // A table older than the call, or another callset:
                    // CPSR's zygosity is not the sample's.
                    if let Some((zygosity, gt)) = &call.zygosity {
                        let cpsr = cpsr_zygosity(saved);
                        let same = cpsr.is_some_and(|c| {
                            c == *zygosity || (c == "hom_alt" && *zygosity == "hemi")
                        });
                        if !same {
                            if cpsr.is_some() {
                                why.push(format!("genotype {gt} does not match CPSR's {saved}"));
                            }
                            genotype = Some(zygosity);
                        }
                    }
                }
                None => why.push("call not found in the sample VCF".to_owned()),
            },
            (Some(Err(e)), _) => why.push(format!("{e}{UNCHECKED_CALL}")),
            // Depth alone does not show the genotype: a P/LP row whose call
            // cannot be read is held for review.
            (_, None) if is_plp && !array => {
                why.push(format!("allele not resolved{UNCHECKED_CALL}"))
            }
            (None, Some(_)) if is_plp && !array => {
                why.push(format!("no sample VCF{UNCHECKED_CALL}"))
            }
            _ => {}
        }
        let depth_checked = dp.is_some() || call_dp.is_some();
        // A weak call keeps CPSR's own low depth among its reasons.
        if let Some(d) = dp.filter(|d| !why.is_empty() && *d < floor.dp) {
            let low = format!("DP {d} < {}", floor.dp);
            if !why.contains(&low) {
                why.insert(0, low);
            }
        }
        let call_evidence = if array {
            Some(og_clinvar::ARRAY_REVIEW)
        } else {
            v.as_ref().and_then(|h| {
                unverified
                    .get(&allele_key(
                        &h.chrom,
                        i128::from(h.pos),
                        &h.reference,
                        &h.alt,
                    ))
                    .copied()
            })
        };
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
        x.insert("gene".into(), or_dot(cell(r, "SYMBOL")));
        if let Some(g) = genotype {
            x.insert("genotype".into(), Value::Str(g.to_owned()));
        }
        let inheritance = stripped(r, "CPG_MOI");
        if !matches!(inheritance, "" | "." | "NA") {
            x.insert("inheritance".into(), Value::Str(inheritance.to_owned()));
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
        if gq.is_some() {
            x.insert("gq".into(), opt_int(gq));
        }
        let weak_call = call_evidence.is_none() && !why.is_empty();
        let unchecked = call_evidence.is_none() && !depth_checked;
        x.insert(
            "low_confidence".into(),
            Value::Bool(
                call_evidence.is_some()
                    || dp.is_some_and(|d| d < floor.dp)
                    || weak_call
                    || unchecked,
            ),
        );
        if let Some(reason) = call_evidence {
            x.insert("call_evidence".into(), Value::Str(reason.to_owned()));
        }
        if weak_call {
            x.insert(
                "call_check".into(),
                Value::Array(why.into_iter().map(Value::Str).collect()),
            );
        }
        if unchecked {
            x.insert("depth_checked".into(), Value::Bool(false));
        }
        if let Some(t) = &cdna
            && is_plp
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
        if is_plp {
            plp.push(x);
        }
    }
    Ok(Compare {
        plp,
        failed_calls,
        disagreements: disagree,
        own_benign,
        own: own.map(str::to_owned),
        floor_dp: floor.dp,
        cdna: cdna.is_some(),
    })
}
