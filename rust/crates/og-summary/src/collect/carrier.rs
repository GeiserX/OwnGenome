//! The sample's own carrier list: step 06's ClinVar hits in the genes of
//! `assets/carrier_genes.tsv`, one person, no partner needed. An allele the
//! list marks hypomorph or pseudodeficiency is set aside, never a carrier
//! finding on its own. The genes of autosomal recessive conditions that a
//! called deletion and a hit both reach are listed as two hits, and a hit
//! called homozygous inside a deletion is shown as hemizygous. A hit that
//! is part of step 06's combined allele, or the combined allele itself,
//! carries the note the ClinVar table prints for it. Each row also keeps
//! the condition ClinVar names for the allele (`clinvar_condition`), beside
//! the list's condition for the gene, when step 06's hits carry it.
//!
//! Each row keeps its zygosity and step 06's call quality: GQ, DP and the
//! low-confidence mark against the hits file's own call floor. A carrier
//! has one changed copy, so a row called homozygous or hemizygous is listed
//! apart (`hom_or_hemizygous`), never as a carrier. Two different
//! heterozygous hits in one recessive gene are counted as copies, the way
//! the secondary-findings card counts them: read-backed phase on different
//! copies is two hits, phase unknown is possible two hits, both on one copy
//! is one hit. A pair that needs a low-confidence call is possible two hits
//! (low-confidence call); a pair the confident calls prove alone keeps its
//! word, whatever weak call sits beside it.

use super::assets::carrier_genes;
use super::clinvar::{
    Floor, Hit, HitRecords, VarKey, allele_copies, carrier_genotype, condition_fields, obj,
    opt_int, zygosity_word,
};
use super::phase::{HetPhases, consistent_phases, half_hap, phased};
use super::text::{self, gt_field};
use super::two_hits::{DeletionInputs, Spans, Variant, gene_deletions, two_hits_from};
use indexmap::IndexMap;
use pycompat::json::Value;
use std::collections::{BTreeSet, HashMap, HashSet};

/// The section's data: the list, or why it could not be made.
#[derive(Debug, Clone, PartialEq)]
pub struct Carrier(pub Value);

/// One heterozygous carrier hit of a recessive gene, as the pair rule
/// counts it.
#[derive(Clone)]
struct Het {
    key: VarKey,
    gt: String,
    ps: Option<String>,
    /// The parts of a combined allele (step 06's `PGP_JOINED_FROM`).
    joined: Vec<VarKey>,
    low: bool,
}

/// `CHROM:POS:REF:ALT` joined by `|`, as step 06 writes `PGP_JOINED_FROM`.
fn joined_keys(r: &[String]) -> Vec<VarKey> {
    let info = r.get(7).map(String::as_str).unwrap_or("");
    let v = text::info_map(info)
        .get("PGP_JOINED_FROM")
        .copied()
        .unwrap_or("");
    v.split('|')
        .filter_map(|p| {
            let mut it = p.rsplitn(4, ':');
            let (alt, rf, pos, chrom) = (it.next()?, it.next()?, it.next()?, it.next()?);
            let pos = crate::int(pos).ok()?;
            Some((chrom.to_owned(), pos, rf.to_owned(), alt.to_owned()))
        })
        .collect()
}

/// How two or more different heterozygous hits of one gene pair up: the
/// pair word (`two hits`, `possible two hits`, none when they sit on one
/// copy) and why. `None` when fewer than two distinct alleles are left
/// once a combined allele and its parts count once. The hets are counted
/// twice, all of them and the confident ones alone: two hits when the
/// confident ones prove it; else possible two hits when the confident ones
/// still count two copies of unknown phase, whatever a low-confidence call
/// adds; else the low-confidence word when a pair needs a low-confidence
/// call.
fn het_pair(hets: &[Het]) -> Option<(Option<String>, String)> {
    let mut seen = HashSet::new();
    let distinct: Vec<&Het> = hets.iter().filter(|h| seen.insert(&h.key)).collect();
    // A combined allele and its parts count once, under the combined
    // allele, when its call is phased or at most one part is here; an
    // unphased one with two or more parts here counts through its parts,
    // which may sit on different copies.
    let present: HashSet<&VarKey> = hets.iter().map(|h| &h.key).collect();
    let mut gone: HashSet<&VarKey> = HashSet::new();
    for h in distinct.iter().filter(|h| !h.joined.is_empty()) {
        let parts: Vec<&VarKey> = h.joined.iter().filter(|k| present.contains(k)).collect();
        if phased(&h.gt, h.ps.as_deref()).is_some() || parts.len() <= 1 {
            gone.extend(parts);
        } else {
            gone.insert(&h.key);
        }
    }
    let kept: Vec<&Het> = distinct
        .into_iter()
        .filter(|h| !gone.contains(&h.key))
        .collect();
    if kept.len() < 2 {
        return None;
    }
    // Keep every confident call of an allele, including its folded parts.
    let mut firm: HashMap<&VarKey, Vec<&Het>> = HashMap::new();
    for h in hets.iter().filter(|h| !h.low) {
        if !gone.contains(&h.key) {
            firm.entry(&h.key).or_default().push(h);
        }
        if !h.joined.is_empty()
            && gone.contains(&h.key)
            && let Some(k) = h.joined.iter().find(|k| present.contains(k))
        {
            firm.entry(k).or_default().push(h);
        }
    }
    let mut all_phases = HetPhases::default();
    let mut firm_phases = HetPhases::default();
    for h in kept {
        let at = |i| (h.key.0.as_str(), h.key.1, i);
        all_phases.add(
            consistent_phases([(&*h.gt, h.ps.as_deref())]),
            half_hap(&h.gt).map(at),
        );
        let mut calls = firm.remove(&h.key).unwrap_or_default();
        if !h.joined.is_empty() {
            calls.extend(hets.iter().filter(|p| !p.low && h.joined.contains(&p.key)));
        }
        if !calls.is_empty() {
            let sets = consistent_phases(calls.iter().map(|c| (c.gt.as_str(), c.ps.as_deref())));
            let halves: BTreeSet<_> = calls
                .iter()
                .filter(|c| c.key == h.key)
                .filter_map(|c| half_hap(&c.gt))
                .collect();
            let half = (halves.len() == 1).then(|| *halves.first().unwrap());
            firm_phases.add(sets, half.map(at));
        }
    }
    let (n, proof, cis) = all_phases.finish();
    let (n_firm, proof_firm, _) = firm_phases.finish();
    let n = n.max(n_firm);
    let cis = cis.into_iter().next();
    // A pair that needs a low-confidence call is only possible until the
    // call is confirmed.
    let low = |why: String| {
        Some((
            Some("possible two hits (low-confidence call)".to_owned()),
            format!(
                "a call below the call floor (low confidence) is one of them, so confirm it first; {why}"
            ),
        ))
    };
    let unknown = "phase unknown: no read-backed phase links the variants, so they may sit on the \
                   same copy (cis)"
        .to_owned();
    match (proof_firm, proof, cis) {
        (Some(f), _, _) => Some((Some("two hits".to_owned()), f)),
        (None, Some(_), _) if n_firm >= 2 => Some((Some("possible two hits".to_owned()), unknown)),
        (None, Some(p), _) => low(p),
        (None, None, _) if n >= 2 && n_firm >= 2 => {
            Some((Some("possible two hits".to_owned()), unknown))
        }
        (None, None, _) if n >= 2 => low(unknown),
        (None, None, Some(ps)) => Some((
            None,
            format!(
                "two heterozygous variants in cis: read-backed phase puts them on the same copy \
                 (phase set {ps}), so one copy is hit"
            ),
        )),
        (None, None, None) => Some((
            None,
            "the variants sit on one copy, so one copy is hit".to_owned(),
        )),
    }
}

impl Carrier {
    /// `carrier_list_or_note`. An `Err` is the collector's note (a hit
    /// whose POS is no integer).
    pub fn read(
        assets: &str,
        hits: &Result<HitRecords, String>,
        deletions: &DeletionInputs,
    ) -> Result<Carrier, String> {
        let unavailable = |e: String| Carrier(obj([("unavailable", Value::Str(e))]));
        let genes = match carrier_genes(assets) {
            Ok(g) => g,
            Err(e) => return Ok(unavailable(e)),
        };
        // The hits file's own call floor (`##PGP_CALL_FLOOR`), as the
        // ClinVar section judges the same rows.
        let (floor, recs): (Floor, _) = match hits {
            Ok((f, r)) => (*f, r),
            Err(e) => return Ok(unavailable(e.clone())),
        };
        let mut items: Vec<IndexMap<String, Value>> = Vec::new();
        // Which list each item is on: carriers (false) or set aside (true).
        let mut aside: Vec<bool> = Vec::new();
        let mut variants: Vec<(Variant, usize)> = Vec::new();
        // The parts of each variant's combined allele, by the same index.
        let mut vjoined: Vec<Vec<VarKey>> = Vec::new();
        // The heterozygous carrier hits of each recessive gene, with the
        // items they are.
        let mut hets: IndexMap<String, Vec<(Het, usize)>> = IndexMap::new();
        for r in recs.iter().filter(|r| r.len() >= 8) {
            let row = Hit::parse(r, floor)?;
            let gt = text::gt_of(r).to_owned();
            let (copies, ploidy) = allele_copies(&gt);
            let key = row.key();
            for g in row.gene.split(',') {
                let Some(x) = genes.get(g) else { continue };
                let mut item = IndexMap::new();
                item.insert("gene".into(), Value::Str(g.to_owned()));
                item.insert("variant".into(), Value::Str(row.variant()));
                item.insert("genotype".into(), Value::Str(carrier_genotype(&gt, &row)));
                item.insert(
                    "zygosity".into(),
                    Value::Str(zygosity_word(copies, ploidy).into()),
                );
                item.insert("significance".into(), Value::Str(row.significance.clone()));
                item.insert("stars".into(), Value::Int(row.stars.into()));
                item.insert("gq".into(), opt_int(row.gq));
                item.insert("dp".into(), opt_int(row.dp));
                item.insert("low_confidence".into(), Value::Bool(row.low_confidence));
                item.insert("inheritance".into(), Value::Str(x.inheritance.clone()));
                item.insert("condition".into(), Value::Str(x.condition.clone()));
                // The list's condition is the gene's; ClinVar's is the
                // allele's, which can be another disease of the same gene.
                if let Some(c) = &row.conditions {
                    for (k, v) in condition_fields(c) {
                        item.insert(k.into(), v);
                    }
                }
                if row.combined_allele != "." {
                    item.insert(
                        "combined_allele".into(),
                        Value::Str(row.combined_allele.clone()),
                    );
                }
                let sev = x.severity.get(&key);
                if let Some(s) = sev {
                    item.insert(
                        "kind".into(),
                        s.kind.clone().map_or(Value::Null, Value::Str),
                    );
                    item.insert("name".into(), Value::Str(s.name.clone()));
                }
                let genotype = match &item["genotype"] {
                    Value::Str(s) => s.clone(),
                    _ => String::new(),
                };
                items.push(item);
                aside.push(sev.is_some());
                if sev.is_none() && x.inheritance == "AR" && copies == 1 && ploidy == 2 {
                    hets.entry(g.to_owned()).or_default().push((
                        Het {
                            key: key.clone(),
                            gt: gt.clone(),
                            ps: gt_field(r, "PS"),
                            joined: joined_keys(r),
                            low: row.low_confidence,
                        },
                        items.len() - 1,
                    ));
                }
                // A record with no alt copy called is no hit to pair.
                if copies > 0 && sev.is_none_or(|s| s.kind.as_deref() == Some("hypomorph")) {
                    variants.push((
                        Variant {
                            gene: g.to_owned(),
                            key: key.clone(),
                            chrom: row.chrom.clone(),
                            pos: row.pos,
                            text: row.variant(),
                            genotype,
                            copies,
                            ploidy,
                            gt: gt.clone(),
                            ps: gt_field(r, "PS"),
                            allele: sev.map(|s| s.name.clone()),
                        },
                        items.len() - 1,
                    ));
                    vjoined.push(joined_keys(r));
                }
            }
        }
        for list in hets.values() {
            let distinct: Vec<Het> = list.iter().map(|(h, _)| h.clone()).collect();
            let Some((word, why)) = het_pair(&distinct) else {
                continue;
            };
            for (_, at) in list {
                let item = &mut items[*at];
                if let Some(w) = &word {
                    item.insert("pair".into(), Value::Str(w.clone()));
                }
                item.insert("phase".into(), Value::Str(why.clone()));
            }
        }
        let spans: Spans = genes
            .iter()
            .map(|(g, x)| (g.clone(), x.span.clone()))
            .collect();
        let (dels, read, unread) = gene_deletions(deletions, &spans);
        let is_low = |i: usize| items[variants[i].1]["low_confidence"] == Value::Bool(true);
        // The first part of combined row j present in the gene, in
        // PGP_JOINED_FROM order. Only an unphased combination lends its
        // call to that part. The combination can use its own parts.
        let first_part = |j: usize| {
            let g = &variants[j].0.gene;
            vjoined[j]
                .iter()
                .find(|k| variants.iter().any(|(x, _)| &x.gene == g && &x.key == *k))
        };
        let pair_calls = variants.iter().enumerate().map(|(i, (v, _))| {
            if !is_low(i) {
                return (v, false, Vec::new());
            }
            let confident = variants
                .iter()
                .enumerate()
                .filter_map(|(j, (c, _))| {
                    (c.gene == v.gene
                        && !is_low(j)
                        && (vjoined[i].contains(&c.key)
                            || (c.copies >= v.copies
                                && (c.key == v.key
                                    || phased(&c.gt, c.ps.as_deref()).is_none()
                                        && first_part(j) == Some(&v.key)))))
                    .then_some(c)
                })
                .collect();
            (v, true, confident)
        });
        let found = two_hits_from(pair_calls, &dels);
        for (v, at) in &variants {
            if let Some(t) = found.hemi.get(&(v.gene.clone(), v.key.clone())) {
                let item = &mut items[*at];
                item.insert("genotype".into(), Value::Str("hemizygous".into()));
                item.insert("zygosity".into(), Value::Str("hemizygous".into()));
                item.insert(
                    "hemizygous".into(),
                    Value::Str(format!("called homozygous inside {t}")),
                );
            }
        }
        let mut rows: Vec<(&String, _)> = found.entries.iter().collect();
        rows.sort_by(|a, b| a.0.cmp(b.0));
        let two: Vec<Value> = rows
            .into_iter()
            .filter(|(g, _)| genes[*g].inheritance == "AR")
            .map(|(g, e)| {
                let mut m = e.to_json();
                m.insert("condition".into(), Value::Str(genes[g].condition.clone()));
                m.insert("inheritance".into(), Value::Str("AR".into()));
                Value::Object(m)
            })
            .collect();
        let (mut carriers, mut both, mut set_aside) = (Vec::new(), Vec::new(), Vec::new());
        for (item, a) in items.into_iter().zip(aside) {
            let zyg = match item.get("zygosity") {
                Some(Value::Str(z)) => z.clone(),
                _ => String::new(),
            };
            if a {
                set_aside.push(Value::Object(item));
            } else if matches!(zyg.as_str(), "hom" | "hemizygous") {
                // No unchanged copy left: not the pattern of a carrier.
                both.push(Value::Object(item));
            } else {
                carriers.push(Value::Object(item));
            }
        }
        let strs = |v: Vec<String>| Value::Array(v.into_iter().map(Value::Str).collect());
        Ok(Carrier(obj([
            ("genes_on_list", Value::Int(genes.len() as i128)),
            ("list", Value::Str("assets/carrier_genes.tsv".into())),
            ("carriers", Value::Array(carriers)),
            ("hom_or_hemizygous", Value::Array(both)),
            ("set_aside", Value::Array(set_aside)),
            (
                "two_hits",
                obj([
                    ("genes", Value::Array(two)),
                    ("deletions_read", strs(read)),
                    ("deletions_not_read", strs(unread)),
                ]),
            ),
        ])))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}
