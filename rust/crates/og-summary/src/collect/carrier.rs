//! The sample's ClinVar carrier findings and their shared genotype assessment.

use super::assets::carrier_genes;
use super::clinvar::{Floor, Hit, HitRecords, VarKey, condition_fields, obj, opt_int};
use super::phase::{self, Call, Finding, Genotype, Quality, Rule};
use super::text::{self, gt_field};
use super::two_hits::{DeletionInputs, Spans, gene_deletions};
use indexmap::IndexMap;
use pycompat::json::Value;

/// The section's data: the list, or why it could not be made.
#[derive(Debug, Clone, PartialEq)]
pub struct Carrier(pub Value);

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

struct Raw {
    key: VarKey,
    gt: String,
    ps: Option<String>,
    ad: Option<String>,
    gq: Option<i128>,
    dp: Option<i128>,
    joined: Vec<VarKey>,
    hypomorph: Option<String>,
    aside: bool,
    item: IndexMap<String, Value>,
}

impl Carrier {
    /// `carrier_list_or_note`. An `Err` is the collector's note (a hit
    /// whose POS is no integer).
    pub fn read(
        assets: &str,
        hits: &Result<HitRecords, String>,
        deletions: &DeletionInputs,
    ) -> Result<Carrier, String> {
        Self::read_with_copies(assets, hits, deletions, None)
    }

    pub(super) fn read_with_copies(
        assets: &str,
        hits: &Result<HitRecords, String>,
        deletions: &DeletionInputs,
        copies: Option<(f64, f64)>,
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
        let mut items = Vec::new();
        let mut groups: IndexMap<String, Vec<usize>> = IndexMap::new();
        for r in recs.iter().filter(|r| r.len() >= 8) {
            let row = Hit::parse(r, floor)?;
            let gt = text::gt_of(r).to_owned();
            let key = row.key();
            for g in row.gene.split(',') {
                let Some(x) = genes.get(g) else { continue };
                let mut item = IndexMap::new();
                item.insert("gene".into(), Value::Str(g.to_owned()));
                item.insert("variant".into(), Value::Str(row.variant()));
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
                let hypomorph = sev.filter(|s| s.kind.as_deref() == Some("hypomorph"));
                groups.entry(g.to_owned()).or_default().push(items.len());
                items.push(Raw {
                    key: key.clone(),
                    gt: gt.clone(),
                    ps: gt_field(r, "PS"),
                    ad: gt_field(r, "AD"),
                    gq: row.gq,
                    dp: row.dp,
                    joined: joined_keys(r),
                    hypomorph: hypomorph.map(|s| s.name.clone()),
                    aside: sev.is_some(),
                    item,
                });
            }
        }
        let spans: Spans = genes
            .iter()
            .map(|(g, x)| (g.clone(), x.span.clone()))
            .collect();
        let (dels, read, unread) = gene_deletions(deletions, &spans);
        let mut two = Vec::new();
        let mut rows = Vec::new();
        for (gene, indexes) in &groups {
            let evidence = dels.get(gene).map_or(&[][..], Vec::as_slice);
            let calls: Vec<_> = indexes
                .iter()
                .map(|&i| {
                    let raw = &items[i];
                    Call {
                        key: &raw.key,
                        gt: &raw.gt,
                        ps: raw.ps.as_deref(),
                        joined: &raw.joined,
                        quality: Quality {
                            gq: raw.gq,
                            dp: raw.dp,
                            ad: raw.ad.as_deref(),
                            floor,
                            flagged: false,
                        },
                        hypomorph: raw.hypomorph.as_deref(),
                        excluded: raw.aside && raw.hypomorph.is_none(),
                        specific: false,
                        predicted: false,
                    }
                })
                .collect();
            let rule = if genes[gene].inheritance == "AR" {
                Rule::Recessive
            } else {
                Rule::Single
            };
            let result = phase::evaluate(&calls, evidence, copies, rule);
            if let Some((variant, deletion)) = result.deletion
                && let Some(finding) = result.finding
            {
                let raw = &items[indexes[variant]];
                two.push(obj([
                    ("gene", Value::Str(gene.clone())),
                    ("variant", raw.item["variant"].clone()),
                    (
                        "genotype",
                        Value::Str(result.rows[variant].genotype.word().into()),
                    ),
                    ("condition", raw.item["condition"].clone()),
                    ("inheritance", raw.item["inheritance"].clone()),
                    (
                        "allele",
                        raw.hypomorph.clone().map_or(Value::Null, Value::Str),
                    ),
                    ("deletion", Value::Str(evidence[deletion].text.clone())),
                    (
                        "verdict",
                        Value::Str(finding.pair().unwrap_or("unclear").into()),
                    ),
                    ("interpretation", Value::Str(finding.message().into())),
                    (
                        "why",
                        Value::Str(
                            result
                                .proof
                                .clone()
                                .unwrap_or_else(|| finding.message().into()),
                        ),
                    ),
                ]));
            }
            for (&i, row) in indexes.iter().zip(result.rows) {
                rows.push((i, row, result.finding, result.proof.clone()));
            }
        }
        rows.sort_by_key(|(i, _, _, _)| *i);
        let (mut carriers, mut both, mut set_aside, mut uncertain) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (raw, (_, row, finding, proof)) in items.into_iter().zip(rows) {
            let mut item = raw.item;
            item.insert("genotype".into(), Value::Str(row.genotype.word().into()));
            item.insert("zygosity".into(), Value::Str(row.genotype.word().into()));
            if let Some(word) = row.interpretation {
                item.insert("interpretation".into(), Value::Str(word.into()));
            }
            if row.genotype != Genotype::Unknown
                && row.genotype != Genotype::Reference
                && let Some(finding) = finding
                && finding.pair().is_some()
            {
                let pair = if finding == Finding::Two {
                    "two hits"
                } else {
                    "possible two hits"
                };
                item.insert("pair".into(), Value::Str(pair.into()));
                if let Some(proof) = proof {
                    item.insert("phase".into(), Value::Str(proof));
                }
            }
            let item = Value::Object(item);
            if raw.aside {
                set_aside.push(item);
            } else if finding == Some(Finding::Unclear) && row.genotype != Genotype::Reference
                || row.genotype == Genotype::Unknown
            {
                uncertain.push(item);
            } else {
                match row.genotype {
                    Genotype::Hom | Genotype::Hemi => both.push(item),
                    Genotype::Het => carriers.push(item),
                    Genotype::Unknown | Genotype::Reference => {}
                }
            }
        }
        let strs = |v: Vec<String>| Value::Array(v.into_iter().map(Value::Str).collect());
        let mut card = obj([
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
        ]);
        if !uncertain.is_empty()
            && let Value::Object(fields) = &mut card
        {
            fields.insert("uncertain".into(), Value::Array(uncertain));
        }
        Ok(Carrier(card))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}
