//! The sample's ClinVar carrier findings and their shared genotype assessment.

use super::acmg::{same_allele, words};
use super::assets::carrier_genes;
use super::clinvar::{
    Floor, Hit, HitRecords, VarKey, condition_fields, names_dominant_condition, opt_int,
};
use super::model::obj;
use super::phase::{self, Call, Context, Decision, Disease, Genotype, Quality, Rule};
use super::text::{self, gt_field};
use super::two_hits::{DeletionInputs, locus_records};
use indexmap::IndexMap;
use pycompat::json::Value;

/// The section's data: the list, or why it could not be made.
#[derive(Debug, Clone, PartialEq)]
pub struct Carrier(pub Value);

struct Raw {
    key: VarKey,
    gt: String,
    ad: Option<String>,
    gq: Option<i128>,
    dp: Option<i128>,
    disease: Disease,
    aside: bool,
    unverified: bool,
    item: IndexMap<String, Value>,
}

/// An explicit panel condition or a recognized name for that gene's condition.
pub fn matches_condition(gene: &str, panel: &str, label: &str) -> bool {
    let name = words(label);
    if name.is_empty() {
        return false;
    }
    let explicit = panel.split_once("; and ").map_or(panel, |(names, _)| names);
    explicit
        .split(';')
        .any(|condition| words(condition) == name)
        || match gene {
            "GJB2" => is_dfnb1a(&name) || name == "autosomal recessive gjb2 related disorders",
            "DMD" => matches!(
                name.as_str(),
                "duchenne muscular dystrophy" | "becker muscular dystrophy" | "dystrophinopathy"
            ),
            "HBB" => matches!(
                name.as_str(),
                "sickle cell disease"
                    | "sickle cell anemia"
                    | "sickle cell anaemia"
                    | "sickle cell trait"
                    | "hb ss disease"
                    | "hbs disease"
                    | "hemoglobin s disease"
                    | "beta thalassemia"
                    | "beta thalassemia trait"
                    | "beta thalassemia major"
                    | "beta thalassemia intermedia"
            ),
            _ => false,
        }
}

/// Specific names for the same GJB2 recessive condition, after normalization.
pub(super) fn is_dfnb1a(name: &str) -> bool {
    matches!(
        name,
        "dfnb1a"
            | "autosomal recessive nonsyndromic hearing loss 1a"
            | "deafness autosomal recessive 1a"
            | "nonsyndromic hearing loss recessive dfnb1a"
    )
}

/// Canonical name used to compare two condition labels for one gene.
pub fn condition_key(gene: &str, label: &str) -> String {
    let name = words(label);
    if gene == "GJB2" && is_dfnb1a(&name) {
        "dfnb1a".to_owned()
    } else if gene == "HBB" && name == "sickle cell anaemia" {
        "sickle cell anemia".to_owned()
    } else {
        name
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
        Self::read_with_context(assets, hits, deletions, &Context::default())
    }

    pub(super) fn read_with_context(
        assets: &str,
        hits: &Result<HitRecords, String>,
        deletions: &DeletionInputs,
        context: &Context,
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
        let phenotypes = super::acmg::phenotypes(assets).unwrap_or_default();
        let mut items = Vec::new();
        let mut groups: IndexMap<String, Vec<usize>> = IndexMap::new();
        for r in recs {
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
                if let Some(reason) = row.evidence() {
                    item.insert("call_evidence".into(), Value::Str(reason));
                }
                Hit::put_cdna_state(row.cdna_state.as_ref(), &mut item);
                item.insert("inheritance".into(), Value::Str(x.inheritance.clone()));
                item.insert("condition".into(), Value::Str(x.condition.clone()));
                if let Some(dom) = &x.dominant {
                    item.insert("dominant".into(), Value::Str(dom.clone()));
                }
                // The list's condition is the gene's; ClinVar's is the
                // allele's, which can be another disease of the same gene.
                if let Some(c) = &row.conditions {
                    for (k, v) in condition_fields(c) {
                        item.insert(k.into(), v);
                    }
                    if let Some(p) = phenotypes.get(g) {
                        item.insert(
                            "condition_not_acmg".into(),
                            Value::Bool(p.other_disease(g, c)),
                        );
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
                let conditions = row.conditions.as_deref().unwrap_or_default();
                let dominant = x.inheritance == "AR"
                    && conditions.iter().any(|c| names_dominant_condition(&c.name));
                groups.entry(g.to_owned()).or_default().push(items.len());
                items.push(Raw {
                    key: key.clone(),
                    gt: gt.clone(),
                    ad: gt_field(r, "AD"),
                    gq: row.gq,
                    dp: row.dp,
                    disease: Disease::of(g, conditions, |condition| {
                        !dominant
                            && (matches_condition(g, &x.condition, &condition.name)
                                || phenotypes.get(g).is_some_and(|p| p.matches(condition)))
                    }),
                    aside: sev.is_some(),
                    unverified: row.call_evidence.is_some(),
                    item,
                });
            }
        }
        let (evidence, read, unread) = locus_records(deletions);
        let combined = phase::CombinedAlleles::from_hits(recs);
        let mut rows = Vec::new();
        for (gene, indexes) in &groups {
            let calls: Vec<_> = indexes
                .iter()
                .map(|&i| {
                    let raw = &items[i];
                    Call {
                        key: &raw.key,
                        gt: &raw.gt,
                        quality: Quality {
                            gq: raw.gq,
                            dp: raw.dp,
                            ad: raw.ad.as_deref(),
                            floor,
                            flagged: false,
                        },
                        disease: &raw.disease,
                        excluded: raw.aside || raw.unverified,
                        specific: false,
                        predicted: false,
                    }
                })
                .collect();
            let rule = if gene == "ABCD1" {
                Rule::Hemizygous
            } else if genes[gene].inheritance == "AR" {
                Rule::Recessive
            } else {
                Rule::Single
            };
            let mut result = phase::evaluate(gene, &calls, &evidence, context, rule, &combined);
            let held_alternates: Vec<_> = indexes
                .iter()
                .map(|&i| &items[i])
                .filter(|raw| {
                    raw.unverified && !raw.aside && !raw.disease.mismatch && phase::has_alt(&raw.gt)
                })
                .map(|raw| &raw.key)
                .collect();
            for (call, row) in calls.iter().zip(&mut result.rows) {
                if !call.excluded
                    && !call.disease.mismatch
                    && row.genotype == Genotype::Het
                    && matches!(row.decision, None | Some(Decision::Unphased(_)))
                    && held_alternates.iter().any(|key| {
                        !same_allele(key, call.key) && !combined.shares_call_sequence(key, call.key)
                    })
                {
                    // A distinct held allele needs confirmation before this can be called carrier-only.
                    row.decision = Some(Decision::Unclear);
                }
            }
            rows.extend(indexes.iter().copied().zip(result.rows));
        }
        rows.sort_by_key(|(i, _)| *i);
        let (mut carriers, mut both, mut set_aside, mut uncertain, mut x_dominant) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (raw, (_, mut row)) in items.into_iter().zip(rows) {
            // The carrier list keeps a 1/1 of unresolved copy number unknown.
            if row.genotype == Genotype::HomAsCalled {
                row.genotype = Genotype::Unknown;
            }
            if !raw.aside
                && row.genotype == Genotype::Het
                && context.verified_one_copy_x_het(&raw.key)
            {
                row.genotype = Genotype::Unknown;
                row.decision = Some(Decision::Unclear);
            }
            let mut item = raw.item;
            item.insert("genotype".into(), Value::Str(row.genotype.word().into()));
            item.insert("zygosity".into(), Value::Str(row.genotype.word().into()));
            if !raw.unverified {
                row.record(&mut item);
            }
            let mismatch = raw.disease.mismatch && row.genotype != Genotype::Reference;
            if mismatch {
                item.insert("carrier_condition_mismatch".into(), Value::Bool(true));
            }
            let dominant_x = x_dominant_gene(&item);
            let item = Value::Object(item);
            if raw.aside {
                set_aside.push(item);
            } else if mismatch
                || raw.unverified
                || row.decision == Some(Decision::Unclear)
                || row.genotype == Genotype::Unknown
            {
                uncertain.push(item);
            } else {
                match row.genotype {
                    Genotype::Hom | Genotype::Hemi => both.push(item),
                    // Two pathogenic alleles that reads place on opposite
                    // copies leave no unchanged copy, as a homozygote does.
                    Genotype::Het
                        if matches!(
                            row.decision,
                            Some(Decision::Definitive(phase::Witness::Trans(_)))
                        ) =>
                    {
                        both.push(item);
                    }
                    // One changed copy of an X-linked dominant gene can
                    // cause the condition: not a carrier result.
                    Genotype::Het if dominant_x => x_dominant.push(item),
                    Genotype::Het => carriers.push(item),
                    Genotype::Unknown | Genotype::Reference | Genotype::HomAsCalled => {}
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
                    ("genes", Value::Array(Vec::new())),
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
        if !x_dominant.is_empty()
            && let Value::Object(fields) = &mut card
        {
            fields.insert("x_dominant_het".into(), Value::Array(x_dominant));
        }
        Ok(Carrier(card))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}

/// A gene the list marks X-linked dominant, by its inheritance or its
/// dominant column: one changed copy can cause the condition in a female.
fn x_dominant_gene(item: &IndexMap<String, Value>) -> bool {
    ["inheritance", "dominant"]
        .iter()
        .any(|k| matches!(item.get(*k), Some(Value::Str(v)) if v == "XLD"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;

    fn genes_in(card: &Value, key: &str) -> Vec<String> {
        let Value::Object(fields) = card else {
            panic!("{card:?}")
        };
        match fields.get(key) {
            Some(Value::Array(rows)) => rows
                .iter()
                .map(|r| match r {
                    Value::Object(r) => match r.get("gene") {
                        Some(Value::Str(g)) => g.clone(),
                        other => panic!("{other:?}"),
                    },
                    other => panic!("{other:?}"),
                })
                .collect(),
            _ => Vec::new(),
        }
    }

    #[test]
    fn a_heterozygous_call_in_an_x_linked_dominant_gene_is_not_counted_as_a_carrier() {
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        // Two X copies measured: a female sample.
        let mut context = Context::production(assets);
        context.source = phase::SourceSites::Supplied;
        context.copies = (Some(2.0), Some(0.0));
        // PHEX is XLD by its inheritance column, GLA by its dominant column;
        // F8 is X-linked recessive, so its heterozygous call stays a carrier.
        let hits = Ok((
            Floor::default(),
            [
                ("22100000", "A", "T", "PHEX"),
                ("101400000", "G", "A", "GLA"),
                ("154900000", "C", "T", "F8"),
            ]
            .map(|(pos, reference, alternate, gene)| {
                let info = format!(
                    "GENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
                );
                [
                    "chrX",
                    pos,
                    ".",
                    reference,
                    alternate,
                    ".",
                    "PASS",
                    &info,
                    "GT:GQ:DP:AD",
                    "0/1:60:30:15,15",
                ]
                .map(str::to_owned)
                .to_vec()
            })
            .to_vec(),
        ));
        let deletions = DeletionInputs {
            annotsv: Ok(None),
            annotsv_unclassified: None,
            annotsv_doubt: None,
            step35: Ok(None),
        };
        let card = Carrier::read_with_context(assets, &hits, &deletions, &context)
            .unwrap()
            .to_json();
        assert_eq!(genes_in(&card, "carriers"), ["F8"], "{card:?}");
        assert_eq!(
            genes_in(&card, "x_dominant_het"),
            ["PHEX", "GLA"],
            "{card:?}"
        );
        assert!(genes_in(&card, "uncertain").is_empty(), "{card:?}");
    }

    #[test]
    fn gjb2_recessive_alias_passes_a_read_backed_trans_assessment() {
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let dir = Dir::new("gjb2-alias-phase");
        let phase = dir.put(
            "phase.tsv",
            format!(
                "{}\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tGENE\tCIS_READS\tTRANS_READS\tPHASE\nS\tchr13\t20189400\tA\tT\t20189500\tG\tA\tGJB2\t0\t12\ttrans\n",
                og_bam::comphet::PROVENANCE_COLUMN,
            ),
        );
        let mut context = Context::production(assets);
        context.source = phase::SourceSites::Supplied;
        context.load_phase(&phase, "S", "phase.tsv").unwrap();
        let hits = Ok((
            Floor::default(),
            [
                ("20189400", "A", "T", "DFNB1A"),
                ("20189500", "G", "A", "Deafness,_autosomal_recessive_1A"),
            ]
                .map(|(pos, reference, alternate, label)| {
                    let info = format!(
                        "GENEINFO=GJB2:1;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNDN={label}"
                    );
                    [
                        "chr13",
                        pos,
                        ".",
                        reference,
                        alternate,
                        ".",
                        "PASS",
                        &info,
                        "GT:GQ:DP:AD",
                        "0/1:60:30:15,15",
                    ]
                    .map(str::to_owned)
                    .to_vec()
                })
                .to_vec(),
        ));
        let deletions = DeletionInputs {
            annotsv: Ok(None),
            annotsv_unclassified: None,
            annotsv_doubt: None,
            step35: Ok(None),
        };
        let result = Carrier::read_with_context(assets, &hits, &deletions, &context)
            .unwrap()
            .to_json();
        let Value::Object(fields) = &result else {
            panic!("{result:?}");
        };
        // Two pathogenic alleles on opposite copies leave no unchanged copy:
        // the pair is listed apart, never counted as a carrier.
        assert_eq!(
            fields.get("carriers"),
            Some(&Value::Array(Vec::new())),
            "{result:?}"
        );
        let Some(Value::Array(rows)) = fields.get("hom_or_hemizygous") else {
            panic!("{result:?}");
        };
        assert_eq!(rows.len(), 2, "{result:?}");
        for row in rows {
            assert!(
                matches!(phase::interpretation(row), Some((phase::TWO, witness))
                if witness == ["chr13:20189400 A>T", "chr13:20189500 G>A"]),
                "{row:?}"
            );
            // Each site keeps its own heterozygous genotype.
            let Value::Object(row) = row else {
                panic!("{row:?}");
            };
            assert_eq!(row.get("genotype"), Some(&Value::Str("het".into())));
        }
    }
}
