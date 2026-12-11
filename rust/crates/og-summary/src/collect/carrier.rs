//! The sample's ClinVar carrier findings and their shared genotype assessment.

use super::acmg::{same_allele, words};
use super::assets::carrier_genes;
use super::clinvar::{
    Floor, Hit, HitRecords, VarKey, condition_fields, names_dominant_condition, obj, opt_int,
};
use super::phase::{self, Call, Context, Decision, Disease, Genotype, Quality, Rule};
use super::text::{self, gt_field};
use super::two_hits::{DeletionInputs, locus_records};
use indexmap::IndexMap;
use og_clinvar::biallelic_diploid_alt_copies;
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

/// Why a call cannot carry a reading of its own yet: no read-level
/// evidence (an array row, no GQ or DP) or a GQ or DP below step 06's
/// floor. `whose` names the call ("the hypomorph", "this").
fn unreliable_call(r: &Raw, whose: &str) -> Option<String> {
    if let Some(Value::Str(reason)) = r.item.get("call_evidence") {
        return Some(format!("{whose} call is not confirmed ({reason})"));
    }
    if r.item.get("low_confidence") == Some(&Value::Bool(true)) {
        let n = |v: Option<i128>| v.map_or_else(|| ".".to_owned(), |v| v.to_string());
        return Some(format!(
            "{whose} call is low confidence (GQ {}, DP {}): check the reads",
            n(r.gq),
            n(r.dp)
        ));
    }
    None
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
                if let Some(reason) = row.call_evidence {
                    item.insert("call_evidence".into(), Value::Str(reason.to_owned()));
                }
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
        let mut hypomorphs = IndexMap::new();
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
            // A hypomorph stays set aside, but beside a P/LP allele of the
            // same gene it can be the second hit of the condition or of a milder
            // or partial form (the CFTR 5T allele, the GALT Duarte variants,
            // the RBM8A low-expression alleles of TAR syndrome). The other
            // allele's row names it and the read-backed phase between the
            // two; counting is unchanged.
            for (&i, row) in indexes.iter().zip(&result.rows) {
                let raw = &items[i];
                if raw.aside || biallelic_diploid_alt_copies(raw.gt.as_bytes()) != Some(1) {
                    continue;
                }
                let found: Vec<_> = indexes
                    .iter()
                    .zip(&result.rows)
                    .filter_map(|(&j, other)| {
                        let hypomorph = &items[j];
                        if !hypomorph.aside
                            || hypomorph.item.get("kind") != Some(&Value::Str("hypomorph".into()))
                            || !phase::has_alt(&hypomorph.gt)
                            || same_allele(&hypomorph.key, &raw.key)
                        {
                            return None;
                        }
                        // Both calls must be reliable before the pair is
                        // read: an unconfirmed or low-confidence call keeps
                        // its evidence and holds the phase and the reading.
                        let held: Vec<String> = [(hypomorph, "the hypomorph"), (raw, "this")]
                            .into_iter()
                            .filter_map(|(r, whose)| unreliable_call(r, whose))
                            .collect();
                        let copies = biallelic_diploid_alt_copies(hypomorph.gt.as_bytes());
                        let phase =
                            match (copies, row.copy, other.copy) {
                                _ if !held.is_empty() => "unknown",
                                (Some(2), _, _) => "both",
                                (_, Some((a, mine)), Some((b, theirs))) if a == b => {
                                    if mine == theirs { "cis" } else { "trans" }
                                }
                                _ => "unknown",
                            };
                        let mut entry = vec![
                            ("variant", hypomorph.item["variant"].clone()),
                            ("name", hypomorph.item["name"].clone()),
                            ("phase", Value::Str(phase.into())),
                        ];
                        if !held.is_empty() {
                            entry.push(("held", Value::Str(held.join("; "))));
                        }
                        Some(obj(entry))
                    })
                    .collect();
                if !found.is_empty() {
                    hypomorphs.insert(i, Value::Array(found));
                }
            }
            rows.extend(indexes.iter().copied().zip(result.rows));
        }
        rows.sort_by_key(|(i, _)| *i);
        let (mut carriers, mut both, mut set_aside, mut uncertain) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (raw, (i, mut row)) in items.into_iter().zip(rows) {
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
            if let Some(found) = hypomorphs.shift_remove(&i) {
                item.insert("hypomorph_also".into(), found);
            }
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
        Ok(Carrier(card))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;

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
            step35: Ok(None),
        };
        let result = Carrier::read_with_context(assets, &hits, &deletions, &context)
            .unwrap()
            .to_json();
        let Value::Object(fields) = &result else {
            panic!("{result:?}");
        };
        let Some(Value::Array(rows)) = fields.get("carriers") else {
            panic!("{result:?}");
        };
        assert_eq!(rows.len(), 2, "{result:?}");
        for row in rows {
            assert!(
                matches!(phase::interpretation(row), Some((phase::TWO, witness))
                if witness == ["chr13:20189400 A>T", "chr13:20189500 G>A"]),
                "{row:?}"
            );
        }
    }

    /// A CF-causing CFTR allele beside the 5T allele (c.1210-12T[5]), set
    /// aside as a hypomorph: the CF-causing row names 5T, its TG-dependent
    /// reading and the read-backed phase between the two.
    #[test]
    fn a_cf_causing_allele_names_the_5t_allele_and_their_phase() {
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let (cf, five_t) = (("117559600", "C", "T"), ("117548628", "GTT", "G"));
        let card = |phase: Option<&str>, cf_gt: &str, five_t_gt: &str| {
            let dir = Dir::new("cftr-5t-phase");
            let mut context = Context::production(assets);
            context.source = phase::SourceSites::Supplied;
            if let Some(verdict) = phase {
                let (cis, trans) = if verdict == "trans" { (0, 12) } else { (12, 0) };
                let file = dir.put(
                    "phase.tsv",
                    format!(
                        "{}\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tGENE\tCIS_READS\tTRANS_READS\tPHASE\n\
                         S\tchr7\t{}\t{}\t{}\t{}\t{}\t{}\tCFTR\t{cis}\t{trans}\t{verdict}\n",
                        og_bam::comphet::PROVENANCE_COLUMN,
                        five_t.0,
                        five_t.1,
                        five_t.2,
                        cf.0,
                        cf.1,
                        cf.2,
                    ),
                );
                context.load_phase(&file, "S", "phase.tsv").unwrap();
            }
            let hits = Ok((
                Floor::default(),
                [(cf, cf_gt), (five_t, five_t_gt)]
                    .map(|((pos, reference, alternate), sample)| {
                        // `GT:AD` alone has no read-level quality.
                        let format = if sample.split(':').count() == 2 {
                            "GT:AD"
                        } else {
                            "GT:GQ:DP:AD"
                        };
                        [
                            "chr7",
                            pos,
                            ".",
                            reference,
                            alternate,
                            ".",
                            "PASS",
                            "GENEINFO=CFTR:1080;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNDN=Cystic_fibrosis",
                            format,
                            sample,
                        ]
                        .map(str::to_owned)
                        .to_vec()
                    })
                    .to_vec(),
            ));
            let deletions = DeletionInputs {
                annotsv: Ok(None),
                step35: Ok(None),
            };
            Carrier::read_with_context(assets, &hits, &deletions, &context)
                .unwrap()
                .to_json()
        };
        const CF: &str = "0/1:60:30:15,15";
        for (phase, cf_gt, five_t_gt, expected, held) in [
            (Some("trans"), CF, "0/1:60:30:15,15", "trans", None),
            (Some("cis"), CF, "0/1:60:30:15,15", "cis", None),
            (None, CF, "0/1:60:30:15,15", "unknown", None),
            (None, CF, "1/1:60:30:0,30", "both", None),
            // A 5T 1/1 with no read-level quality, or below the floor, and
            // a CF-causing call below the floor beside a verified 5T 1/1:
            // the pair is held, with each call's evidence.
            (
                None,
                CF,
                "1/1:0,30",
                "unknown",
                Some("the hypomorph call is not confirmed (No genotype quality or read depth"),
            ),
            (
                None,
                CF,
                "1/1:60:5:0,5",
                "unknown",
                Some("the hypomorph call is low confidence (GQ 60, DP 5): check the reads"),
            ),
            (
                Some("trans"),
                CF,
                "0/1:60:5:3,2",
                "unknown",
                Some("the hypomorph call is low confidence (GQ 60, DP 5)"),
            ),
            (
                None,
                "0/1:60:5:3,2",
                "1/1:60:30:0,30",
                "unknown",
                Some("this call is low confidence (GQ 60, DP 5): check the reads"),
            ),
        ] {
            let card = card(phase, cf_gt, five_t_gt);
            let Value::Object(fields) = &card else {
                panic!("{card:?}");
            };
            let list = |key: &str| match fields.get(key) {
                Some(Value::Array(rows)) => rows.clone(),
                _ => Vec::new(),
            };
            // A CF-causing call below the floor is listed as uncertain.
            let carriers: Vec<_> = list("carriers")
                .into_iter()
                .chain(list("uncertain"))
                .collect();
            assert_eq!(carriers.len(), 1, "{expected}: {card:?}");
            assert_eq!(list("set_aside").len(), 1, "{expected}: {card:?}");
            let Value::Object(row) = &carriers[0] else {
                panic!("{card:?}");
            };
            assert_eq!(
                row.get("variant"),
                Some(&Value::Str("chr7:117559600 C>T".into()))
            );
            let Some(Value::Array(found)) = row.get("hypomorph_also") else {
                panic!("{expected}: {row:?}");
            };
            let [Value::Object(h)] = found.as_slice() else {
                panic!("{expected}: {found:?}");
            };
            assert_eq!(
                h.get("variant"),
                Some(&Value::Str("chr7:117548628 GTT>G".into()))
            );
            assert_eq!(h.get("phase"), Some(&Value::Str(expected.into())), "{h:?}");
            match (held, h.get("held")) {
                (None, None) => {}
                (Some(want), Some(Value::Str(got))) if got.contains(want) => {}
                _ => panic!("{expected}, held {held:?}: {h:?}"),
            }
            assert!(
                matches!(h.get("name"), Some(Value::Str(n)) if n.contains("the 5T allele") && n.contains("TG repeat")),
                "{h:?}"
            );
        }
    }
}
