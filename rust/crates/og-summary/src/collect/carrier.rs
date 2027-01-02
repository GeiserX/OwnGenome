//! The sample's ClinVar carrier findings and their shared genotype assessment.

use super::acmg::{explicit_disease_name, same_allele, words};
use super::assets::carrier_genes;
use super::clinvar::{
    Floor, Hit, HitRecords, VarKey, condition_fields, names_dominant_condition, opt_int,
};
use super::genes::{self, CarrierEligibility, OneCopy, symbol};
use super::model::obj;
use super::phase::{self, Call, Context, Decision, Disease, Genotype, Quality, Rule};
use super::text::{self, gt_field};
use super::two_hits::{DeletionInputs, locus_records};
use crate::gene_place::Verdict;
use indexmap::IndexMap;
/// Whether a hit's combined-allele note is the one of a combined allele, and
/// whether no phase supports it, for the readers of the summary.
pub use og_clinvar::{joined_note, unphased_combined};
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
    /// The variant lies in another gene and not in this one.
    elsewhere: bool,
    aside: bool,
    unverified: bool,
    /// The caller failed the genotype, or its reads do not fit it.
    doubted: bool,
    /// One changed copy of this gene, or of another gene of the record, can
    /// matter for the person: never a carrier result.
    one_copy: bool,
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
            _ => listed_condition_names(gene)
                .iter()
                .any(|known| holds_name(&name, known)),
        }
}

/// What the condition ClinVar gives an allele says of the panel's condition.
pub enum PanelCondition<'a> {
    Matched(&'a str),
    Unspecified,
    Other,
}

/// Use a named panel condition when one matches. ClinVar can also list
/// related conditions for the same allele. An explicit dominant assertion
/// takes precedence over the recessive-carrier interpretation. The disease
/// the ACMG secondary findings list gives the gene is not read here: for
/// most genes it is the dominant one.
pub fn panel_condition<'a>(
    gene: &str,
    inheritance: &str,
    panel: &str,
    named: &'a str,
) -> PanelCondition<'a> {
    if inheritance == "AR" && names_dominant_condition(named) {
        return PanelCondition::Other;
    }
    let mut result = PanelCondition::Unspecified;
    for label in named.split(" / ").map(str::trim) {
        if matches_condition(gene, panel, label) {
            return PanelCondition::Matched(label);
        }
        if explicit_disease_name(gene, label) {
            result = PanelCondition::Other;
        }
    }
    result
}

/// Whether an allele can be one of the two that cause the recessive condition
/// of `gene`: the gene's condition on the list is recessive, the list does not
/// set the allele aside, and `named`, ClinVar's condition for it, is not
/// another one. The exported facts, the reports and the live page all ask here.
pub fn pairs_on_list(
    gene: &str,
    inheritance: &str,
    panel: &str,
    set_aside: bool,
    named: &str,
) -> bool {
    inheritance == "AR"
        && !set_aside
        && !matches!(
            panel_condition(gene, inheritance, panel, named),
            PanelCondition::Other
        )
}

/// [`pairs_on_list`] by the carrier list this program is built with.
pub fn can_pair(gene: &str, named: &str, (chrom, pos, r, a): &phase::VKey) -> bool {
    genes::inheritance(gene)
        .zip(genes::condition(gene))
        .is_some_and(|(inheritance, panel)| {
            let set_aside = genes::sets_aside(gene, &format!("chr{chrom}:{pos}:{r}:{a}"));
            pairs_on_list(gene, inheritance, panel, set_aside, named)
        })
}

/// Whether two hits in `gene` keep the result of a single hit when the summary
/// saved no assessment of them. TET2 is the one exception to the rule for recessive
/// genes. The exported facts, the reports and the live page all ask here.
pub fn pair_stays_carrier(gene: &str) -> bool {
    gene == "TET2"
}

/// Whether every disease `labels` names is the gene's own condition, and at
/// least one is. A record of two overlapping genes can name a disease of each.
pub fn names_only_own_condition<'a>(
    gene: &str,
    panel: &str,
    labels: impl IntoIterator<Item = &'a str>,
) -> bool {
    let mut own = false;
    for label in labels {
        if matches_condition(gene, panel, label) {
            own = true;
        } else if explicit_disease_name(gene, label) {
            return false;
        }
    }
    own
}

/// Whether `name` holds `known` as whole words. A type number after it is
/// another condition, often of another gene: type 1 of catecholaminergic
/// polymorphic ventricular tachycardia is the dominant one of RYR2.
fn holds_name(name: &str, known: &str) -> bool {
    format!(" {name} ")
        .split_once(&format!(" {known} "))
        .is_some_and(|(_, rest)| {
            !rest.starts_with("type ") && !rest.starts_with(|c: char| c.is_ascii_digit())
        })
}

/// The recessive or X-linked condition of these genes of the ACMG secondary
/// findings list, under the names ClinVar uses. A label matches when it holds
/// one of them ([`holds_name`]), so a subtype such as "late-onset" is the same
/// condition.
fn listed_condition_names(gene: &str) -> &'static [&'static str] {
    match gene {
        "ABCD1" => &["adrenoleukodystrophy", "adrenomyeloneuropathy"],
        "ATP7B" => &["wilson disease", "hepatolenticular degeneration"],
        "CASQ2" => &[
            "catecholaminergic polymorphic ventricular tachycardia",
            "catecholaminergic polymorphic ventricular tachycardia 2",
        ],
        "TRDN" => &[
            "catecholaminergic polymorphic ventricular tachycardia",
            "catecholaminergic polymorphic ventricular tachycardia 5",
        ],
        "GAA" => &[
            "pompe disease",
            "glycogen storage disease type ii",
            "glycogen storage disease ii",
            "acid maltase deficiency",
            "acid alpha glucosidase deficiency",
        ],
        "HFE" => &[
            "hemochromatosis",
            "haemochromatosis",
            "hemochromatosis type 1",
            "haemochromatosis type 1",
        ],
        "MUTYH" => &[
            "mutyh associated polyposis",
            "familial adenomatous polyposis 2",
        ],
        "OTC" => &["ornithine carbamoyltransferase deficiency"],
        "RPE65" => &[
            "leber congenital amaurosis",
            "leber congenital amaurosis 2",
            "retinitis pigmentosa 20",
        ],
        _ => &[],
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

/// GJB2 p.Arg75Trp (ClinVar 17011), by its site on GRCh38 or by a name of it
/// in `names`: the ID and INFO columns of its record, or its rsIDs. ClinVar
/// holds dominant and recessive assertions for it, so a recessive name that
/// reaches a hit does not settle which one applies, alone or beside others:
/// the allele is always left for review.
pub fn gjb2_arg75trp(
    gene: &str,
    names: &[&str],
    chrom: &str,
    pos: i128,
    reference: &str,
    alternate: &str,
) -> bool {
    const NAMES: [&str; 7] = [
        "rs104894402",
        "104894402",
        "c.223c>t",
        "p.arg75trp",
        "arg75trp",
        "p.r75w",
        "r75w",
    ];
    let named = |text: &&str| {
        text.split(';').any(|id| id.trim() == "17011")
            || text
                .split(|c: char| !(c.is_ascii_alphanumeric() || matches!(c, '.' | '>' | '_')))
                .any(|word| NAMES.iter().any(|name| word.eq_ignore_ascii_case(name)))
    };
    symbol(gene) == "GJB2"
        && (names.iter().any(named)
            || (matches!(chrom, "chr13" | "13" | "NC_000013.11" | "CM000675.2")
                && pos == 20_189_359
                && reference.eq_ignore_ascii_case("G")
                && alternate.eq_ignore_ascii_case("A")))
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
            let symbols: Vec<&str> = row.gene.split(',').collect();
            let matters = |g: &str| -> Option<OneCopy> {
                match genes.get(g) {
                    Some(x) => {
                        CarrierEligibility::of_row(g, &x.inheritance, x.dominant.as_deref(), None)
                            .one_copy()
                    }
                    None => CarrierEligibility::of_gene(g, None).one_copy(),
                }
            };
            let elsewhere = row.elsewhere().map_or_else(Vec::new, |(held, _)| held);
            for g in symbols.iter().copied() {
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
                if let Some(n) = row.neighbour_for_gene(g) {
                    item.insert("neighbour".into(), Value::Str(n));
                }
                let sev = x.severity.get(&key);
                if let Some(s) = sev {
                    item.insert(
                        "kind".into(),
                        s.kind.clone().map_or(Value::Null, Value::Str),
                    );
                    item.insert("name".into(), Value::Str(s.name.clone()));
                }
                if let Some(doubt) = &row.call_doubt {
                    item.insert("call_doubt".into(), Value::Str(doubt.clone()));
                }
                if row.phase_unresolved {
                    item.insert("phase_unresolved".into(), Value::Bool(true));
                }
                let conditions = row.conditions.as_deref().unwrap_or_default();
                let labels = || conditions.iter().map(|c| c.name.as_str());
                // Genes can overlap. A gene of this record in which one changed
                // copy can matter counts for each of the others, unless ClinVar
                // names only the condition of this gene, or the variant lies
                // in another gene than that one.
                let names_other = |other: &str| {
                    genes.get(other).is_some_and(|o| {
                        labels().any(|name| matches_condition(other, &o.condition, name))
                    })
                };
                let only_own = names_only_own_condition(g, &x.condition, labels());
                let other = symbols.iter().copied().find(|other| {
                    *other != g
                        && !elsewhere.contains(other)
                        && matters(other).is_some()
                        && (!only_own || names_other(other))
                });
                if let Some(other) = other {
                    item.insert("dominant_gene".into(), Value::Str(other.to_owned()));
                }
                let dominant = x.inheritance == "AR"
                    && conditions.iter().any(|c| names_dominant_condition(&c.name));
                let arg75trp = gjb2_arg75trp(
                    g,
                    &[&r[2], &r[7]],
                    &row.chrom,
                    row.pos,
                    &row.reference,
                    &row.alt,
                );
                // The disease the ACMG list gives the gene is not read here: it
                // can be another one, or another type of the listed one.
                let matches = |condition: &super::clinvar::Condition| {
                    !dominant && matches_condition(g, &x.condition, &condition.name)
                };
                let mut disease = Disease::of(g, conditions, matches);
                disease.mismatch |= arg75trp;
                let mut elsewhere = false;
                // A variant of an overlapping gene is held for review like a
                // condition mismatch, and marked apart from one: ClinVar may
                // have named no condition.
                match row.verdict(g, matches) {
                    Verdict::Counts(None) => {}
                    Verdict::Counts(Some(note)) => {
                        item.insert("gene_note".into(), Value::Str(note));
                    }
                    Verdict::Held(note) => {
                        (disease.mismatch, elsewhere) = (true, true);
                        item.insert("gene_note".into(), Value::Str(note));
                    }
                }
                groups.entry(g.to_owned()).or_default().push(items.len());
                items.push(Raw {
                    key: key.clone(),
                    gt: gt.clone(),
                    ad: gt_field(r, "AD"),
                    gq: row.gq,
                    dp: row.dp,
                    disease,
                    elsewhere,
                    aside: sev.is_some(),
                    unverified: row.call_evidence.is_some(),
                    doubted: row.call_doubt.is_some(),
                    one_copy: other.is_some()
                        || matches!(matters(g), Some(OneCopy::Dominant | OneCopy::Risk)),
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
                            flagged: raw.doubted,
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
                let flag = if raw.elsewhere {
                    "carrier_gene_elsewhere"
                } else {
                    "carrier_condition_mismatch"
                };
                item.insert(flag.into(), Value::Bool(true));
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
                    // Nor is one that can matter in another way: a person
                    // has to read which one applies.
                    Genotype::Het if raw.one_copy => uncertain.push(item),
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
    let s = |k: &str| match item.get(k) {
        Some(Value::Str(v)) => Some(v.as_str()),
        _ => None,
    };
    CarrierEligibility::of_row(
        s("gene").unwrap_or(""),
        s("inheritance").unwrap_or(""),
        s("dominant"),
        None,
    )
    .is_x_dominant()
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

    /// G6PD and IKBKG overlap on chrX, and one changed copy of IKBKG causes
    /// incontinentia pigmenti in a female.
    #[test]
    fn an_x_linked_dominant_gene_holds_the_call_for_the_gene_it_overlaps() {
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let mut context = Context::production(assets);
        context.source = phase::SourceSites::Supplied;
        context.copies = (Some(2.0), Some(0.0));
        let groups = |genes: &str, conditions: &str| {
            let info = format!("GENEINFO={genes}:1;CLNSIG=Pathogenic;CLNDN={conditions}");
            let hit = [
                "chrX",
                "154543000",
                ".",
                "A",
                "C",
                ".",
                "PASS",
                &info,
                "GT:GQ:DP:AD",
                "0/1:60:30:15,15",
            ];
            let hits = Ok((Floor::default(), vec![hit.map(str::to_owned).to_vec()]));
            let deletions = DeletionInputs {
                annotsv: Ok(None),
                annotsv_unclassified: None,
                annotsv_doubt: None,
                step35: Ok(None),
            };
            let card = Carrier::read_with_context(assets, &hits, &deletions, &context)
                .unwrap()
                .to_json();
            ["carriers", "x_dominant_het", "uncertain"].map(|key| genes_in(&card, key).join(","))
        };
        let own = "Class_I_glucose-6-phosphate_dehydrogenase_deficiency";
        let both = format!("{own}|Incontinentia_pigmenti");
        for genes in ["G6PD:2539|IKBKG", "IKBKG:8517|G6PD", "g6pd:2539|ikbkg "] {
            for conditions in ["not_provided", &both] {
                assert_eq!(
                    groups(genes, conditions),
                    ["", "IKBKG", "G6PD"],
                    "{genes} {conditions}"
                );
            }
            // ClinVar names the condition of G6PD alone: that settles it.
            assert_eq!(groups(genes, own)[0], "G6PD", "{genes}");
        }
        assert_eq!(groups("G6PD", "not_provided"), ["G6PD", "", ""]);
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
