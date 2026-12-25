use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::Path;

use pycompat::json::Value;

use super::{Ctx, get, has_older, int, list, obj, origin, put, s, section, text};
use crate::panels::Carrier;
use crate::rules::{clean_text, fact_id, gene_ok};
use og_summary::collect::{
    acmg::{Phenotype, explicit_disease_name},
    carrier::{condition_key, matches_condition},
    clinvar::names_dominant_condition,
    phase,
};
use og_summary::secondary_findings;

/// The schema's `inheritance` for a table's value, when it has one.
/// CYP21A2 Q318X (c.955C>T) as step 35's GRCh38 copy-number catalog defines
/// it, the site og couple sets aside too. Q318X often sits on a chromosome
/// with a duplicated CYP21A2 copy beside a working one, and short reads
/// cannot place it on a copy.
fn cyp21a2_q318x(chrom: &str, pos: u64, r: &str, a: &str) -> bool {
    static SITE: std::sync::LazyLock<(String, og_cn::catalog::PsvSite)> =
        std::sync::LazyLock::new(|| {
            let locus = super::structural::cn_locus("CYP21A2");
            let site = locus
                .psv
                .into_iter()
                .find(|site| site.name == "PSV_Q318X")
                .expect("CYP21A2 defines the Q318X PSV");
            (locus.chrom, site)
        });
    let (site_chrom, site) = &*SITE;
    let plain = |c: &str| c.strip_prefix("chr").unwrap_or(c).to_owned();
    plain(chrom) == plain(site_chrom)
        && i64::try_from(pos).ok() == Some(site.gene_pos + 1)
        && r.as_bytes().eq_ignore_ascii_case(&site.gene)
        && a.as_bytes().eq_ignore_ascii_case(&site.pseudo)
}

pub(super) fn inheritance(t: &str) -> Option<&'static str> {
    match t {
        "AD" => Some("AD"),
        "AR" => Some("AR"),
        "XL" | "XLR" | "XLD" => Some("XL"),
        "MT" => Some("MT"),
        _ => None,
    }
}

/// True when the sample is male by every source that names a sex (the
/// declared sex, step 16's and step 33's inferred sex), at least one does,
/// and neither names a sex-chromosome aneuploidy (`karyotype`, null for
/// 46,XX and 46,XY). A disagreement, an XXY reading, or a whole genome whose
/// copy numbers fit neither sex (step 16: `assessed`, and `unknown`) leaves
/// calls as the caller wrote them. An `unknown` that was not assessed says
/// nothing, unless its chrX number is over one copy: that genome may have two
/// X and only lack a chrY number. A summary without `assessed` says nothing.
pub(super) fn male_by_every_source(summary: &Value) -> bool {
    let mut sexes = vec![text(summary, &["run", "declared_sex"])];
    for name in ["sex_check", "sample_qc"] {
        if let Some(d) = section(summary, name) {
            if !matches!(get(d, &["karyotype"]), None | Some(Value::Null)) {
                return false;
            }
            let sex = text(d, &["inferred_sex"]);
            if sex == Some("unknown") && get(d, &["assessed"]) == Some(&Value::Bool(true)) {
                return false;
            }
            // One copy and the 0.3 tolerance of step 16.
            let over_one_x = || {
                text(d, &["cn_chrX"])
                    .and_then(|x| x.trim().parse::<f64>().ok())
                    .is_some_and(|x| x > 1.3)
            };
            if get(d, &["assessed"]) == Some(&Value::Bool(false)) && over_one_x() {
                return false;
            }
            sexes.push(sex);
        }
    }
    let known: Vec<&str> = sexes
        .into_iter()
        .flatten()
        .filter(|s| matches!(*s, "male" | "female"))
        .collect();
    !known.is_empty() && known.iter().all(|s| *s == "male")
}

/// The `sensitivity` of a gene in OwnHealth's sensitive `group`.
pub(super) fn sensitivity(group: Option<&str>, hide: bool) -> Value {
    match group {
        Some(g) => obj([
            ("level", s("sensitive")),
            (
                "reason",
                s(if hide && g.starts_with("acmg_sf_") {
                    "cancer_predisposition"
                } else {
                    g
                }),
            ),
        ]),
        None => obj([("level", s("normal"))]),
    }
}

fn gt_of(zygosity: &str) -> Option<&'static str> {
    match zygosity {
        "het" => Some("0/1"),
        "hom" => Some("1/1"),
        "hemi" => Some("1"),
        _ => None,
    }
}

enum CarrierCondition<'a> {
    Matched(&'a str),
    Unspecified,
    Other,
}

/// Use a named panel condition when one matches. ClinVar can also list
/// related conditions for the same allele. An explicit dominant assertion
/// takes precedence over the recessive-carrier interpretation.
fn carrier_condition<'a>(
    panel: &Carrier,
    named: &'a str,
    phenotype: Option<&Phenotype>,
) -> CarrierCondition<'a> {
    if panel.inheritance == "AR" && names_dominant_condition(named) {
        return CarrierCondition::Other;
    }
    let mut result = CarrierCondition::Unspecified;
    for label in named.split(" / ").map(str::trim) {
        if matches_condition(&panel.span.gene, &panel.condition, label)
            || phenotype.is_some_and(|p| p.matches_name(label))
        {
            return CarrierCondition::Matched(label);
        }
        if explicit_disease_name(&panel.span.gene, label) {
            result = CarrierCondition::Other;
        }
    }
    result
}

fn carrier_rows(summary: &Value) -> impl Iterator<Item = &Value> {
    section(summary, "carrier").into_iter().flat_map(|data| {
        [
            "carriers",
            "x_dominant_het",
            "hom_or_hemizygous",
            "uncertain",
        ]
        .into_iter()
        .flat_map(move |k| list(data, &[k]))
    })
}

fn clinvar_review_stars(stars: i128) -> String {
    if stars == 1 {
        "1 star".to_owned()
    } else {
        format!("{stars} stars")
    }
}

/// Combine two distinct, export-checked variants from a saved trans witness.
/// `notes` are the construct-site notes of the two hits, kept in the basis.
/// What step 06's cDNA read check says of a hit: `clear`, `flagged` or
/// `not_checked`, and why it is not clear. Only an explicit `clear` is a
/// checked hit, so a summary without the check gives `not_checked`, and so
/// does a `clear` of an earlier run (`old`). A flag stays.
fn read_check(hit: &Value, unread: Option<&str>, old: bool) -> Value {
    let status = match text(hit, &["cdna", "check"]) {
        Some("clear") if !old => "clear",
        Some("flagged") => "flagged",
        _ => "not_checked",
    };
    let mut out = obj([("status", s(status))]);
    if status != "clear" {
        let reason = text(hit, &["cdna", "note"])
            .filter(|note| !note.is_empty())
            .or((old && status == "not_checked").then_some("the read check is from an earlier run"))
            .or(unread)
            .unwrap_or("the summary holds no read check of this hit");
        put(&mut out, "reason", s(&clean_text(reason)));
    }
    out
}

/// The more doubtful read check has the higher rank.
fn read_check_rank(fact: &Value) -> u8 {
    match text(fact, &["read_check", "status"]) {
        Some("clear") => 0,
        Some("flagged") => 2,
        _ => 1,
    }
}

fn trans_fact(
    gene: &str,
    left: &Value,
    right: &Value,
    notes: [Option<&str>; 2],
    paralog_gene: bool,
) -> Option<Value> {
    let variants = [left, right].map(|f| list(f, &["variants"])[0].clone());
    if text(&variants[0], &["vrs_id"]) == text(&variants[1], &["vrs_id"]) {
        return None;
    }
    if text(left, &["category"]) != text(right, &["category"]) {
        return None;
    }
    let mut combined = left.clone();
    let name = |fact| text(fact, &["condition", "name"]).map(|name| condition_key(gene, name));
    let same_condition = name(left) == name(right)
        && get(left, &["condition", "inheritance"]) == get(right, &["condition", "inheritance"]);
    if !same_condition && let Value::Object(fields) = &mut combined {
        fields.shift_remove("condition");
    }
    let weaker_evidence = [
        text(left, &["evidence", "level"]),
        text(right, &["evidence", "level"]),
    ]
    .into_iter()
    .flatten()
    .max()
    .unwrap_or("E3");
    let phase_evidence = "The phase assessment supports variants on separate copies.";
    let review_stars = [left, right]
        .map(|fact| int(get(fact, &["evidence", "clinvar_stars"])).map(clinvar_review_stars));
    let native = match review_stars {
        [Some(first), Some(second)] => {
            format!("ClinVar review, variant 1: {first}, variant 2: {second}. {phase_evidence}")
        }
        _ => phase_evidence.to_owned(),
    };
    let evidence = obj([("level", s(weaker_evidence)), ("native", s(&native))]);
    put(&mut combined, "variants", Value::Array(variants.into()));
    // Two P/LP variants on separate copies of a recessive gene is the
    // pattern of people who have the condition, not of a carrier.
    let condition = text(&combined, &["condition", "name"])
        .unwrap_or("the recessive condition")
        .to_owned();
    let mut summary = format!(
        "Two pathogenic or likely pathogenic {gene} variants, which the phase assessment places on separate copies of the gene. In a recessive condition this is the pattern seen in people who have {condition}, so it can matter for your own health, not only for your children. Confirm both variants and their phase with clinical testing, and review the result with a clinician."
    );
    if paralog_gene {
        summary.push_str(&format!(
            " {gene} has a near-identical copy elsewhere in the genome. Short reads can place a variant in the wrong copy, so confirm both variants with a clinical test that tells the copies apart."
        ));
    }
    put(&mut combined, "summary", s(&clean_text(&summary)));
    put(&mut combined, "evidence", evidence);
    // One of the two variants not checked: the pair is not checked either.
    if read_check_rank(right) > read_check_rank(left)
        && let Some(check) = get(right, &["read_check"])
    {
        put(&mut combined, "read_check", check.clone());
    }
    let mut basis =
        "The phase assessment supports the phase. Confirm the research result clinically."
            .to_owned();
    if paralog_gene {
        basis.push_str(&format!(
            " {gene} has a near-identical copy elsewhere in the genome, so short reads may be placed in the wrong copy (checked for the gene, not this position). Confirm both variants with a clinical test that tells the copies apart."
        ));
    }
    const MAX_CONSTRUCT_NOTE: usize = 200;
    for (index, note) in notes.into_iter().enumerate() {
        if let Some(note) = note {
            let bounded: String = if note.chars().count() > MAX_CONSTRUCT_NOTE {
                let mut t: String = note.chars().take(MAX_CONSTRUCT_NOTE).collect();
                t.push_str("...");
                t
            } else {
                note.to_owned()
            };
            basis = format!("{basis} Variant {} is at {bounded}.", index + 1);
        }
    }
    put(
        &mut combined,
        "confidence",
        obj([("level", s("medium")), ("basis", s(&clean_text(&basis)))]),
    );
    Some(combined)
}

/// OwnHealth accepts a pair's fact ID only when it derives from a cited allele.
/// Prefer a free endpoint. If both are assigned, look for a free endpoint
/// through the earlier pairs before deciding the new pair cannot be represented.
fn assign_trans_id<'a>(
    pair: usize,
    endpoints: &[[&'a str; 2]],
    assigned: &mut HashMap<&'a str, usize>,
    reserved: &HashSet<String>,
    visited: &mut HashSet<&'a str>,
) -> bool {
    for id in endpoints[pair] {
        if !reserved.contains(id) && !assigned.contains_key(id) && visited.insert(id) {
            assigned.insert(id, pair);
            return true;
        }
    }
    for id in endpoints[pair] {
        if reserved.contains(id) || !visited.insert(id) {
            continue;
        }
        if let Some(previous) = assigned.get(id).copied()
            && assign_trans_id(previous, endpoints, assigned, reserved, visited)
        {
            assigned.insert(id, pair);
            return true;
        }
    }
    false
}

/// The ClinVar P/LP hits of step 06.
pub(super) fn clinvar_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(data) = section(summary, "clinvar") else {
        return;
    };
    let paralog = super::coverage::paralog_genes(summary);
    let male = male_by_every_source(summary);
    // ClinVar VariationIDs, from the hits table (its clinvar_id column).
    let mut variation: BTreeMap<String, i128> = BTreeMap::new();
    let table = dir.join(format!("clinvar/{sample}_clinvar_hits.tsv"));
    if !has_older(summary, "clinvar", "_clinvar_hits.tsv")
        && let Ok(t) = std::fs::read_to_string(&table)
    {
        for line in t.lines().skip(1) {
            let c: Vec<&str> = line.split('\t').collect();
            if let (Some(k), Some(Ok(id))) = (c.get(..4), c.get(5).map(|x| x.parse::<i128>())) {
                variation.insert(k.join(":"), id);
            }
        }
    }
    // The hits step 23 reports under ACMG SF v3.3 (its report_if rules met),
    // each with the gene it reports it under.
    let hide = secondary_findings::filtered(summary);
    let sf: HashSet<(&str, &str)> = list(
        summary,
        &["sections", "clinical", "data", "acmg_sf", "clinvar_hits"],
    )
    .iter()
    .filter(|h| get(h, &["condition_not_acmg"]) != Some(&Value::Bool(true)))
    .filter(|h| !og_summary::collect::acmg::saved_assessment_needs_review(h))
    .filter_map(|h| Some((text(h, &["variant"])?, text(h, &["gene"])?)))
    .collect();
    let condition_mismatch =
        |hit: &Value| get(hit, &["condition_not_acmg"]) == Some(&Value::Bool(true));
    let acmg_cards: [&[&str]; 2] = [
        &["sections", "clinical", "data", "acmg_sf"],
        &["sections", "acmg_sf", "data"],
    ];
    let mismatches: HashSet<_> = acmg_cards
        .into_iter()
        .filter_map(|path| get(summary, path))
        .flat_map(|card| {
            ["clinvar_hits", "not_reported"]
                .into_iter()
                .flat_map(move |key| list(card, &[key]))
        })
        .filter(|hit| condition_mismatch(hit))
        .filter_map(|hit| Some((text(hit, &["variant"])?, text(hit, &["gene"])?)))
        .collect();
    let primary: HashSet<(&str, &str)> = if hide {
        list(summary, &["sections", "cpsr", "data", "plp"])
            .iter()
            .filter_map(|h| Some((text(h, &["variant"])?, text(h, &["gene"])?)))
            .collect()
    } else {
        HashSet::new()
    };
    let mut carrier_by_gene = BTreeMap::<&str, BTreeMap<&str, &Value>>::new();
    for row in carrier_rows(summary) {
        if let (Some(gene), Some(variant)) = (text(row, &["gene"]), text(row, &["variant"])) {
            carrier_by_gene
                .entry(gene)
                .or_default()
                .insert(variant, row);
        }
    }
    let mut trans_facts = BTreeMap::<
        &str,
        (
            BTreeMap<String, (Value, Option<String>)>,
            BTreeSet<[&str; 2]>,
        ),
    >::new();
    let floor_gq = int(get(data, &["call_floor", "GQ"])).unwrap_or(30);
    let floor_dp = int(get(data, &["call_floor", "DP"])).unwrap_or(10);
    let cdna_unread = text(data, &["cdna_unread"]);
    let old_check = has_older(summary, "clinvar", "_clinvar_cdna_check.tsv");
    for h in list(data, &["hits"]) {
        let (Some(chrom), Some(pos), Some(r), Some(a)) = (
            text(h, &["chrom"]),
            int(get(h, &["pos"])).and_then(|p| u64::try_from(p).ok()),
            text(h, &["ref"]),
            text(h, &["alt"]),
        ) else {
            continue;
        };
        let at = format!("{chrom}:{pos} {r}>{a}");
        let sig = text(h, &["significance"]).unwrap_or_default();
        let lower = sig.to_ascii_lowercase();
        if !lower.contains("pathogenic") || lower.contains("conflicting") {
            continue;
        }
        // ClinVar can name several genes: take the one step 23 reports the
        // hit under, else one on the carrier list, else the first.
        let genes: Vec<&str> = text(h, &["gene"])
            .unwrap_or_default()
            .split(['|', ',', '&', ';'])
            .map(str::trim)
            .collect();
        if hide && genes.iter().any(|gene| secondary_findings::hides(gene)) {
            continue;
        }
        let is_sf = |g: &str| !hide && sf.contains(&(at.as_str(), g));
        let is_primary = |g: &str| primary.contains(&(at.as_str(), g));
        let gene = genes
            .iter()
            .find(|g| is_sf(g) || is_primary(g))
            .or_else(|| genes.iter().find(|g| ctx.panels.carrier_gene(g).is_some()))
            .or(genes.first())
            .copied()
            .unwrap_or_default()
            .to_owned();
        if !gene_ok(&gene) {
            let locus = format!("{chrom}:{pos}");
            let reason = if gene.is_empty() {
                "ClinVar names no gene here".to_owned()
            } else {
                format!("OwnHealth does not accept the gene name {gene:?}")
            };
            ctx.leave_out(&locus, &format!("{sig} {at}"), &reason);
            continue;
        }
        if genes.contains(&"CYP21A2") && cyp21a2_q318x(chrom, pos, r, a) {
            ctx.leave_out(
                "CYP21A2",
                &format!("{sig} CYP21A2 {at} (Q318X)"),
                "carrier status requires CYP21A2 copy assignment: Q318X often sits on a chromosome with a duplicated, working CYP21A2 copy, and short reads cannot place it on one copy",
            );
            continue;
        }
        if condition_mismatch(h) || mismatches.contains(&(at.as_str(), gene.as_str())) {
            ctx.leave_out(
                &gene,
                &format!("{sig} {gene} {at}"),
                "the ClinVar condition needs review before assigning a panel condition",
            );
            continue;
        }
        let lacks_read_quality = int(get(h, &["gq"])).is_none() && int(get(h, &["dp"])).is_none();
        if let Some(reason) = text(h, &["call_evidence"])
            .or_else(|| lacks_read_quality.then_some("No genotype quality or read depth"))
        {
            ctx.leave_out(&gene, &format!("{sig} {gene} {at}"), reason);
            continue;
        }
        let zygosity = text(h, &["genotype"]).unwrap_or("unknown");
        let vrs_id = match ctx.vrs_id(chrom, pos, r, a) {
            Ok(id) => id,
            Err(e) => {
                ctx.leave_out(
                    &gene,
                    &format!("{sig} {gene} {at}"),
                    &format!("no VRS identifier ({e})"),
                );
                continue;
            }
        };
        let carrier = ctx.panels.carrier_gene(&gene);
        let named_condition = text(h, &["clinvar_condition"]).unwrap_or_default();
        let in_panel = carrier.is_some_and(|c| c.span.holds(chrom, pos));
        let carrier_row = carrier_by_gene
            .get_key_value(gene.as_str())
            .and_then(|(&gene, rows)| Some((gene, *rows.get(at.as_str())?)));
        let carrier_mismatch = carrier_row
            .and_then(|(_, row)| get(row, &["carrier_condition_mismatch"]))
            == Some(&Value::Bool(true));
        let condition = if carrier_mismatch {
            CarrierCondition::Other
        } else {
            carrier.map_or(CarrierCondition::Other, |c| {
                carrier_condition(c, named_condition, ctx.panels.acmg_phenotypes.get(&gene))
            })
        };
        let matched_condition = match condition {
            CarrierCondition::Matched(name) => Some(name),
            _ => None,
        };
        let assessment = carrier_row.and_then(|(_, row)| phase::interpretation(row));
        let phase_unresolved = assessment
            .as_ref()
            .is_some_and(|(meaning, _)| *meaning == phase::UNCLEAR);
        let assessed_genotype = carrier_row.and_then(|(_, row)| text(row, &["genotype"]));
        let genotype_unclear =
            phase_unresolved && (gt_of(zygosity).is_none() || assessed_genotype != Some(zygosity));
        let x_het = in_panel
            && zygosity == "het"
            && carrier.is_some_and(|c| matches!(c.inheritance.as_str(), "XL" | "XLR" | "XLD"));
        let ar_het =
            in_panel && zygosity == "het" && carrier.is_some_and(|c| c.inheritance == "AR");
        // Step 06's cDNA read check: a flag says the reads may come from
        // spliced cDNA or a lab construct, not the person's germline, so the
        // call is low confidence and never a carrier or phase-pair fact. A
        // known construct site alone is only a note: a real carrier is
        // possible there.
        let cdna_flagged = text(h, &["cdna", "check"]) == Some("flagged");
        let construct = text(h, &["cdna", "construct"]).filter(|c| !c.is_empty());
        let carrier_het = ar_het
            && !cdna_flagged
            && !matches!(condition, CarrierCondition::Other)
            && assessment.is_none()
            && carrier_row.is_none_or(|(_, row)| text(row, &["genotype"]) == Some("het"))
            && !is_primary(&gene);
        let key = format!("{chrom}:{pos}:{r}:{a}");
        // At any zygosity: two copies of a hypomorph or a pseudodeficiency
        // allele do not cause the panel's disease on their own either.
        if let Some((_, kind)) = carrier
            .and_then(|c| c.set_aside.iter().find(|(k, _)| *k == key))
            .filter(|_| in_panel && !is_primary(&gene) && !is_sf(&gene))
        {
            ctx.leave_out(
                &gene,
                &format!("{sig} {gene} {at}"),
                &format!(
                    "a {kind} allele, which the carrier list sets aside: never a carrier or disease finding on its own, even on both copies"
                ),
            );
            continue;
        }
        let category = if is_sf(&gene) {
            "acmg_sf"
        } else if carrier_het {
            "carrier"
        } else {
            "monogenic_pathogenic"
        };
        let group = ctx.panels.sensitive_group(&gene).map(str::to_owned);
        if group.is_some() && !ctx.panels.in_sensitive_span(chrom, pos) {
            ctx.leave_out(
                &gene,
                &format!("{sig} {gene} {at}"),
                &format!("outside OwnHealth's span of {gene}, which gates its lookups"),
            );
            continue;
        }
        let stars = int(get(h, &["stars"])).unwrap_or(0).clamp(0, 4);
        let level = match stars {
            2.. => "E1",
            1 => "E2",
            _ => "E3",
        };
        let (dp, gq) = (int(get(h, &["dp"])), int(get(h, &["gq"])));
        let low = get(h, &["low_confidence"]) == Some(&Value::Bool(true));
        let (mut conf, mut basis) = match (dp, gq) {
            _ if genotype_unclear => (
                "medium",
                format!(
                    "The observed site call was {zygosity}. The carrier assessment could not resolve the genotype."
                ),
            ),
            _ if ctx.vcf_only => (
                "medium",
                "a call from a VCF given as input; the reads were not checked here".to_owned(),
            ),
            (Some(d), Some(g)) if !low && g >= floor_gq && d >= floor_dp => {
                ("high", format!("GQ {g}, DP {d}"))
            }
            (Some(d), Some(g)) => (
                "medium",
                format!("GQ {g}, DP {d}: below the call floor of GQ {floor_gq} and DP {floor_dp}"),
            ),
            _ => (
                "medium",
                "no depth or genotype quality on the call".to_owned(),
            ),
        };
        if cdna_flagged {
            conf = "low";
            basis = format!(
                "{basis}; the cDNA read check flagged it: {}",
                text(h, &["cdna", "note"])
                    .filter(|n| !n.is_empty())
                    .unwrap_or("possible cDNA/transgene contamination: check the reads")
            );
        }
        let construct_note =
            construct.map(|c| format!("a known lab-construct site ({c}): check the reads"));
        if let Some(note) = &construct_note {
            basis = format!("{basis}; {note}");
        }
        // GQ and DP do not measure whether a read belongs to this gene or to
        // a near-identical copy: a gene the coverage map marks paralog keeps
        // its call at medium at most, with the reason. The check is per gene,
        // as the callability catalogue measures it, not per position.
        let paralog_gene = paralog.contains(&gene);
        if paralog_gene {
            basis.push_str(&format!(
                "; {gene} has a near-identical copy elsewhere in the genome, so short reads may be placed in the wrong copy (checked for the gene, not this position)"
            ));
            if conf == "high" {
                conf = "medium";
            }
        }
        // A male has one copy of chrX and chrY outside the PARs: DeepVariant's
        // haploid call there is GT 1/1 (and og-clinvar reads it "hom"), but
        // it is one copy. Exported as hemizygous only when the sample is
        // male by every source that names a sex and no sex-chromosome
        // aneuploidy is named; a het call is never recoded.
        let zygosity = if !genotype_unclear
            && male
            && matches!(zygosity, "hom" | "1")
            && ctx.panels.haploid_in_male(chrom, pos)
        {
            "hemi"
        } else {
            zygosity
        };
        let mut genotype = obj([
            ("call_state", s("alt")),
            (
                "zygosity",
                s(if !genotype_unclear && gt_of(zygosity).is_some() {
                    zygosity
                } else {
                    "unknown"
                }),
            ),
        ]);
        if !genotype_unclear && let Some(g) = gt_of(zygosity) {
            put(&mut genotype, "gt", s(g));
        }
        if let Some(d) = dp {
            put(&mut genotype, "dp", Value::Int(d));
        }
        if let Some(g) = gq {
            put(&mut genotype, "gq", Value::Int(g));
        }
        let mut variant = obj([
            ("chrom", s(chrom)),
            ("pos", Value::Int(i128::from(pos))),
            ("ref", s(r)),
            ("alt", s(a)),
        ]);
        if let Some(rs) = list(h, &["rsids"]).iter().find_map(|x| match x {
            Value::Str(t)
                if t.starts_with("rs")
                    && t[2..].bytes().all(|b| b.is_ascii_digit())
                    && t.len() > 2 =>
            {
                Some(t.clone())
            }
            _ => None,
        }) {
            put(&mut variant, "rsid", Value::Str(rs));
        }
        put(&mut variant, "vrs_id", s(&vrs_id));
        if let Some(id) = variation.get(&format!("{chrom}:{pos}:{r}:{a}")) {
            put(&mut variant, "clinvar_variation_id", Value::Int(*id));
        }
        put(&mut variant, "genotype", genotype);
        let star_text = clinvar_review_stars(stars);
        let call_label = if genotype_unclear {
            format!("observed site call: {zygosity}")
        } else {
            zygosity.to_owned()
        };
        let confirmed = format!(
            "ClinVar lists a {lower} {gene} variant ({call_label}), reviewed at {star_text}. Confirm the research result with clinical testing."
        );
        let mut summary_text = match category {
            "carrier" => match matched_condition {
                Some(name) => format!(
                    "{confirmed} It is listed for {name}. Ask a genetic counsellor about reproductive risk and whether testing a partner would help."
                ),
                None => format!(
                    "{confirmed} This is a possible carrier finding from the recessive panel. The ClinVar condition is unspecified. Ask a genetic counsellor to confirm the condition and what the variant means."
                ),
            },
            "acmg_sf" => format!(
                "{sig} {gene} variant ({call_label}), a gene on the ACMG secondary-findings list v3.3. ClinVar \
                 review: {star_text}. A result from research-grade sequencing: a clinical test confirms it."
            ),
            _ if ar_het && carrier_mismatch => format!(
                "{confirmed} The carrier assessment held this variant for condition review."
            ),
            _ if assessment
                .as_ref()
                .is_some_and(|(meaning, _)| *meaning == phase::UNPHASED) =>
            {
                format!(
                    "{confirmed} The carrier assessment could not establish which copies carry the variants."
                )
            }
            _ => confirmed,
        };
        if genotype_unclear {
            summary_text.push_str(" The carrier assessment could not resolve the genotype.");
        } else if phase_unresolved {
            summary_text.push_str(
                " The carrier assessment could not resolve which copies carry the variants.",
            );
        }
        if cdna_flagged {
            summary_text.push_str(" The cDNA read check flagged it: the reads may come from contaminating DNA, not from this genome. Check the reads before reading anything into it.");
        }
        if x_het {
            summary_text.push_str(" People with one changed copy of an X-linked gene can have signs. Ask a clinician about health implications and how the variant can be passed on.");
        }
        if paralog_gene {
            summary_text.push_str(&format!(" {gene} has a near-identical copy elsewhere in the genome. Short reads can place a variant in the wrong copy, so confirm it with a clinical test that tells the copies apart."));
        }
        let mut fact = obj([
            ("id", s(&fact_id(category, &gene, &vrs_id))),
            ("category", s(category)),
            ("gene", s(&gene)),
            ("variants", Value::Array(vec![variant])),
            ("summary", s(&clean_text(&summary_text))),
        ]);
        let cond = match (carrier, category, matched_condition) {
            (Some(c), "carrier" | "monogenic_pathogenic", Some(name))
                if in_panel && !is_primary(&gene) =>
            {
                let mut o = obj([("name", s(&clean_text(name)))]);
                if let Some(i) = inheritance(&c.inheritance) {
                    put(&mut o, "inheritance", s(i));
                }
                Some(o)
            }
            (_, "monogenic_pathogenic", _) if !is_primary(&gene) && !named_condition.is_empty() => {
                Some(obj([("name", s(&clean_text(named_condition)))]))
            }
            (_, "acmg_sf", _) => ctx
                .panels
                .acmg
                .iter()
                .find(|(g, _)| *g == gene)
                .and_then(|(_, i)| inheritance(i))
                .map(|i| obj([("inheritance", s(i))])),
            _ => None,
        };
        if let Some(c) = cond {
            put(&mut fact, "condition", c);
        }
        put(
            &mut fact,
            "evidence",
            obj([
                ("level", s(level)),
                (
                    "native",
                    s(&clean_text(&format!("ClinVar {sig}, {star_text}"))),
                ),
                ("clinvar_stars", Value::Int(stars)),
            ]),
        );
        put(
            &mut fact,
            "confidence",
            obj([("level", s(conf)), ("basis", s(&clean_text(&basis)))]),
        );
        put(
            &mut fact,
            "read_check",
            read_check(h, cdna_unread, old_check),
        );
        put(
            &mut fact,
            "sensitivity",
            sensitivity(group.as_deref(), hide),
        );
        put(&mut fact, "confirm_clinically", Value::Bool(true));
        put(&mut fact, "origin", origin(summary, "clinvar", "06"));
        if matches!(category, "monogenic_pathogenic" | "acmg_sf")
            && ar_het
            && !cdna_flagged
            && !matches!(condition, CarrierCondition::Other)
            && let Some((assessed_gene, _)) = carrier_row
            && let Some((phase::TWO, witness)) = assessment
            && let [a, b] = witness.as_slice()
        {
            let mut keys = [*a, *b];
            keys.sort_unstable();
            let (by_allele, witnesses) = trans_facts.entry(assessed_gene).or_default();
            by_allele.insert(at, (fact, construct_note));
            witnesses.insert(keys);
        } else {
            ctx.push(fact);
        }
    }
    for (gene, (by_allele, witnesses)) in trans_facts {
        let mut seen = HashSet::new();
        let mut candidates = Vec::new();
        let mut endpoints = Vec::new();
        for [a, b] in witnesses {
            let (Some((left, left_note)), Some((right, right_note))) =
                (by_allele.get(a), by_allele.get(b))
            else {
                continue;
            };
            let [Some(left_id), Some(right_id)] = [left, right].map(|fact| text(fact, &["id"]))
            else {
                continue;
            };
            let [Some(left_vrs), Some(right_vrs)] =
                [left, right].map(|fact| text(list(fact, &["variants"]).first()?, &["vrs_id"]))
            else {
                continue;
            };
            let mut key = [left_vrs, right_vrs];
            key.sort_unstable();
            if seen.insert(key)
                && let Some(combined) = trans_fact(
                    gene,
                    left,
                    right,
                    [left_note, right_note].map(Option::as_deref),
                    paralog.contains(gene)
                        || text(left, &["gene"]).is_some_and(|g| paralog.contains(g)),
                )
            {
                candidates.push(combined);
                endpoints.push([left_id, right_id]);
            }
        }

        let mut assigned = HashMap::new();
        for index in 0..candidates.len() {
            assign_trans_id(
                index,
                &endpoints,
                &mut assigned,
                &ctx.ids,
                &mut HashSet::new(),
            );
        }
        if assigned.len() < candidates.len() {
            ctx.warn(format!(
                "The export lists {} of {} supported phase pairs for {gene}. Review the carrier assessment for the full phase evidence.",
                assigned.len(),
                candidates.len()
            ));
        }
        let mut ids = vec![None; candidates.len()];
        for (id, index) in assigned {
            ids[index] = Some(id);
        }
        let mut paired = HashSet::new();
        for ((mut fact, ends), id) in candidates.into_iter().zip(endpoints).zip(ids) {
            if let Some(id) = id {
                put(&mut fact, "id", s(id));
                if ctx.push(fact) {
                    paired.extend(ends.map(str::to_owned));
                }
            }
        }
        for (fact, _) in by_allele.into_values() {
            if !paired.contains(text(&fact, &["id"]).unwrap_or_default()) {
                ctx.push(fact);
            }
        }
    }
}

#[cfg(test)]
mod trans_id_tests {
    use super::*;

    #[test]
    fn paralog_warning_survives_long_construct_notes() {
        let variant = |vrs: &str| {
            obj([
                ("category", s("carrier")),
                ("variants", Value::Array(vec![obj([("vrs_id", s(vrs))])])),
                (
                    "evidence",
                    obj([("level", s("E2")), ("clinvar_stars", Value::Int(2))]),
                ),
            ])
        };
        let left = variant("ga4gh:VA.111");
        let right = variant("ga4gh:VA.222");
        let long_a = "c.100A>G ".repeat(120);
        let long_b = "c.200C>T ".repeat(120);
        let fact = trans_fact(
            "GBA1",
            &left,
            &right,
            [Some(long_a.as_str()), Some(long_b.as_str())],
            true,
        )
        .expect("trans_fact should produce a combined fact");
        let basis = text(&fact, &["confidence", "basis"]).expect("confidence.basis");
        assert!(
            basis.contains("GBA1 has a near-identical copy elsewhere in the genome"),
            "paralog warning was truncated from confidence.basis: {basis}"
        );
        assert!(
            basis.contains("tells the copies apart"),
            "copy-specific confirmation advice was truncated: {basis}"
        );
        assert!(crate::rules::text_ok(basis), "basis must obey MAX_TEXT");
    }

    #[test]
    fn reassigns_a_cited_id_when_only_an_earlier_pair_has_a_free_endpoint() {
        let endpoints = [["A", "B"], ["C", "D"], ["A", "C"], ["B", "D"], ["B", "C"]];
        let mut assigned = HashMap::new();
        let reserved = HashSet::new();
        for pair in 0..4 {
            assert!(assign_trans_id(
                pair,
                &endpoints,
                &mut assigned,
                &reserved,
                &mut HashSet::new()
            ));
        }
        assert_eq!(assigned.len(), 4);
        assert_eq!(assigned.values().copied().collect::<HashSet<_>>().len(), 4);
        assert!(
            assigned
                .iter()
                .all(|(id, pair)| endpoints[*pair].contains(id))
        );
        let before = assigned.clone();
        assert!(!assign_trans_id(
            4,
            &endpoints,
            &mut assigned,
            &reserved,
            &mut HashSet::new()
        ));
        assert_eq!(assigned, before);
    }
}
