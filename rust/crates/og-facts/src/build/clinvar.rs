use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::Path;

use pycompat::json::Value;

use super::{Ctx, State, get, has_older, int, list, obj, origin, put, s, section, state, text};
use crate::panels::Carrier;
use crate::rules::{clean_text, fact_id, gene_ok};
use og_summary::collect::{
    acmg,
    carrier::{
        PanelCondition as CarrierCondition, condition_key, gjb2_arg75trp, joined_note,
        matches_condition, names_only_own_condition, pair_stays_carrier, pairs_on_list,
        panel_condition, unphased_combined,
    },
    clinvar::{linked_note_where, neighbour_note_scoped, neighbour_note_where, part_doubt_where},
    genes::{self, CarrierEligibility, OneCopy},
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

/// Said in a CYP21A2 finding when such a call was found too.
const Q318X_LEFT_OUT: &str = " Another CYP21A2 variant, Q318X (c.955C>T), was also found. It is not listed as a finding, because short reads cannot place it on one copy of the gene.";

/// Whether a hit is a pathogenic Q318X call, which the export leaves out. What
/// counts as a call is the pair rule's own test. The pair rule also looks at
/// the condition; a Q318X listed for another condition was still found.
fn found_q318x(h: &Value) -> bool {
    let at = |key: &str| text(h, &[key]).unwrap_or_default();
    let class = at("significance").to_ascii_lowercase();
    at("gene")
        .split(['|', ',', '&', ';'])
        .any(|gene| genes::symbol(gene) == "CYP21A2")
        && class.contains("pathogenic")
        && !class.contains("conflicting")
        && phase::counts_as_call(h)
        && int(get(h, &["pos"]))
            .and_then(|pos| u64::try_from(pos).ok())
            .is_some_and(|pos| cyp21a2_q318x(at("chrom"), pos, at("ref"), at("alt")))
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

fn carrier_condition<'a>(panel: &Carrier, named: &'a str) -> CarrierCondition<'a> {
    panel_condition(
        &panel.span.gene,
        &panel.inheritance,
        &panel.condition,
        named,
    )
}

/// The ACMG secondary findings card with the hits: the one of step 23, or
/// without it the one the summary builds from step 06 alone. A clinical VCF
/// that cannot be read leaves an `unavailable` card with no hits beside a
/// table that can; the card of step 06 still has them.
fn acmg_card(summary: &Value) -> Option<&Value> {
    let ran = |name: &str| {
        matches!(
            text(summary, &["sections", name, "state"]),
            Some("ok" | "stale")
        )
    };
    let card = |path: &[&str]| get(summary, path).filter(|card| matches!(card, Value::Object(_)));
    ran("clinical")
        .then(|| card(&["sections", "clinical", "data", "acmg_sf"]))
        .flatten()
        .filter(|card| get(card, &["unavailable"]).is_none())
        .or_else(|| {
            ran("acmg_sf")
                .then(|| card(&["sections", "acmg_sf", "data"]))
                .flatten()
        })
}

/// Whether the ACMG card counts this ClinVar row, as the report's list does
/// (`og_render::sections::acmg_sf::counted`). The caller has already left out
/// a row whose condition or saved assessment needs review.
fn acmg_counted(row: &Value) -> bool {
    get(row, &["low_confidence"]) != Some(&Value::Bool(true))
        && text(row, &["genotype"]) != Some("unknown")
        && matches!(get(row, &["rule_condition"]), None | Some(Value::Null))
}

/// The mode a fact gives a condition the panel names. The panel's `AR` is
/// that of the gene's list. When the gene also has a dominant condition, it
/// holds only for a name that says "recessive", or for another name of DFNB1A.
fn condition_inheritance(panel: &Carrier, name: &str) -> Option<&'static str> {
    let recessive = || {
        name.to_ascii_lowercase().contains("recessive")
            || condition_key(&panel.span.gene, name) == "dfnb1a"
    };
    inheritance(&panel.inheritance)
        .filter(|mode| *mode != "AR" || panel.dominant.is_none() || recessive())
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

/// A variant that a saved pair can take in: its own fact, and what the fact of
/// the pair says of each variant apart.
struct PairedVariant {
    fact: Value,
    construct_note: Option<String>,
    caveats: og_caveat::Caveats,
    origin: Option<String>,
    neighbour: Option<String>,
}

/// Combine two distinct, export-checked variants from a saved trans witness.
/// `notes` are the construct-site notes of the two hits, kept in the basis.
/// `origins` say of each hit whether it can come from a blood clone.
#[allow(clippy::too_many_arguments)]
fn trans_fact(
    gene: &str,
    left: &Value,
    right: &Value,
    notes: [Option<&str>; 2],
    caveats: [&og_caveat::Caveats; 2],
    origins: [Option<&str>; 2],
    neighbours: [Option<&str>; 2],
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
    match origins {
        [Some(first), Some(second)] if first == second => {
            summary.push_str(&format!(" In this sample, for both variants: {first}"));
        }
        _ => {
            for (index, origin) in origins.into_iter().enumerate() {
                if let Some(origin) = origin {
                    summary.push_str(&format!(
                        " In this sample, for variant {}: {origin}",
                        index + 1
                    ));
                }
            }
        }
    }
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
    let neighbour_count = neighbours.iter().filter(|n| n.is_some()).count();
    if neighbour_count > 0 {
        let room = 1980usize.saturating_sub(basis.len());
        let each = (room / neighbour_count).saturating_sub(14).clamp(200, 600);
        for (index, note) in neighbours.into_iter().enumerate() {
            if let Some(note) = note {
                let bounded = og_summary::collect::clinvar::neighbour_fact_note(note, each);
                basis.push_str(&format!(" Variant {}: {bounded}.", index + 1));
            }
        }
    }
    put(
        &mut combined,
        "confidence",
        obj([("level", s("medium")), ("basis", s(&clean_text(&basis)))]),
    );
    let merged_caveats = og_caveat::Caveats::merge(&caveats);
    if !merged_caveats.is_empty() {
        let mut limits = list(&combined, &["limitations"]).to_vec();
        for c in merged_caveats.iter() {
            let val = s(&clean_text(&c.text));
            if !limits.contains(&val) {
                limits.push(val);
            }
        }
        put(&mut combined, "limitations", Value::Array(limits));
    }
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
    // The hits on the ACMG SF v3.3 card, each with the gene it is listed
    // under, and whether the card counts it (its report_if rules met).
    let hide = secondary_findings::filtered(summary);
    let sf: HashMap<(&str, &str), bool> = acmg_card(summary)
        .map_or(&[][..], |card| list(card, &["clinvar_hits"]))
        .iter()
        .filter(|h| get(h, &["condition_not_acmg"]) != Some(&Value::Bool(true)))
        .filter(|h| !og_summary::collect::acmg::saved_assessment_needs_review(h))
        .filter_map(|h| {
            let gene = genes::symbol(text(h, &["gene"])?);
            Some(((text(h, &["variant"])?, gene), acmg_counted(h)))
        })
        .collect();
    // A hit that ClinVar names for another condition can count by its effect
    // on the protein, which only step 23's clinical VCF gives. Beside a table
    // that can be read, a VCF that cannot leaves the section `ok` and its
    // card `unavailable`.
    let clinical_unread = state(summary, "clinical") == State::Unreadable
        || get(
            summary,
            &["sections", "clinical", "data", "acmg_sf", "unavailable"],
        )
        .is_some();
    let condition_review = if clinical_unread
        && get(
            summary,
            &["sections", "acmg_sf", "data", "high_impact_checked"],
        ) == Some(&Value::Bool(false))
    {
        "the ClinVar condition needs review before assigning a panel condition, and the clinical VCF (step 23) could not be read, so the variant's effect on the protein is not known"
    } else {
        "the ClinVar condition needs review before assigning a panel condition"
    };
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
    // Count distinct alleles before applying per-call export gates. A
    // second call can need review even if it cannot be exported as a fact.
    let multiple = phase::multiple_hit_genes(
        list(data, &["hits"]),
        section(summary, "carrier"),
        [
            section(summary, "acmg_sf"),
            section(summary, "clinical").and_then(|c| get(c, &["acmg_sf"])),
        ]
        .into_iter()
        .flatten(),
        hide,
        |gene, named, (chrom, pos, r, a)| {
            ctx.panels.carrier_gene(gene).is_some_and(|panel| {
                let key = format!("chr{chrom}:{pos}:{r}:{a}");
                let set_aside = panel.set_aside.iter().any(|(k, _)| *k == key);
                pairs_on_list(gene, &panel.inheritance, &panel.condition, set_aside, named)
            })
        },
    );
    let mut carrier_by_gene = BTreeMap::<&str, BTreeMap<&str, &Value>>::new();
    for row in carrier_rows(summary) {
        if let (Some(gene), Some(variant)) = (text(row, &["gene"]), text(row, &["variant"])) {
            carrier_by_gene
                .entry(gene)
                .or_default()
                .insert(variant, row);
        }
    }
    let mut trans_facts =
        BTreeMap::<&str, (BTreeMap<String, PairedVariant>, BTreeSet<[&str; 2]>)>::new();
    let floor_gq = int(get(data, &["call_floor", "GQ"])).unwrap_or(30);
    let floor_dp = int(get(data, &["call_floor", "DP"])).unwrap_or(10);
    let cdna_unread = text(data, &["cdna_unread"]);
    let old_check = has_older(summary, "clinvar", "_clinvar_cdna_check.tsv");
    let q318x_left_out = list(data, &["hits"]).iter().any(found_q318x);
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
        let named_condition = text(h, &["clinvar_condition"]).unwrap_or_default();
        // ClinVar can name several genes: take the one step 23 reports the
        // hit under, else the one on the carrier list whose condition ClinVar
        // names, else one on that list, else the first.
        let genes: Vec<&str> = text(h, &["gene"])
            .unwrap_or_default()
            .split(['|', ',', '&', ';'])
            .map(genes::symbol)
            .collect();
        if hide && secondary_findings::hides_row(h) {
            continue;
        }
        let is_sf = |g: &str| !hide && sf.contains_key(&(at.as_str(), g));
        let is_primary = |g: &str| primary.contains(&(at.as_str(), g));
        // GENEINFO names every gene the variant falls in. One the summary
        // says it does not change takes the hit only where step 23 reports it
        // or the carrier list counts it.
        let attributed = |g: &str| {
            !og_summary::gene_place::held_for(h, g)
                || is_sf(g)
                || is_primary(g)
                || carrier_by_gene
                    .get(g)
                    .and_then(|rows| rows.get(at.as_str()))
                    .is_some_and(|row| get(row, &["carrier_gene_elsewhere"]).is_none())
        };
        let gene = genes
            .iter()
            .find(|g| is_sf(g) || is_primary(g))
            .or_else(|| {
                genes.iter().filter(|g| attributed(g)).find(|g| {
                    ctx.panels.carrier_gene(g).is_some_and(|c| {
                        matches!(
                            carrier_condition(c, named_condition),
                            CarrierCondition::Matched(_)
                        )
                    })
                })
            })
            .or_else(|| {
                genes
                    .iter()
                    .find(|g| attributed(g) && ctx.panels.carrier_gene(g).is_some())
            })
            .or_else(|| genes.iter().find(|g| attributed(g)))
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
            ctx.sv.add_sequence_call("CYP21A2", false);
            ctx.leave_out(
                "CYP21A2",
                &format!("{sig} CYP21A2 {at} (Q318X)"),
                "carrier status requires CYP21A2 copy assignment: Q318X often sits on a chromosome with a duplicated, working CYP21A2 copy, and short reads cannot place it on one copy",
            );
            continue;
        }
        // The other genes keep it as a call left out, with the reason.
        for g in genes.iter().filter(|g| !attributed(g) && gene_ok(g)) {
            let why = text(h, &["gene_note"]).unwrap_or("the variant lies in another gene");
            ctx.leave_out(g, &format!("{sig} {g} {at}"), why);
        }
        if condition_mismatch(h) || mismatches.contains(&(at.as_str(), gene.as_str())) {
            ctx.sv.add_sequence_call(&gene, false);
            ctx.leave_out(&gene, &format!("{sig} {gene} {at}"), condition_review);
            continue;
        }
        let lacks_read_quality = int(get(h, &["gq"])).is_none() && int(get(h, &["dp"])).is_none();
        if let Some(reason) = text(h, &["call_evidence"])
            .or_else(|| lacks_read_quality.then_some("No genotype quality or read depth"))
        {
            ctx.sv.add_sequence_call(&gene, false);
            ctx.leave_out(&gene, &format!("{sig} {gene} {at}"), reason);
            continue;
        }
        let observed = text(h, &["genotype"]).unwrap_or("unknown");
        let vrs_id = match ctx.vrs_id(chrom, pos, r, a) {
            Ok(id) => id,
            Err(e) => {
                ctx.sv.add_sequence_call(&gene, false);
                ctx.leave_out(
                    &gene,
                    &format!("{sig} {gene} {at}"),
                    &format!("no VRS identifier ({e})"),
                );
                continue;
            }
        };
        let carrier = ctx.panels.carrier_gene(&gene);
        let in_panel = carrier.is_some_and(|c| c.span.holds(chrom, pos));
        let carrier_row = carrier_by_gene
            .get_key_value(gene.as_str())
            .and_then(|(&gene, rows)| Some((gene, *rows.get(at.as_str())?)));
        let carrier_mismatch = carrier_row.is_some_and(|(_, row)| {
            ["carrier_condition_mismatch", "carrier_gene_elsewhere"]
                .iter()
                .any(|k| get(row, &[k]) == Some(&Value::Bool(true)))
        });
        let key = format!("{chrom}:{pos}:{r}:{a}");
        let clinvar_id = variation.get(&key).map(i128::to_string).unwrap_or_default();
        let rsids: Vec<&str> = list(h, &["rsids"])
            .iter()
            .filter_map(|id| match id {
                Value::Str(id) => Some(id.as_str()),
                _ => None,
            })
            .collect();
        let names: Vec<&str> = rsids.iter().copied().chain([clinvar_id.as_str()]).collect();
        let arg75trp = gjb2_arg75trp(&gene, &names, chrom, i128::from(pos), r, a);
        let condition = if carrier_mismatch || arg75trp {
            CarrierCondition::Other
        } else {
            carrier.map_or(CarrierCondition::Other, |c| {
                carrier_condition(c, named_condition)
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
        // A male has one copy of chrX and chrY outside the PARs. A caller
        // writes its haploid call there as GT 1, or as GT 1/1 (DeepVariant,
        // which og-clinvar reads "hom"), and both are one copy. Exported as
        // hemizygous only when the sample is male by every source that names a
        // sex and no sex-chromosome aneuploidy is named; a het call is never
        // recoded. This is settled first: a bare GT 1 anywhere else does not
        // say how many copies have the change.
        let settled =
            if male && matches!(observed, "hom" | "1") && ctx.panels.haploid_in_male(chrom, pos) {
                "hemi"
            } else {
                observed
            };
        let genotype_unclear = gt_of(settled).is_none()
            || (phase_unresolved
                && assessed_genotype != Some(observed)
                && assessed_genotype != Some(settled));
        let zygosity = if genotype_unclear { observed } else { settled };
        let x_het = in_panel
            && zygosity == "het"
            && carrier.is_some_and(|c| matches!(c.inheritance.as_str(), "XL" | "XLR" | "XLD"));
        let recessive_panel = in_panel && carrier.is_some_and(|c| c.inheritance == "AR");
        let ar_het = recessive_panel && zygosity == "het";
        // The gene in which this one changed copy can matter by itself: the
        // hit's own, or one that shares the allele with it. ClinVar naming
        // only the condition of the own gene settles the second case.
        let one_copy = |g: &str| -> Option<OneCopy> {
            match ctx.panels.carrier_gene(g) {
                Some(c) => {
                    CarrierEligibility::of_row(g, &c.inheritance, c.dominant.as_deref(), None)
                        .one_copy()
                }
                None => CarrierEligibility::of_gene(g, None).one_copy(),
            }
        };
        let only_own_condition = carrier.is_some_and(|c| {
            names_only_own_condition(&gene, &c.condition, named_condition.split(" / "))
        });
        let names_other = |g: &str| {
            ctx.panels.carrier_gene(g).is_some_and(|c| {
                named_condition
                    .split(" / ")
                    .any(|name| matches_condition(g, &c.condition, name))
            })
        };
        let own_one_copy = if ar_het {
            one_copy(&gene).map(|why| (gene.as_str(), why))
        } else {
            None
        };
        let other_one_copy = if ar_het || x_het {
            genes
                .iter()
                .copied()
                .filter(|g| *g != gene && attributed(g))
                .find_map(|g| {
                    one_copy(g)
                        .filter(|_| !only_own_condition || names_other(g))
                        .map(|why| (g, why))
                })
        } else {
            None
        };
        // OwnHealth asks before it shows a sensitive gene: a fact of another
        // gene does not give a place in one.
        let show_place = |chrom: &str, first: u64, last: u64| {
            let own = ctx.panels.sensitive.iter().any(|(span, _)| {
                span.gene == gene && span.holds(chrom, first) && span.holds(chrom, last)
            });
            let withheld = hide && secondary_findings::hides_region(chrom, first, last);
            !withheld && (own || !ctx.panels.overlaps_sensitive_span(chrom, first, last))
        };
        // What puts the call itself in doubt decides before the category: a
        // call to confirm first is not exported as a carrier or as a counted
        // secondary finding. A failed genotype filter or a skewed share of
        // reads has its own words: GQ and DP can both be over the floor.
        let (dp, gq) = (int(get(h, &["dp"])), int(get(h, &["gq"])));
        let low_gq = gq.filter(|&g| g < floor_gq);
        let low_dp = dp.filter(|&d| d < floor_dp);
        let below = low_gq.is_some() || low_dp.is_some();
        let marked = get(h, &["low_confidence"]) == Some(&Value::Bool(true));
        let doubt = text(h, &["call_doubt"])
            .filter(|why| !why.is_empty())
            .map(|why| part_doubt_where(why, show_place));
        let doubt = doubt.as_deref();
        // Nothing shows that one copy of the gene holds a combined allele
        // whose parts are not phased.
        let combined = text(h, &["combined_allele"])
            .filter(|note| !note.is_empty())
            .map(|note| linked_note_where(note, show_place));
        let combined = combined.as_deref();
        let unphased = if get(h, &["phase_unresolved"]) == Some(&Value::Bool(true)) {
            Some(combined.unwrap_or("the parts of the combined allele are not phased"))
        } else {
            combined.filter(|note| unphased_combined(note))
        };
        let call_unsure =
            below || marked || doubt.is_some() || unphased.is_some() || genotype_unclear;
        // A combined allele is put together from separate calls, so no read
        // count of its own supports it, even when its parts are phased and
        // sound: never a carrier finding and never at high confidence, with or
        // without a carrier assessment. The note tells one in a summary older
        // than the flag.
        let joined =
            get(h, &["joined"]) == Some(&Value::Bool(true)) || combined.is_some_and(joined_note);
        // Step 06's cDNA read check: a flag says the reads may come from
        // spliced cDNA or a lab construct, not the person's germline, so the
        // call is low confidence and never a carrier or phase-pair fact. A
        // known construct site alone is only a note: a real carrier is
        // possible there.
        let cdna_flagged = text(h, &["cdna", "check"]) == Some("flagged");
        let construct = text(h, &["cdna", "construct"]).filter(|c| !c.is_empty());
        let recessive_only =
            ar_het && own_one_copy.is_none() && other_one_copy.is_none() && !is_primary(&gene);
        // A saved single-call uncertainty does not establish phase. A
        // valid two-variant witness keeps its own assessment below.
        let unassessed_pair = multiple.contains(gene.as_str())
            && (assessment.is_none()
                || (phase_unresolved && (genotype_unclear || gene == "MUTYH")))
            && !matches!(condition, CarrierCondition::Other);
        // The export contract keeps the existing category of TET2. Its
        // origin and phase caveats still apply.
        let carrier_het = recessive_only
            && (!unassessed_pair || pair_stays_carrier(&gene))
            && !call_unsure
            && !joined
            && !cdna_flagged
            && !matches!(condition, CarrierCondition::Other)
            && assessment.is_none()
            && carrier_row.is_none_or(|(_, row)| text(row, &["genotype"]) == Some("het"));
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
        let counted_sf =
            !hide && !call_unsure && sf.get(&(at.as_str(), gene.as_str())) == Some(&true);
        let category = if counted_sf {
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
        let unclear_text = if phase_unresolved {
            "The carrier assessment could not resolve the genotype."
        } else {
            "The call does not say how many copies of the gene have the change."
        };
        let (mut conf, mut basis) = match (dp, gq) {
            _ if ctx.vcf_only || genotype_unclear => {
                let mut notes = Vec::new();
                if ctx.vcf_only {
                    notes.push(
                        "a call from a VCF given as input; the reads were not checked here"
                            .to_owned(),
                    );
                }
                if genotype_unclear {
                    notes.push(format!(
                        "The observed site call was {zygosity}. {unclear_text}"
                    ));
                }
                ("medium", notes.join(". "))
            }
            (Some(d), Some(g)) if below => (
                "medium",
                format!("GQ {g}, DP {d}: below the call floor of GQ {floor_gq} and DP {floor_dp}"),
            ),
            (Some(d), Some(g)) if marked && doubt.is_none() => (
                "medium",
                format!("GQ {g}, DP {d}: a call step 06 marks low-confidence"),
            ),
            (Some(d), Some(g)) => ("high", format!("GQ {g}, DP {d}")),
            _ => (
                "medium",
                "no depth or genotype quality on the call".to_owned(),
            ),
        };
        let joined_only = joined && unphased.is_none();
        let no_count = joined_only.then_some(
            "the allele is put together from separate calls, and no read count of its own supports it",
        );
        // A called neighbour on the hit's allele (step 06's PGP_NEIGHBOUR):
        // the note of the fact's own gene, from its carrier row when it has
        // one, so a multi-gene hit does not carry another gene's neighbour.
        let of_hit = text(h, &["neighbour"]);
        let neighbour = match carrier_row {
            Some((_, row)) if genes.len() > 1 => text(row, &["neighbour"]).map(str::to_owned),
            Some((_, row)) => text(row, &["neighbour"]).or(of_hit).map(str::to_owned),
            None if genes.len() > 1 => of_hit.and_then(|n| neighbour_note_scoped(n, &gene)),
            None => of_hit.map(str::to_owned),
        };
        let neighbour = neighbour.and_then(|note| neighbour_note_where(&note, show_place));
        let mut add_reason = |reason: &str| {
            basis.truncate(basis.trim_end_matches('.').len());
            basis.push_str("; ");
            basis.push_str(reason);
        };
        for why in [doubt, unphased, no_count].into_iter().flatten() {
            if conf == "high" {
                conf = "medium";
            }
            add_reason(why);
        }
        if cdna_flagged {
            conf = "low";
            add_reason(&format!(
                "the cDNA read check flagged it: {}",
                text(h, &["cdna", "note"])
                    .filter(|n| !n.is_empty())
                    .unwrap_or("possible cDNA/transgene contamination: check the reads")
            ));
        }
        let construct_note =
            construct.map(|c| format!("a known lab-construct site ({c}): check the reads"));
        if let Some(note) = &construct_note {
            add_reason(note);
        }
        // GQ and DP do not measure whether a read belongs to this gene or to
        // a near-identical copy: a gene the coverage map marks paralog keeps
        // its call at medium at most, with the reason. The check is per gene,
        // as the callability catalogue measures it, not per position.
        let paralog_gene = paralog.contains(&gene);
        if paralog_gene {
            add_reason(&format!(
                "{gene} has a near-identical copy elsewhere in the genome, so short reads may be placed in the wrong copy (checked for the gene, not this position)"
            ));
            if conf == "high" {
                conf = "medium";
            }
        }
        // Put the neighbour note last and bound it so fixed-length export
        // fields keep the paralog/construct warnings and the neighbour
        // qualification intact before listing loci.
        if let Some(note) = &neighbour {
            if conf == "high" {
                conf = "medium";
            }
            basis.truncate(basis.trim_end_matches('.').len());
            let budget = 1980usize.saturating_sub(basis.len() + 2).max(200);
            let bounded = og_summary::collect::clinvar::neighbour_fact_note(note, budget);
            basis.push_str("; ");
            basis.push_str(&bounded);
        }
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
        if let Some(rs) = rsids.iter().find(|id| {
            id.strip_prefix("rs")
                .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
        }) {
            put(&mut variant, "rsid", s(rs));
        }
        put(&mut variant, "vrs_id", s(&vrs_id));
        if let Some(id) = variation.get(&key) {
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
        let unphased_pair = assessment
            .as_ref()
            .is_some_and(|(meaning, _)| *meaning == phase::UNPHASED);
        // Without an independent carrier assessment a failed single call
        // cannot establish dosage, even if the site genotype says het.
        let unverified_dosage = carrier_row.is_none()
            && !joined
            && unphased.is_none()
            && (genotype_unclear || marked || below || doubt.is_some());
        let recessive_review = category == "monogenic_pathogenic"
            && (recessive_only
                || (unverified_dosage
                    && recessive_panel
                    && !is_primary(&gene)
                    && genes
                        .iter()
                        .all(|g| !attributed(g) || one_copy(g).is_none())));
        let mutyh_row = gene == "MUTYH"
            && ar_het
            && !counted_sf
            && !matches!(condition, CarrierCondition::Other);
        // MUTYH is on CPSR's panel, so its pair is a primary result: the note
        // on the pair stays with secondary findings off. What the ACMG list
        // says of a single hit does not.
        let mutyh_het = mutyh_row && !hide;
        let missing_phase =
            unassessed_pair && !counted_sf && (mutyh_row || recessive_only || recessive_review);
        // A single weak call also gets an unclear assessment. It says
        // nothing about the phase of a second variant.
        let explain_phase = recessive_review
            && !matches!(condition, CarrierCondition::Other)
            && (unphased_pair || unphased.is_some() || (phase_unresolved && !genotype_unclear));
        let mut summary_text = match category {
            _ if missing_phase => confirmed,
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
            _ if recessive_review && carrier_mismatch && !arg75trp => format!(
                "{confirmed} ClinVar's condition could not be matched to the recessive condition on the carrier panel, so this is not exported as a carrier finding."
            ),
            _ if ar_het && carrier_mismatch => format!(
                "{confirmed} The carrier assessment held this variant for condition review."
            ),
            _ if unphased_pair => format!(
                "{confirmed} The carrier assessment could not establish which copies carry the variants."
            ),
            _ => confirmed,
        };
        if below || doubt.is_some() {
            let mut reasons = Vec::new();
            if let Some(g) = low_gq {
                reasons.push(format!(
                    "the genotype quality (GQ {g}) is below the minimum of {floor_gq}"
                ));
            }
            if let Some(d) = low_dp {
                reasons.push(format!(
                    "the read depth (DP {d}) is below the minimum of {floor_dp}"
                ));
            }
            if let Some(why) = doubt {
                reasons.push(why.trim_end_matches('.').to_owned());
            }
            summary_text.push_str(&format!(
                " This call is uncertain because {}.",
                reasons.join(" and ")
            ));
        } else if marked && !joined && unphased.is_none() && !genotype_unclear {
            summary_text.push_str(" Step 06 marked this call as low-confidence.");
        }
        if genotype_unclear {
            summary_text.push_str(&format!(" {unclear_text}"));
        } else if phase_unresolved {
            summary_text.push_str(
                " The carrier assessment could not resolve which copies carry the variants.",
            );
        }
        if unphased.is_some() {
            summary_text.push_str(if explain_phase {
                " The parts of this combined allele have not been phased."
            } else {
                " This allele is put together from separate calls that are not phased, so its parts may sit on different copies of the gene. A clinical test has to show that they are one allele."
            });
        }
        if joined_only {
            summary_text.push_str(" This allele is put together from separate calls, and no read count of its own supports it. A clinical test has to confirm it.");
        }
        if missing_phase {
            summary_text.push(' ');
            summary_text.push_str(&phase::multiple_hit_note(&gene));
        } else if recessive_review {
            if matches!(condition, CarrierCondition::Other) {
                if !carrier_mismatch && !arg75trp {
                    summary_text.push_str(" ClinVar lists a different condition from the recessive condition on the carrier panel, so this is not exported as a carrier finding.");
                }
            } else if explain_phase {
                summary_text.push_str(" This is not exported as a carrier finding. The condition on the panel is recessive. If the variants are on different copies of the gene, both copies are changed and this can matter for your own health. If they are on the same copy, one unchanged copy usually remains. A clinical test can tell which one it is.");
            } else if (genotype_unclear || unverified_dosage) && !joined_only {
                summary_text.push_str(" This is not exported as a carrier finding. The condition on the panel is recessive. A clinical test has to show whether one or both copies of the gene are changed.");
            } else if call_unsure || joined_only {
                summary_text.push_str(" This is not exported as a carrier finding. The condition on the panel is recessive, so one changed copy alone usually does not cause it.");
            }
        }
        // The pair is counted before Q318X is left out, so the reader is told
        // which variant the export does not list.
        if gene == "CYP21A2" && q318x_left_out {
            summary_text.push_str(Q318X_LEFT_OUT);
        }
        // The biallelic rule for polyposis can leave a single MUTYH hit
        // outside the counted list even when the call itself is sound.
        let single_mutyh = mutyh_het
            && assessment.is_none()
            && !missing_phase
            && !call_unsure
            && !joined
            && !cdna_flagged;
        if single_mutyh {
            summary_text.push_str(" For MUTYH-associated polyposis, the ACMG secondary-findings rule requires pathogenic or likely pathogenic variants on both copies. A variant on just one copy can indicate carrier status and is not counted on its own.");
        } else if (mutyh_het && assessment.is_none() && unphased.is_none() && !missing_phase)
            || (is_sf(&gene) && !counted_sf)
        {
            summary_text.push_str(&format!(" {gene} is on the ACMG secondary-findings list v3.3, but this call needs to be confirmed first, so it is not counted as a secondary finding."));
        }
        // The polyposis note replaces only MUTYH's own one-copy warning.
        let warning = own_one_copy
            .filter(|_| !single_mutyh && !missing_phase)
            .or(other_one_copy);
        if let Some((other, why)) = warning.filter(|_| category != "acmg_sf") {
            let effect = why.effect();
            let text = if other == gene {
                format!(
                    " One changed copy of {gene} {effect}, so this is not exported as a carrier finding. The gene has a recessive condition too: ask a genetic counsellor which one this variant is known for, and whether testing a partner would help."
                )
            } else {
                format!(
                    " ClinVar gives this variant to {other} too, and one changed copy of {other} {effect}, so this is not exported as a carrier finding. Ask a genetic counsellor which gene it matters for, and whether testing a partner would help."
                )
            };
            summary_text.push_str(&text);
        }
        let origin_note = (get(h, &["origin_unresolved"]) == Some(&Value::Bool(true))
            || genes.iter().any(|g| acmg::clonal_gene(g)))
        .then(|| {
            let fraction =
                super::number(get(h, &["allele_fraction"])).zip(text(h, &["fraction_source"]));
            acmg::origin_description(fraction)
        });
        if let Some(note) = &origin_note {
            summary_text.push_str(&format!(" In this sample, {note}"));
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
                if let Some(i) = condition_inheritance(c, name) {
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
        let fact_caveats = og_caveat::clinvar_hit_active_caveats(
            &og_caveat::ClinvarHit::from_summary_row(h),
            &og_caveat::Context::default(),
        );
        if !fact_caveats.is_empty() {
            put(
                &mut fact,
                "limitations",
                Value::Array(
                    fact_caveats
                        .iter()
                        .map(|c| s(&clean_text(&c.text)))
                        .collect(),
                ),
            );
        }
        // Whether the call can stand as the second change beside a deletion of
        // the gene. A carrier assessment that is unclear only about which
        // copies hold the changes leaves the call itself supported.
        ctx.sv.add_sequence_call(
            &gene,
            !call_unsure
                && !joined
                && !cdna_flagged
                && !matches!(condition, CarrierCondition::Other),
        );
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
            by_allele.insert(
                at,
                PairedVariant {
                    fact,
                    construct_note,
                    caveats: fact_caveats,
                    origin: origin_note,
                    neighbour,
                },
            );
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
            let (Some(first), Some(second)) = (by_allele.get(a), by_allele.get(b)) else {
                continue;
            };
            let (left, right) = (&first.fact, &second.fact);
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
                && let Some(mut combined) = trans_fact(
                    gene,
                    left,
                    right,
                    [first, second].map(|v| v.construct_note.as_deref()),
                    [&first.caveats, &second.caveats],
                    [first, second].map(|v| v.origin.as_deref()),
                    [first, second].map(|v| v.neighbour.as_deref()),
                    paralog.contains(gene)
                        || text(left, &["gene"]).is_some_and(|g| paralog.contains(g)),
                )
            {
                // The pair has a text of its own, so the note goes in again.
                if q318x_left_out && text(&combined, &["gene"]) == Some("CYP21A2") {
                    let said = text(&combined, &["summary"]).unwrap_or_default();
                    let said = clean_text(&format!("{said}{Q318X_LEFT_OUT}"));
                    put(&mut combined, "summary", s(&said));
                }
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
        for PairedVariant { fact, .. } in by_allele.into_values() {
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
        let empty = og_caveat::Caveats::new();
        let fact = trans_fact(
            "GBA1",
            &left,
            &right,
            [Some(long_a.as_str()), Some(long_b.as_str())],
            [&empty, &empty],
            [None, None],
            [None, None],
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

    /// Two hits with two different texts: the pair has both, each once. The
    /// export joins no flagged hit today, so only this test gives it both.
    #[test]
    fn a_pair_keeps_each_construct_site_text_once() {
        let variant = |vrs: &str| {
            obj([
                ("category", s("carrier")),
                ("variants", Value::Array(vec![obj([("vrs_id", s(vrs))])])),
            ])
        };
        let caveats = |check: &str| {
            let row = pycompat::json::loads(&format!(
                r#"{{"cdna":{{"check":"{check}","note":"","construct":"HBB test site"}}}}"#
            ))
            .unwrap();
            og_caveat::clinvar_hit_active_caveats(
                &og_caveat::ClinvarHit::from_summary_row(&row),
                &og_caveat::Context::default(),
            )
        };
        let (clear, flagged) = (caveats("clear"), caveats("flagged"));
        let limits = |pair: [&og_caveat::Caveats; 2]| {
            let fact = trans_fact(
                "HBB",
                &variant("ga4gh:VA.111"),
                &variant("ga4gh:VA.222"),
                [None, None],
                pair,
                [None, None],
                [None, None],
                false,
            )
            .unwrap();
            list(&fact, &["limitations"]).to_vec()
        };
        let (plain, doubt) = (
            s(og_caveat::CONSTRUCT_CAVEAT),
            s(og_caveat::CONSTRUCT_FLAGGED_CAVEAT),
        );
        assert_eq!(limits([&clear, &flagged]), [plain.clone(), doubt.clone()]);
        assert_eq!(limits([&flagged, &clear]), [doubt.clone(), plain.clone()]);
        assert_eq!(limits([&clear, &clear]), [plain]);
        assert_eq!(limits([&flagged, &flagged]), [doubt]);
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
