//! The ACMG secondary-findings tier of the clinical section: the variants
//! that are secondary findings by the rule of their gene
//! (`assets/acmg_sf.tsv`, ACMG SF v3.3, Lee et al., Genet Med 2025).
//!
//! Three sources: step 06's ClinVar P/LP hits, the clinical filter's rare
//! HIGH-impact records (step 23, ranked MANE Select or Plus Clinical, then canonical, then
//! any transcript, as `og vcf csq-rank` ranks them) and step 05's class 4
//! and 5 SVs in the genes whose rule allows them. A variant of an SF gene
//! that its rule does not report is listed under `not_reported` with the
//! reason. The carrier list and the tier share the assessment of genotype
//! support, copy number and read-backed phase.

//! A ClinVar hit is mapped to its gene's rule through GENEINFO, which names
//! the gene, not the disease. So each ClinVar row keeps the condition
//! ClinVar names for the allele (step 06 copies `CLNDN` and `CLNDISDB`) and
//! the disease ACMG lists the gene for (`phenotype`). When every condition
//! named is another disease (a RET variant asserted for Hirschsprung
//! disease only, not for MEN2), the row carries `condition_not_acmg: true`.
//! The secondary-findings card sets it aside for review. A variant that
//! truncates the protein in a gene where loss of function causes the ACMG
//! disease (`lof` yes) is not marked: it counts for that disease, with
//! ClinVar's other condition in `mechanism_note`.
//!
//! HIGH-impact records are predictions for review. The `lof` column guides
//! review according to the disease mechanism. It is built from ClinGen
//! haploinsufficiency scores and the reviewed hand rows of
//! `assets/acmg_lof_overrides.tsv`. The predictions cannot supply an allele
//! for a recessive secondary finding.
//!
//! The `limit` column applies two footnotes of Table 1. TTN counts only a
//! truncating variant in its exons with high PSI (SF v3.2 footnote f); the
//! regions come from cardiodb's exon table, through `og dev build
//! acmg-lof`; a record lies in one when any base its REF spans does. A
//! ClinVar hit is truncating when its record in the clinical VCF is; a
//! hit that file does not hold is listed for review. An LMNA variant that
//! may be missense is listed for review when cardiac case evidence is
//! unavailable. The unresolved condition is saved in `rule_condition`.

use super::assets::{ACMG_SF_VERSION, Key, Limit, Lof, Rule, acmg_sf_rules, asset_rows};
use super::clinvar::{
    COMMON_AF, Condition, Floor, Hit, HitRecords, condition_fields, floor_values, opt_int,
};
use super::model::{obj, opt_s};
use super::phase::{self, Call, Context, Decision, Disease, Genotype, Quality, Rule as PhaseRule};
use super::text::{self, digits, format_map, gt_field, info_map};
use super::two_hits::{DeletionInputs, locus_records};
use crate::gene_place::Verdict;
use indexmap::IndexMap;
use og_vcf::{Balance, Gt};
use pycompat::json::Value;
use pycompat::text::isdigit;
use std::collections::HashMap;

/// Hold a rejected dosage witness for review. A single-allele rule can
/// still count a P/LP call independently of a stale pair.
pub fn saved_assessment_needs_review(row: &Value) -> bool {
    let single_allele_rule = matches!(
        row,
        Value::Object(fields)
            if matches!(
                fields.get("rule"),
                Some(Value::Str(rule))
                    if matches!(
                        rule.as_str(),
                        "All P and LP"
                            | "All P and LP (See text)"
                            | "All hemi, het, homozygous P and LP"
                    )
            )
    );
    phase::saved_dosage_needs_review(row)
        || (!single_allele_rule && phase::saved_pair_needs_review(row))
}

/// The genotype check's floors: step 06's GQ and DP, the alt read share a
/// heterozygote must lie within and a homozygous alt call must reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClinicalFloor {
    pub call: Floor,
    pub het_ab: (f64, f64),
    pub hom_ab: f64,
}

impl Default for ClinicalFloor {
    fn default() -> Self {
        ClinicalFloor {
            call: Floor::default(),
            het_ab: (0.2, 0.8),
            hom_ab: 0.8,
        }
    }
}

/// The length of the `[0-9.]+` run at the start of `s`.
fn run(s: &str) -> usize {
    s.bytes()
        .take_while(|c| c.is_ascii_digit() || *c == b'.')
        .count()
}

/// `re.search(KEY([0-9.]+)-([0-9.]+))` (with `pair`) or `KEY([0-9.]+)`:
/// the first place the whole pattern matches.
fn search<'a>(line: &'a str, key: &str, pair: bool) -> Option<(&'a str, Option<&'a str>)> {
    line.match_indices(key).find_map(|(i, _)| {
        let rest = &line[i + key.len()..];
        let n = run(rest);
        if n == 0 {
            return None;
        }
        if !pair {
            return Some((&rest[..n], None));
        }
        let hi = rest[n..].strip_prefix('-')?;
        let m = run(hi);
        (m > 0).then(|| (&rest[..n], Some(&hi[..m])))
    })
}

fn float(s: &str) -> Result<f64, String> {
    crate::float(s).map_err(|e| format!("ValueError: {e}"))
}

impl ClinicalFloor {
    /// Reads the floors `og vcf csq-rank` wrote into the header.
    pub fn read(lines: &[String]) -> Result<ClinicalFloor, String> {
        let mut f = ClinicalFloor::default();
        for l in lines.iter().take_while(|l| l.starts_with("##")) {
            if !l.starts_with("##PGP_CALL_FLOOR=") {
                continue;
            }
            floor_values(l, true, &mut f.call);
            if let Some((lo, Some(hi))) = search(l, "HET_AB=", true) {
                f.het_ab = (float(lo)?, float(hi)?);
            }
            if let Some((v, _)) = search(l, "HOM_AB=", false) {
                f.hom_ab = float(v)?;
            }
        }
        Ok(f)
    }
}

/// The curated gene list, independent of whether the optional CHIP screen ran.
/// ClinVar can name several genes for the same allele.
pub fn clonal_gene(genes: &str) -> bool {
    const TABLE: &str = include_str!("../../../../../assets/chip_genes.tsv");
    genes.split(',').any(|gene| {
        TABLE
            .lines()
            .filter(|row| !row.starts_with('#'))
            .skip(1)
            .any(|row| {
                row.split_once('\t')
                    .is_some_and(|(name, _)| name == gene.trim())
            })
    })
}

/// Share the same origin caveat across reports and exported findings.
/// An allele fraction is evidence about the sample, not proof of inheritance.
pub fn origin_description(fraction: Option<(f64, &str)>) -> String {
    let reading = match fraction {
        Some((value, source)) if (0.0..=1.0).contains(&value) && !source.is_empty() => {
            format!(
                "allele fraction {} ({source})",
                pycompat::fmt::percent(value, 1)
            )
        }
        _ => "allele fraction unavailable".to_owned(),
    };
    format!(
        "{reading}, origin unresolved (inherited vs acquired blood clone). Clinical confirmation may require a suitable non-blood sample."
    )
}

/// Evidence for this allele only. AD is REF,ALT on a biallelic record.
/// With several ALTs we cannot attribute a pooled depth to this change.
pub(crate) fn origin_fields(gene: &str, ad: Option<&str>) -> Vec<(&'static str, Value)> {
    if !clonal_gene(gene) {
        return Vec::new();
    }
    let mut fields = vec![("origin_unresolved", Value::Bool(true))];
    if let Some((reference, alternate)) = ad.and_then(|v| v.split_once(','))
        && let (Ok(r), Ok(a)) = (reference.parse::<u64>(), alternate.parse::<u64>())
        && let Some(total) = r.checked_add(a).filter(|&n| n > 0)
    {
        fields.push(("allele_fraction", Value::Float(a as f64 / total as f64)));
        fields.push(("fraction_source", Value::Str("FORMAT/AD".into())));
    }
    fields
}

/// One ranked CSQ entry.
#[derive(Debug, Clone, PartialEq)]
pub struct CsqEntry {
    pub impact: String,
    pub gene: String,
    pub consequence: String,
    /// VEP's `EXON`, `n/total`; empty without the field.
    pub exon: String,
    /// Why this transcript won within its gene.
    pub transcript: &'static str,
    pub transcript_id: String,
}

/// `csq_rank`: the ranked entry of each gene, with its transcript class,
/// and the frequency word (rare, common, unknown, or none when the CSQ has
/// no frequency field) from MAX_AF, else gnomADe_AF and gnomADg_AF, over
/// every entry.
pub fn csq_rank(fmt: &[String], csq: &str) -> (Vec<CsqEntry>, &'static str) {
    let ix: HashMap<&str, usize> = fmt
        .iter()
        .enumerate()
        .map(|(i, k)| (k.as_str(), i))
        .collect();
    let entries: Vec<Vec<&str>> = csq
        .split(',')
        .filter(|t| !t.is_empty())
        .map(|t| t.split('|').collect::<Vec<_>>())
        .filter(|v| v.len() == fmt.len())
        .collect();
    let get = |v: &[&str], k: &str| ix.get(k).map_or("", |&i| v[i]).to_owned();

    // Pick the preferred transcript set independently for each gene. A MANE
    // transcript of a neighbouring gene must not hide a more severe call in
    // a gene that has no MANE entry.
    let mut by_gene: IndexMap<String, Vec<usize>> = IndexMap::new();
    for (i, v) in entries.iter().enumerate() {
        let gene = if ix.contains_key("Gene") {
            get(v, "Gene")
        } else {
            String::new()
        };
        let gene = if gene.is_empty() {
            get(v, "SYMBOL")
        } else {
            gene
        };
        by_gene.entry(gene).or_default().push(i);
    }
    let field = |i: usize, key: &str| ix.get(key).map_or("", |&j| entries[i][j]).as_bytes();
    let selected = by_gene.values().filter_map(|indexes| {
        indexes
            .iter()
            .map(|&i| {
                let rank = og_vcf::rank::TranscriptRank::new(
                    field(i, "IMPACT"),
                    field(i, "MANE_SELECT"),
                    field(i, "MANE_PLUS_CLINICAL"),
                    field(i, "CANONICAL"),
                );
                (i, rank)
            })
            .max_by_key(|(i, rank)| (rank.priority(), std::cmp::Reverse(*i)))
    });

    let fields: Vec<&str> = if ix.contains_key("MAX_AF") {
        vec!["MAX_AF"]
    } else {
        ["gnomADe_AF", "gnomADg_AF"]
            .into_iter()
            .filter(|f| ix.contains_key(f))
            .collect()
    };
    let afs: Vec<f64> = entries
        .iter()
        .flat_map(|v| {
            fields
                .iter()
                .flat_map(|f| {
                    get(v, f)
                        .split('&')
                        .filter_map(|a| pycompat::num::parse_float(a).ok())
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let freq = if fields.is_empty() {
        "none"
    } else {
        match text::py_max(afs) {
            None => "unknown",
            Some(m) if m < COMMON_AF => "rare",
            Some(_) => "common",
        }
    };
    let out = selected
        .map(|(i, rank)| {
            let v = &entries[i];
            CsqEntry {
                impact: get(v, "IMPACT"),
                gene: get(v, "SYMBOL"),
                consequence: get(v, "Consequence").replace('&', ","),
                exon: get(v, "EXON"),
                transcript: rank.reason(),
                transcript_id: String::from_utf8_lossy(rank.id(
                    field(i, "Feature"),
                    field(i, "MANE_SELECT"),
                    field(i, "MANE_PLUS_CLINICAL"),
                ))
                .into_owned(),
            }
        })
        .collect();
    (out, freq)
}
/// The genotype check of one call: weak, the reasons, GQ, DP and AD.
pub fn call_check(
    fmt: &str,
    sample: &str,
    floor: &ClinicalFloor,
) -> (
    bool,
    Vec<String>,
    Option<i128>,
    Option<i128>,
    Option<String>,
) {
    let f = format_map(fmt, sample);
    // Use the ranker's Float GQ parser, then floor for this integer threshold.
    let gq = f
        .get("GQ")
        .and_then(|v| og_vcf::rank::genotype_quality(v.as_bytes()))
        .map(|v| v.floor() as i128);
    let dp = digits(f.get("DP").copied());
    let ad = f.get("AD").copied().unwrap_or("");
    let mut why = Vec::new();
    if let Some(g) = gq
        && g < floor.call.gq
    {
        why.push(format!("GQ {g} < {}", floor.call.gq));
    }
    if let Some(d) = dp
        && d < floor.call.dp
    {
        why.push(format!("DP {d} < {}", floor.call.dp));
    }
    let genotype = f.get("GT").and_then(|gt| Gt::parse(gt.as_bytes()));
    let balance = genotype.as_ref().and_then(Gt::balance);
    let depths: Vec<&str> = ad.split(',').collect();
    if let Some(balance) = balance
        && depths.len() > 1
        && depths.iter().all(|x| isdigit(x))
    {
        let n: Vec<i128> = depths.iter().filter_map(|x| crate::int(x).ok()).collect();
        let tot: i128 = n.iter().sum();
        if tot != 0 {
            let ab = n[1..].iter().sum::<i128>() as f64 / tot as f64;
            let (lo, hi) = floor.het_ab;
            // Name the call as written: one allele, two equal alleles, or two
            // different alternate alleles (1/2), which is no homozygote.
            let call = match genotype.as_ref().map(|g| g.alleles.as_slice()) {
                Some([_]) => "a haploid call",
                Some([a, b]) if a != b => "an all-alternate call",
                _ => "a homozygous call",
            };
            match balance {
                Balance::Het if !(lo <= ab && ab <= hi) => why.push(format!(
                    "alt reads {} of the depth on a heterozygote",
                    pycompat::fmt::fixed(ab, 2)
                )),
                Balance::AllAlt if ab < floor.hom_ab => why.push(format!(
                    "alt reads {} of the depth on {call}",
                    pycompat::fmt::fixed(ab, 2)
                )),
                _ => {}
            }
        }
    }
    (
        !why.is_empty(),
        why,
        gq,
        dp,
        (!ad.is_empty()).then(|| ad.to_owned()),
    )
}

/// One record of the clinical VCF with a HIGH-impact ranked entry.
#[derive(Debug, Clone, PartialEq)]
pub struct HighRecord {
    pub genotype: String,
    pub ps: Option<String>,
    /// Gene to its first HIGH consequence.
    pub genes: IndexMap<String, String>,
    /// The genes whose first HIGH entry lies in the last exon of its
    /// transcript (VEP's `EXON` is `n/n`).
    pub last_exon: Vec<String>,
    /// Gene to the transcript class of that consequence.
    pub transcript: IndexMap<String, &'static str>,
    pub transcript_id: IndexMap<String, String>,
    pub frequency: &'static str,
    pub weak: bool,
    pub why: Vec<String>,
    pub gq: Option<i128>,
    pub dp: Option<i128>,
    pub ad: Option<String>,
}

impl HighRecord {
    fn partial_genotype(&self) -> bool {
        Gt::parse(self.genotype.as_bytes()).is_some_and(|gt| gt.is_partial())
    }

    /// AD can describe allele balance, but does not replace GQ or DP
    /// for deciding whether to count a clinical genotype.
    pub fn unverified(&self) -> bool {
        self.gq.is_none() && self.dp.is_none()
    }

    pub(super) fn call_evidence(&self) -> Option<&'static str> {
        let array = self.why.iter().any(|why| why == og_clinvar::ARRAY_REVIEW);
        og_clinvar::unverified_call(array, self.gq.is_some(), self.dp.is_some())
    }
}

/// The consequences that truncate the protein, as ACMG counts a truncating
/// TTN variant: nonsense, frameshift and canonical splice.
const TRUNCATING: [&str; 4] = [
    "stop_gained",
    "frameshift_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
];

/// The consequences that change no amino acid of the protein. Any other
/// term, or one VEP may add later, may change it.
const KEEPS_PROTEIN: [&str; 12] = [
    "synonymous_variant",
    "splice_region_variant",
    "splice_donor_5th_base_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "intron_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "stop_retained_variant",
    "start_retained_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
];

/// Whether every term of a ranked consequence (joined by `,`) leaves the
/// amino acids as they are.
fn keeps_protein(consequence: &str) -> bool {
    !consequence.is_empty() && consequence.split(',').all(|c| KEEPS_PROTEIN.contains(&c))
}

/// How far outside a TTN high-PSI run (its exons, padded 2 bases for the
/// canonical splice sites) a ClinVar P/LP variant can still change an
/// exon's splicing: the splice region and the intronic bases to about +/-20
/// where pathogenic non-canonical splice variants are found.
const SPLICE_WINDOW: i128 = 20;

/// VEP's terms for a variant near a splice site that is not a canonical
/// donor or acceptor base: the record's own evidence that it may change an
/// exon's splicing.
const SPLICE_REGION: [&str; 4] = [
    "splice_region_variant",
    "splice_donor_5th_base_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
];

/// VEP's terms for a change to a coding exon's sequence that is not a
/// truncating one: a record with one of these lies in an exon, so it is not
/// an intronic variant whose distance to the exon VEP may not have tagged.
const CODING: [&str; 9] = [
    "missense_variant",
    "synonymous_variant",
    "inframe_insertion",
    "inframe_deletion",
    "protein_altering_variant",
    "start_lost",
    "stop_lost",
    "stop_retained_variant",
    "coding_sequence_variant",
];

/// The coding terms of a consequence (terms joined by `,` or `&`).
fn coding(consequence: &str) -> Vec<&str> {
    consequence
        .split([',', '&'])
        .filter(|t| CODING.contains(t))
        .collect()
}

/// The splice-region terms of a consequence (terms joined by `,` or `&`).
fn splice_region(consequence: &str) -> Vec<&str> {
    consequence
        .split([',', '&'])
        .filter(|t| SPLICE_REGION.contains(t))
        .collect()
}

/// Whether a ranked consequence (terms joined by `,`) truncates.
fn truncating(consequence: &str) -> bool {
    consequence.split(',').any(|c| TRUNCATING.contains(&c))
}

/// Whether any transcript of a record (terms joined by `,` or `&`, as
/// [`every_consequence`] gives them) is truncated or removed.
fn null_on_a_transcript(consequence: &str) -> bool {
    consequence
        .split([',', '&'])
        .any(|t| TRUNCATING.contains(&t) || t == "transcript_ablation")
}

/// Whether VEP's `EXON` value (`n/total`) is the transcript's last exon.
fn in_last_exon(exon: &str) -> bool {
    exon.split_once('/')
        .is_some_and(|(n, total)| !n.is_empty() && n == total)
}

/// Why a HIGH-impact consequence that neither truncates the protein nor
/// removes the transcript is no predicted loss of function; `None` for one
/// that is. VEP's HIGH class also holds stop_lost, start_lost and
/// transcript_amplification.
fn not_loss_of_function(consequence: &str) -> Option<String> {
    if truncating(consequence) || consequence.split(',').any(|c| c == "transcript_ablation") {
        return None;
    }
    let terms: Vec<&str> = consequence.split(',').collect();
    let why = if terms.contains(&"stop_lost") {
        "a stop-lost change lengthens the protein instead of removing it"
    } else if terms.contains(&"start_lost") {
        "a start-lost change alters the first codon, weaker evidence of loss of function than \
         a truncating change"
    } else if terms.contains(&"transcript_amplification") {
        "a transcript amplification is an extra copy, not a loss"
    } else {
        "this consequence does not truncate the protein"
    };
    Some(format!(
        "VEP HIGH impact ({consequence}), but {why}: listed for review, not counted as a \
         predicted loss of function"
    ))
}

/// `chr2` and `2` name one chromosome.
fn same_chrom(a: &str, b: &str) -> bool {
    a.strip_prefix("chr").unwrap_or(a) == b.strip_prefix("chr").unwrap_or(b)
}

/// Compare the same allele across annotations using either chromosome spelling.
pub(super) fn same_allele(a: &Key, b: &Key) -> bool {
    same_chrom(&a.0, &b.0) && a.1 == b.1 && a.2 == b.2 && a.3 == b.3
}

/// Whether a candidate meets its gene's mechanism (`lof`) and footnote
/// (`limit`). `Err` excludes it, and `Ok(Some)` gives a condition still
/// needed for an ACMG finding. `high` says the candidate
/// is a HIGH-impact record; `consequence` is its ranked HIGH consequence
/// (for a ClinVar hit, that of its record in the clinical VCF: the HIGH one
/// when there is one, else the terms of every transcript when none changes
/// an amino acid, `None` otherwise); `clinical` is
/// `None` when no clinical VCF was read, else whether it holds a record of
/// the variant.
/// Also carries splice-region and non-truncating coding terms for TTN splice review.
fn gate(
    gene: &str,
    rule: &Rule,
    key: &Key,
    high: bool,
    consequence: Option<&str>,
    clinical: Option<bool>,
) -> Result<Option<String>, String> {
    let missense_note = |gene: &str| {
        format!(
            "SF v3.3 footnote e: ACMG reports a missense variant of {gene} only with case \
             evidence of cardiac disease, which OwnGenome cannot see; check that before you \
             read this as a finding"
        )
    };
    // TTN's footnote names its own reason for a call that does not truncate.
    if high
        && !matches!(rule.limit, Limit::TruncatingIn { .. })
        && let Some(why) = consequence.and_then(not_loss_of_function)
    {
        return Err(match rule.limit {
            Limit::MissenseNeedsCaseEvidence => format!("{why}. {}", missense_note(gene)),
            _ => why,
        });
    }
    if high && rule.lof == Lof::No {
        return Err(format!(
            "a predicted loss-of-function call does not count in {gene}: loss of function is not \
             an established cause of the disease ACMG lists it for (lof no in assets/acmg_sf.tsv, \
             from ClinGen's haploinsufficiency score); only a ClinVar P/LP variant counts"
        ));
    }
    let trunc = consequence.is_some_and(truncating);
    match &rule.limit {
        Limit::None => Ok(None),
        Limit::TruncatingIn { regions, name } => {
            let rule = format!(
                "SF v3.2 footnote f reports {gene} for nonsense and frameshift variants and for \
                 variants known to change the splicing of an exon with high PSI. OwnGenome \
                 counts on its own only a nonsense, frameshift or canonical splice variant in \
                 {name}"
            );
            // The bases the record's REF spans, POS to POS + len(REF) - 1: a
            // deletion that starts before a region and deletes into it (its
            // canonical splice site) lies in it.
            let last = key.1 + key.2.len().max(1) as i128 - 1;
            let inside = regions
                .iter()
                .any(|(c, start, end)| same_chrom(&key.0, c) && *start <= last && key.1 <= *end);
            // A run's ends are the outer edges of its first and last exons,
            // so a variant just outside one is near a high-PSI exon.
            let near = regions.iter().any(|(c, start, end)| {
                same_chrom(&key.0, c)
                    && start - SPLICE_WINDOW <= last
                    && key.1 <= end + SPLICE_WINDOW
            });
            let place = if inside {
                ""
            } else {
                " This variant lies just outside them, near the edge of a high-PSI exon."
            };
            let check = "check that it truncates TTN, as a nonsense or frameshift variant or \
                         through the splicing of a high-PSI exon";
            if inside && trunc {
                Ok(None)
            } else if high {
                Err(if inside {
                    format!("{rule}: this call does not truncate the protein")
                } else {
                    format!("{rule}: this variant lies outside them")
                })
            } else if !near {
                Err(format!("{rule}: this variant lies outside them"))
            } else {
                // A ClinVar hit in or next to a run: what its record shows.
                match clinical {
                    None => Ok(Some(format!(
                        "{rule}.{place} With no clinical VCF its consequence is not known \
                         here: {check}."
                    ))),
                    Some(false) => Ok(Some(format!(
                        "{rule}.{place} The clinical VCF holds no record of this variant, so its \
                         consequence is not known here: {check}."
                    ))),
                    Some(true) => {
                        let terms = consequence.unwrap_or("");
                        let splice = splice_region(terms);
                        let exonic = coding(terms);
                        if trunc {
                            // Only outside a run: its record truncates, but
                            // not inside the exons the rule names.
                            Ok(Some(format!(
                                "{rule}.{place} Its record in the clinical VCF is {terms}: {check}."
                            )))
                        } else if !splice.is_empty() {
                            Ok(Some(format!(
                                "{rule}.{place} Its record in the clinical VCF is {}, not nonsense, \
                                 frameshift or a canonical splice site, but a P/LP variant there \
                                 may change the splicing of a high-PSI exon: {check}.",
                                splice.join(", ")
                            )))
                        } else if !exonic.is_empty() {
                            // A coding change in an exon, with no splice
                            // term: VEP tags the exon's last bases as a
                            // splice region, so this one lies farther in.
                            Err(format!(
                                "{rule}: {} its record in the clinical VCF is {}, a coding change \
                                 with no splice-region term",
                                if inside {
                                    "this variant lies in them, and"
                                } else {
                                    "this variant lies outside them, and"
                                },
                                exonic.join(", ")
                            ))
                        } else {
                            // No coding and no splice term: an intronic
                            // variant, say. VEP's splice terms stop short of
                            // every base where a non-canonical variant can
                            // change splicing, and the runs hold no exon
                            // edges, so whether it lies near one is not
                            // known: held, not set apart.
                            Ok(Some(format!(
                                "{rule}.{place} Its record in the clinical VCF shows no coding or \
                                 splice-region consequence (an intronic variant, say). VEP tags \
                                 a splice region only close to an exon (to 17 bases before an \
                                 acceptor), but a P/LP variant up to about 21 bases before an \
                                 exon can change its splicing, so whether this one changes the \
                                 splicing of a high-PSI exon is not known here: {check}."
                            )))
                        }
                    }
                }
            }
        }
        // A HIGH-impact call that does not truncate left above.
        Limit::MissenseNeedsCaseEvidence if trunc || high => Ok(None),
        // Footnote e covers missense variants. One whose every term leaves
        // the amino acids as they are (a synonymous or splice-region
        // change) counts under the plain rule.
        Limit::MissenseNeedsCaseEvidence if consequence.is_some_and(keeps_protein) => Ok(None),
        Limit::MissenseNeedsCaseEvidence => Ok(Some(missense_note(gene))),
    }
}

/// Why a predicted loss-of-function call cannot meet its gene's Table 1
/// rule, so it is listed apart with that reason, not as a prediction
/// that may count: HFE counts only its
/// listed variant homozygous, and a recessive gene (or ABCD1 in a person
/// with two X chromosomes) needs two hits, so one heterozygous call with
/// no `partner` (another candidate allele or a called deletion of the
/// gene, or a step 5 table that was not checked) cannot be a finding on
/// its own. `None` keeps the call for review.
fn high_out_of_scope(
    gene: &str,
    rule: &Rule,
    key: &Key,
    gt: &str,
    partner: bool,
    context: &Context,
) -> Option<String> {
    let table = &rule.table_text;
    let one_het = og_clinvar::biallelic_diploid_alt_copies(gt.as_bytes()) == Some(1);
    match rule.report_if.as_str() {
        "hom_variant" => {
            let listed = rule.variants.contains_key(key);
            let hom = og_clinvar::biallelic_diploid_alt_copies(gt.as_bytes()) == Some(2);
            (!(listed && hom)).then(|| {
                let names: Vec<&str> = rule.variants.values().map(|a| a.name.as_str()).collect();
                format!(
                    "{gene} is reported only for \"{table}\" (ACMG SF v3.3 Table 1): this predicted \
                     loss-of-function call is not a homozygous {}",
                    names.join(" or ")
                )
            })
        }
        "biallelic" | "hemizygous" if one_het && !partner => {
            let two_x = context
                .copies
                .0
                .is_some_and(|x| (x - 2.0).abs() <= super::sections::KARYOTYPE_TOL);
            (rule.report_if == "biallelic" || two_x).then(|| {
                format!(
                    "{gene} is reported only for \"{table}\" (ACMG SF v3.3 Table 1): this is one \
                     heterozygous predicted loss-of-function call, and no other candidate allele \
                     or called deletion of {gene} was found, so the rule does not report it on \
                     its own"
                )
            })
        }
        _ => None,
    }
}

/// Whether step 5 called a passing deletion that removes coding bases of
/// `gene`. `sf_structural` lists a deletion only in a gene whose rule
/// counts one on its own, so a recessive gene's deletion (ATP7B, MUTYH,
/// ABCD1) is read here, from the rows, as a possible second hit. It only
/// keeps a lone predicted loss-of-function call for review; it never makes
/// the two a finding.
///
/// `None` when step 5's table was not checked: it is missing, cannot be
/// read, or predates the source filter and gene disruption columns (the
/// `sf_structural` rule). Only `Some(false)` is a checked negative. Step
/// 35's copy-number targets (`bin/cn_loci.tsv`) cover none of the
/// recessive or hemizygous genes of `acmg_sf.tsv`, so they cannot show a
/// deletion of one.
fn called_deletion(inp: &DeletionInputs, gene: &str) -> Option<bool> {
    let Ok(Some(rows)) = &inp.annotsv else {
        return None;
    };
    if rows.iter().any(|x| !x.common && x.filter_passed.is_none()) {
        return None;
    }
    Some(rows.iter().any(|x| {
        x.sv_type.as_deref() == Some("DEL")
            && x.filter_passed == Some(true)
            && x.gt.as_deref().is_some_and(phase::has_alt)
            && x.genes.iter().any(|g| g == gene)
            && x.disrupted_genes.iter().any(|g| g == gene)
    }))
}

/// The clinical VCF read once: its records count and its HIGH-impact
/// records. An error is the note of a file that cannot be read.
#[derive(Debug, Clone)]
pub struct ClinicalVcf {
    pub records: usize,
    /// Keyed by `(chrom, pos, ref, alt)`; an error is the collector's note
    /// (a POS that is no integer on a HIGH-impact record, a bad floor).
    pub high: Result<IndexMap<Key, HighRecord>, String>,
    /// The `(chrom, pos, ref, alt)` of every record, HIGH-impact or not, so
    /// a ClinVar hit the file holds with a consequence that does not
    /// truncate is told apart from one it does not hold at all. Step 23's
    /// clinical VCF has a few hundred records. Each maps a gene to the
    /// consequences of its entries on every transcript, whatever their
    /// impact (terms joined by `,`; no gene when the record has no CSQ).
    pub held: HashMap<Key, IndexMap<String, String>>,
    /// The splice-region terms (`SPLICE_REGION`) of every record that has
    /// any, by gene (`CSQ` SYMBOL): a ClinVar hit's own evidence that it may
    /// change an exon's splicing.
    pub splice: HashMap<Key, Vec<(String, String)>>,
}

impl ClinicalVcf {
    /// One pass over the file, line by line: a whole-genome clinical VCF
    /// is never held in memory.
    pub fn read(path: &str) -> Result<ClinicalVcf, String> {
        Self::read_with_visibility(path, false)
    }

    pub(super) fn read_with_visibility(path: &str, hide: bool) -> Result<ClinicalVcf, String> {
        let mut genes = crate::secondary_findings::VcfGenes::default();
        let mut records = 0;
        let mut scan = HighScan::default();
        text::each_vcf_line(path, |l| {
            if hide && genes.hides(l) {
                return;
            }
            if !l.starts_with('#') {
                records += 1;
            }
            scan.line(l);
        })
        .map_err(|e| e.unreadable(path))?;
        let held = std::mem::take(&mut scan.held);
        let splice = std::mem::take(&mut scan.splice);
        Ok(ClinicalVcf {
            records,
            high: scan.finish(),
            held,
            splice,
        })
    }
}

/// The `(SYMBOL, terms)` of each gene of a record line whose `CSQ` entries
/// have splice-region ([`SPLICE_REGION`]) or coding ([`CODING`]) terms,
/// whatever their impact: the record's own evidence of where it lies.
fn splice_terms(fm: &[String], line: &str) -> Vec<(String, String)> {
    let col = |name: &str| fm.iter().position(|c| c == name);
    let (Some(cons), Some(sym)) = (col("Consequence"), col("SYMBOL")) else {
        return Vec::new();
    };
    let info = line.split('\t').nth(7).unwrap_or("");
    let Some(csq) = info.split(';').find_map(|kv| kv.strip_prefix("CSQ=")) else {
        return Vec::new();
    };
    let mut out: Vec<(String, String)> = Vec::new();
    for entry in csq.split(',') {
        let v: Vec<&str> = entry.split('|').collect();
        let consequence = v.get(cons).copied().unwrap_or("");
        let gene = v.get(sym).copied().unwrap_or("");
        if gene.is_empty() {
            continue;
        }
        let mut terms = splice_region(consequence);
        terms.extend(coding(consequence));
        if terms.is_empty() {
            continue;
        }
        match out.iter_mut().find(|(g, _)| g == gene) {
            Some((_, have)) => {
                for t in terms {
                    if !have.split(',').any(|h| h == t) {
                        have.push(',');
                        have.push_str(t);
                    }
                }
            }
            None => out.push((gene.to_owned(), terms.join(","))),
        }
    }
    out
}

/// `csq_high_impact_genes`, fed one line at a time. The floors come from
/// the header (`clinical_call_floor`), which ends at the first line that
/// does not start with `##`.
#[derive(Default)]
struct HighScan {
    array: bool,
    header: Vec<String>,
    floor: Option<Result<ClinicalFloor, String>>,
    fmt: Option<Vec<String>>,
    out: IndexMap<Key, HighRecord>,
    err: Option<String>,
    held: HashMap<Key, IndexMap<String, String>>,
    splice: HashMap<Key, Vec<(String, String)>>,
}

impl HighScan {
    fn line(&mut self, line: &str) {
        if self.floor.is_none() {
            if line.starts_with("##") {
                self.array |= super::clinvar::array_source(line);
                self.header.push(line.to_owned());
            } else {
                self.floor = Some(ClinicalFloor::read(&std::mem::take(&mut self.header)));
            }
        }
        if !line.starts_with('#') {
            let f: Vec<&str> = line.splitn(6, '\t').collect();
            if let (Some(c), Some(Ok(p)), Some(r), Some(a)) = (
                f.first(),
                f.get(1).map(|p| crate::int(p)),
                f.get(3),
                f.get(4),
            ) {
                let key = ((*c).to_owned(), p, (*r).to_owned(), (*a).to_owned());
                let info = f.get(5).and_then(|rest| rest.split('\t').nth(2));
                let consequences = match (self.fmt.as_ref(), info) {
                    (Some(fm), Some(info)) => every_consequence(fm, info),
                    _ => IndexMap::new(),
                };
                if let Some(terms) = self.fmt.as_ref().map(|fm| splice_terms(fm, line))
                    && !terms.is_empty()
                {
                    self.splice.insert(key.clone(), terms);
                }
                self.held.insert(key, consequences);
            }
        }
        if self.err.is_some() {
            return;
        }
        if line.starts_with("##INFO=<ID=CSQ") {
            self.fmt = line.split_once("Format: ").and_then(|(_, f)| {
                let f = f.split('"').next().unwrap_or("");
                (!f.is_empty()).then(|| f.split('|').map(str::to_owned).collect())
            });
            return;
        }
        let Some(Ok(floor)) = &self.floor else { return };
        let Some(fm) = self.fmt.as_ref() else { return };
        if line.starts_with('#')
            || !fm.iter().any(|c| c == "IMPACT")
            || !fm.iter().any(|c| c == "SYMBOL")
        {
            return;
        }
        if let Err(e) = high_record(fm, line, floor, self.array, &mut self.out) {
            self.err = Some(e);
        }
    }

    fn finish(mut self) -> Result<IndexMap<Key, HighRecord>, String> {
        let floor = self
            .floor
            .take()
            .unwrap_or_else(|| ClinicalFloor::read(&self.header));
        floor?;
        match self.err {
            Some(e) => Err(e),
            None => Ok(self.out),
        }
    }
}

/// Gene to the consequences of every CSQ entry in one INFO column, on
/// every transcript and whatever their impact, terms joined by `,`. A
/// ClinVar assertion names no transcript here, so no one transcript (not
/// even MANE Select) speaks for the others.
fn every_consequence(fm: &[String], info: &str) -> IndexMap<String, String> {
    let at = |k: &str| fm.iter().position(|c| c == k);
    let mut genes: IndexMap<String, String> = IndexMap::new();
    let (Some(gi), Some(ci)) = (at("SYMBOL"), at("Consequence")) else {
        return genes;
    };
    let csq = info_map(info).get("CSQ").copied().unwrap_or("");
    for e in csq
        .split(',')
        .map(|t| t.split('|').collect::<Vec<_>>())
        .filter(|v| v.len() == fm.len())
    {
        if e[gi].is_empty() || e[ci].is_empty() {
            continue;
        }
        let terms = genes.entry(e[gi].to_owned()).or_default();
        for t in e[ci].split('&') {
            if !terms.split(',').any(|x| x == t) {
                if !terms.is_empty() {
                    terms.push(',');
                }
                terms.push_str(t);
            }
        }
    }
    genes
}

/// One data line of `csq_high_impact_genes`.
fn high_record(
    fm: &[String],
    line: &str,
    floor: &ClinicalFloor,
    array: bool,
    out: &mut IndexMap<Key, HighRecord>,
) -> Result<(), String> {
    let r: Vec<String> = line.split('\t').map(str::to_owned).collect();
    if r.len() < 8 {
        return Ok(());
    }
    let (entries, freq) = csq_rank(fm, info_map(&r[7]).get("CSQ").copied().unwrap_or(""));
    let mut genes: IndexMap<String, String> = IndexMap::new();
    let mut transcript = IndexMap::new();
    let mut transcript_id = IndexMap::new();
    let mut last_exon = Vec::new();
    for e in entries.into_iter().filter(|e| e.impact == "HIGH") {
        if !genes.contains_key(&e.gene) {
            if in_last_exon(&e.exon) {
                last_exon.push(e.gene.clone());
            }
            transcript.insert(e.gene.clone(), e.transcript);
            if !e.transcript_id.is_empty() {
                transcript_id.insert(e.gene.clone(), e.transcript_id);
            }
            genes.insert(e.gene, e.consequence);
        }
    }
    if genes.is_empty() {
        return Ok(());
    }
    let gt = text::gt_of(&r).to_owned();
    let (weak, mut why, gq, dp, ad) = if r.len() > 9 {
        call_check(&r[8], &r[9], floor)
    } else {
        (false, Vec::new(), None, None, None)
    };
    if array {
        why.push(og_clinvar::ARRAY_REVIEW.to_owned());
    }
    let pos = text::pos(&r)?;
    out.insert(
        (r[0].clone(), pos, r[3].clone(), r[4].clone()),
        HighRecord {
            genotype: gt,
            ps: gt_field(&r, "PS"),
            genes,
            last_exon,
            transcript,
            transcript_id,
            frequency: freq,
            weak,
            why,
            gq,
            dp,
            ad,
        },
    );
    Ok(())
}

/// A source of a candidate variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Kind {
    ClinVar,
    High,
    Sv,
}

impl Kind {
    fn source(self) -> &'static str {
        match self {
            Kind::ClinVar => "ClinVar",
            Kind::High => "HIGH impact",
            Kind::Sv => "AnnotSV",
        }
    }
}

/// Evidence and display fields for one candidate.
struct Cand {
    kind: Kind,
    gene: String,
    fields: IndexMap<String, Value>,
    key: Option<Key>,
    gq: Option<i128>,
    dp: Option<i128>,
    ad: Option<String>,
    floor: Floor,
    flagged: bool,
    gt: String,
    disease: Disease,
    recessive_condition: bool,
    /// ClinVar names a condition of [`dominant_missense_condition`].
    dominant_missense_condition: bool,
    apart: Option<String>,
}

impl Cand {
    fn held_only(&self) -> bool {
        matches!(
            (&self.apart, self.fields.get("call_evidence")),
            (Some(apart), Some(Value::Str(held))) if apart == held
        )
    }
}

/// `CHROM:POS:REF:ALT` joined by `|`, as step 06 writes `PGP_JOINED_FROM`.
/// `sf_structural`: step 05's class 4 and 5 SVs in genes whose rule allows
/// them, and the class 4 or 5 deletions over a gene's sv_regions. Comparable
/// common events are excluded. A partial match or uncertain population
/// evidence stays available for review.
fn sf_structural(
    inp: &DeletionInputs,
    rules: &IndexMap<String, Rule>,
) -> (Vec<Cand>, bool, Option<String>) {
    let rows = match &inp.annotsv {
        Err(e) => {
            return (
                Vec::new(),
                false,
                Some(format!("the AnnotSV table could not be read: {e}")),
            );
        }
        Ok(None) => return (Vec::new(), false, None),
        Ok(Some(rows)) => rows,
    };
    if rows.iter().any(|x| !x.common && x.filter_passed.is_none()) {
        return (
            Vec::new(),
            false,
            Some("Step 5's table lacks source filter or gene disruption evidence. Rerun step 5 with source VCF FILTER values and a readable transcript BED, then verify the checked table contains Source_filter and Disrupted_genes.".into()),
        );
    }
    let mut out = Vec::new();
    for x in rows {
        if x.common
            || !matches!(x.class(), "4" | "5")
            || x.filter_passed != Some(true)
            || !x.gt.as_deref().is_some_and(phase::has_alt)
        {
            continue;
        }
        let (chrom, span) = x.sv.split_once(':').unwrap_or((&x.sv, ""));
        let (a, b) = span.split_once('-').unwrap_or((span, ""));
        let chrom = if chrom.starts_with("chr") {
            chrom.to_owned()
        } else {
            format!("chr{chrom}")
        };
        let mut hits: IndexMap<String, Option<String>> = IndexMap::new();
        for g in x.disrupted_genes.iter().filter(|g| x.genes.contains(g)) {
            if rules.get(g).is_some_and(|r| r.sv_cn) {
                hits.insert(g.clone(), None);
            }
        }
        let sv_type = x.sv_type.as_deref().unwrap_or("None");
        let (an, bn) = (
            isdigit(a).then(|| crate::int(a).ok()).flatten(),
            isdigit(b).then(|| crate::int(b).ok()).flatten(),
        );
        for (g, rule) in rules {
            for (c, rs, re, name) in &rule.sv_regions {
                if let (Some(an), Some(bn)) = (an, bn)
                    && sv_type == "DEL"
                    && x.disrupted_genes.iter().any(|gene| gene == "EPCAM")
                    && *c == chrom
                    && an <= *re
                    && bn >= *rs
                    && !hits.contains_key(g)
                {
                    hits.insert(g.clone(), Some(name.clone()));
                }
            }
        }
        hits.sort_keys();
        for (g, via) in hits {
            let mut f = IndexMap::new();
            f.insert("gene".into(), Value::Str(g.clone()));
            f.insert(
                "variant".into(),
                Value::Str(format!("{sv_type} {chrom}:{a}-{b}")),
            );
            f.insert("acmg_class".into(), Value::Str(x.class().to_owned()));
            f.insert("caller".into(), opt_s(x.caller.as_deref()));
            f.insert("support".into(), opt_int(x.support));
            f.insert("via".into(), opt_s(via.as_deref()));
            let partial =
                x.gt.as_deref()
                    .and_then(|gt| Gt::parse(gt.as_bytes()))
                    .is_some_and(|gt| gt.is_partial());
            // Only a deletion that removes coding bases counts. A DUP, INV,
            // INS or BND with a breakpoint in the gene does not by itself
            // establish loss of function: a duplication with one breakpoint
            // inside leaves a whole copy, and one with both inside scores no
            // points without evidence such as a tandem copy that shifts the
            // reading frame (ACMG/ClinGen CNV standard, gains, section 2;
            // ClinGen PVS1). Such a call is listed for review.
            let intragenic = x.intragenic_genes.as_ref().map(|genes| genes.contains(&g));
            let apart = if partial {
                Some("The structural variant has a partial genotype. Confirm the genotype before interpreting it.".into())
            } else if sv_type != "DEL" {
                Some(match (sv_type, intragenic) {
                    ("DUP" | "INV", Some(true)) => format!(
                        "Both breakpoints of this {sv_type} lie in {g}, but whether it disrupts {g} (for example a tandem copy that shifts the reading frame) is not established from the call. Review the breakpoints and coding effect."
                    ),
                    ("DUP" | "INV", Some(false)) => format!(
                        "No single transcript of {g} contains both breakpoints of this {sv_type}, so its effect on {g} is not established. Review the breakpoints and coding effect."
                    ),
                    (_, None) => format!(
                        "Step 5's table predates the check of where the breakpoints of this {sv_type} lie in {g}, so its effect on {g} is not established. Rerun step 5, then review the breakpoints and coding effect."
                    ),
                    _ => format!(
                        "Only one breakpoint of this {sv_type} is resolved in {g} (its other end is not on this row), so its effect on {g} is not established. Review the breakpoints and coding effect."
                    ),
                })
            } else {
                match x.clinical_common.as_deref() {
                    Some("yes") => Some("A similar common structural variant overlaps this call. Confirm the breakpoints and coding effect before interpreting it.".into()),
                    Some("no") => None,
                    _ => Some("Population evidence for a comparable structural variant is incomplete. Review the breakpoints and coding effect.".into()),
                }
            };
            out.push(Cand {
                kind: Kind::Sv,
                gene: g,
                fields: f,
                key: None,
                gq: None,
                dp: None,
                ad: None,
                floor: Floor::default(),
                flagged: false,
                gt: String::new(),
                disease: Disease::default(),
                recessive_condition: false,
                dominant_missense_condition: false,
                apart,
            });
        }
    }
    // A run where AnnotSV gave no class to some SVs: the count is of the
    // classified ones, and the note says so beside it. A table that may be
    // from an earlier run says that instead: its status gives no counts.
    let note = inp
        .annotsv_unclassified
        .as_ref()
        .map(|why| format!("{why}: not in the class 4/5 SV count"))
        .or_else(|| inp.annotsv_doubt.clone());
    (out, true, note)
}

/// The disease ACMG lists a gene for: its name (the `phenotype` column of
/// `assets/acmg_sf.tsv`) and the keys a ClinVar condition is matched by
/// (`phenotype_keys`): database ids such as `OMIM:171400`, Table 1's MIM
/// disorder numbers, and phrases looked for in ClinVar's condition names.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Phenotype {
    pub name: String,
    pub ids: Vec<String>,
    pub phrases: Vec<String>,
}

/// Database prefixes a key of `phenotype_keys` can be an id of.
const ID_PREFIXES: [&str; 4] = ["OMIM:", "MedGen:", "MONDO:", "Orphanet:"];

/// Condition names that ClinVar gives a whole panel of genes, not one
/// disease (normalized as [`words`] writes them). They say nothing for or
/// against the ACMG disease, so they never set the mark.
const PANEL_TERMS: [&str; 11] = [
    "not provided",
    "not specified",
    "see cases",
    "inborn genetic diseases",
    "hereditary cancer predisposing syndrome",
    "cardiovascular phenotype",
    "cardiac arrhythmia",
    "cardiomyopathy",
    "familial cardiomyopathy",
    "arrhythmogenic cardiomyopathy",
    "primary familial cardiomyopathy",
];

/// What follows the gene in ClinVar's name for every disease of one gene,
/// such as "RYR1-related disorder" (normalized as [`words`] writes them).
const UMBRELLA_TAILS: [&str; 5] = [
    "related disorder",
    "related disorders",
    "related condition",
    "related conditions",
    "related cancer predisposition",
];

/// Whether `name` only names `gene`, as "RYR1-related disorder" does on a
/// RYR1 hit. Like a panel term it says nothing for or against the ACMG
/// disease. Another gene's such name ("FBXO11-related disorders" on an
/// MSH6 hit) is not this.
pub(crate) fn umbrella(gene: &str, name: &str) -> bool {
    let (g, n) = (words(gene), words(name));
    !g.is_empty()
        && n.strip_prefix(g.as_str())
            .and_then(|tail| tail.strip_prefix(' '))
            .is_some_and(|tail| UMBRELLA_TAILS.contains(&tail))
}

/// A Latin letter with a diacritic as its plain letters (é as e, ö as o,
/// ß as ss), and a combining mark dropped: ClinVar writes "Alstrom" and
/// "Muir-Torré" where a panel writes "Alström" and "Muir-Torre", the same
/// disease. `None` keeps the character.
fn plain(c: char) -> Option<&'static str> {
    Some(match c {
        '\u{0300}'..='\u{036f}' => "",
        'à' | 'á' | 'â' | 'ã' | 'ä' | 'å' | 'ā' | 'ă' | 'ą' => "a",
        'æ' => "ae",
        'ç' | 'ć' | 'ĉ' | 'ċ' | 'č' => "c",
        'ď' | 'đ' | 'ð' => "d",
        'è' | 'é' | 'ê' | 'ë' | 'ē' | 'ĕ' | 'ė' | 'ę' | 'ě' => "e",
        'ĝ' | 'ğ' | 'ġ' | 'ģ' => "g",
        'ĥ' | 'ħ' => "h",
        'ì' | 'í' | 'î' | 'ï' | 'ĩ' | 'ī' | 'ĭ' | 'į' | 'ı' => "i",
        'ĵ' => "j",
        'ķ' => "k",
        'ĺ' | 'ļ' | 'ľ' | 'ŀ' | 'ł' => "l",
        'ñ' | 'ń' | 'ņ' | 'ň' => "n",
        'ò' | 'ó' | 'ô' | 'õ' | 'ö' | 'ø' | 'ō' | 'ŏ' | 'ő' => "o",
        'œ' => "oe",
        'ŕ' | 'ŗ' | 'ř' => "r",
        'ś' | 'ŝ' | 'ş' | 'š' => "s",
        'ß' => "ss",
        'ţ' | 'ť' | 'ŧ' => "t",
        'ù' | 'ú' | 'û' | 'ü' | 'ũ' | 'ū' | 'ŭ' | 'ů' | 'ű' | 'ų' => "u",
        'ŵ' => "w",
        'ý' | 'ÿ' | 'ŷ' => "y",
        'ź' | 'ż' | 'ž' => "z",
        _ => return None,
    })
}

/// A name as the matching reads it: lower case, accents dropped (`plain`),
/// and every run of characters other than letters and digits one space.
pub fn words(s: &str) -> String {
    let mut folded = String::with_capacity(s.len());
    for c in s.to_lowercase().chars() {
        match plain(c) {
            Some(p) => folded.push_str(p),
            None => folded.push(c),
        }
    }
    folded
        .split(|c: char| !c.is_alphanumeric())
        .filter(|w| !w.is_empty())
        .collect::<Vec<_>>()
        .join(" ")
}

/// Whether the label names a disease rather than a placeholder or panel term.
pub fn explicit_disease_name(gene: &str, name: &str) -> bool {
    let normalized = words(name);
    !normalized.is_empty() && !PANEL_TERMS.contains(&normalized.as_str()) && !umbrella(gene, name)
}

pub(super) fn explicit_disease(gene: &str, condition: &Condition) -> bool {
    !condition.placeholder() && explicit_disease_name(gene, &condition.name)
}

/// ClinVar sometimes qualifies a MONDO identifier with an extra namespace.
fn disease_id(id: &str) -> &str {
    id.strip_prefix("MONDO:MONDO:")
        .map_or(id, |_| &id["MONDO:".len()..])
}

/// ClinGen SF v3.3 lists a recessive condition as well as a dominant one
/// for these genes. A call restricted to the recessive condition needs two
/// alleles. Keep an independently matched dominant condition eligible.
fn recessive_condition(gene: &str, phenotype: &Phenotype, conditions: &[Condition]) -> bool {
    let (ids, phrases): (&[&str], &[&str]) = match gene {
        "KCNQ1" => (
            &["MONDO:0002441", "OMIM:220400"],
            &["jervell and lange nielsen syndrome"],
        ),
        "MLH1" | "MSH2" | "MSH6" | "PMS2" => (
            &[
                "MONDO:0010159",
                "OMIM:276300",
                "OMIM:619096",
                "OMIM:619097",
                "OMIM:619101",
            ],
            &[
                "mismatch repair cancer syndrome",
                "constitutional mismatch repair deficiency",
                "cmmrd",
            ],
        ),
        _ => return false,
    };
    let is_recessive = |c: &Condition| {
        c.ids.iter().any(|id| ids.contains(&disease_id(id)))
            || matches_phrase(&words(&c.name), phrases.iter().copied())
    };
    let mut supported = conditions.iter().filter(|c| phenotype.matches(c));
    supported
        .next()
        .is_some_and(|first| is_recessive(first) && supported.all(is_recessive))
}

/// The disease a hit is shown under. KCNQ1 and KCNH2 are listed for long QT
/// syndrome, and ClinGen's SF v3.3 pairs make short QT syndrome reportable
/// for both. The two change the QT interval in opposite directions, so a hit
/// whose supported ClinVar conditions are all short QT is shown as short QT,
/// and a hit that names both is shown as either.
fn shown_phenotype(gene: &str, phenotype: &Phenotype, conditions: &[Condition]) -> String {
    const SHORT_PHRASE: &str = "short qt syndrome";
    let short_ids: &[&str] = match gene {
        "KCNQ1" => &["MONDO:0000453", "OMIM:609621"],
        "KCNH2" => &["MONDO:0000453", "OMIM:609620"],
        _ => return phenotype.name.clone(),
    };
    let short = Phenotype {
        name: String::new(),
        ids: short_ids.iter().map(|s| (*s).to_owned()).collect(),
        phrases: vec![SHORT_PHRASE.to_owned()],
    };
    let long = Phenotype {
        name: String::new(),
        ids: phenotype
            .ids
            .iter()
            .filter(|id| !short_ids.contains(&disease_id(id)))
            .cloned()
            .collect(),
        phrases: phenotype
            .phrases
            .iter()
            .filter(|p| p.as_str() != SHORT_PHRASE)
            .cloned()
            .collect(),
    };
    let supported: Vec<_> = conditions.iter().filter(|c| phenotype.matches(c)).collect();
    match (
        supported.iter().any(|c| long.matches(c)),
        supported.iter().any(|c| short.matches(c)),
    ) {
        (false, true) => "short QT syndrome".to_owned(),
        (true, true) => format!("{} or short QT syndrome", phenotype.name),
        _ => phenotype.name.clone(),
    }
}

/// The disease a saved ClinVar row of KCNQ1 or KCNH2 without its own
/// `acmg_phenotype` is shown under, by `shown_phenotype` of the conditions
/// the row holds: `names` is its `clinvar_condition` (names joined by
/// " / ") and `ids` its `clinvar_condition_ids`. A row with neither gets the
/// disease the gene is listed for. `None` for any other gene, whose rows all
/// have one listed disease.
pub fn saved_qt_phenotype(gene: &str, names: &str, ids: Vec<String>) -> Option<String> {
    if !matches!(gene, "KCNQ1" | "KCNH2") {
        return None;
    }
    let cell = |name| crate::secondary_findings::listed_cell(gene, name);
    let listed = Phenotype::of(cell("phenotype"), cell("phenotype_keys"))?;
    let mut conditions: Vec<Condition> = names
        .split(" / ")
        .filter(|n| !n.is_empty())
        .map(|n| Condition {
            name: n.to_owned(),
            ids: Vec::new(),
        })
        .collect();
    // The summary does not say which name an id belongs to.
    conditions.push(Condition {
        name: String::new(),
        ids,
    });
    Some(shown_phenotype(gene, &listed, &conditions))
}

/// Whether ClinVar names a condition that, for this gene, is the ACMG
/// disease only when a missense or in-frame variant causes it. DES:
/// desmin-related myofibrillar myopathy (MFM1, OMIM 601419) is one disease
/// with the cardiomyopathy and conduction disease ACMG lists DES for, from
/// dominant missense and in-frame variants; DES null alleles cause a
/// recessive myopathy (`assets/acmg_lof_overrides.tsv`). Such a condition
/// is not a key of `phenotype_keys`: the tier counts it only for a variant
/// the clinical VCF holds and that does not truncate.
fn dominant_missense_condition(gene: &str, conditions: &[Condition]) -> bool {
    let (ids, phrases): (&[&str], &[&str]) = match gene {
        "DES" => (
            &["OMIM:601419", "MONDO:0011076"],
            &[
                "desmin related myofibrillar myopathy",
                "myofibrillar myopathy 1",
                "myopathy myofibrillar 1",
                "desminopathy",
            ],
        ),
        _ => return false,
    };
    conditions.iter().any(|c| {
        c.ids.iter().any(|id| ids.contains(&disease_id(id)))
            || matches_phrase(&words(&c.name), phrases.iter().copied())
    })
}

fn matches_phrase<'a>(name: &str, phrases: impl Iterator<Item = &'a str>) -> bool {
    phrases.into_iter().any(|p| {
        name.match_indices(p)
            .any(|(i, _)| i == 0 || name.as_bytes()[i - 1] == b' ')
    })
}

impl Phenotype {
    /// Reads one row's two cells; `None` when the row has no keys (an
    /// `acmg_sf.tsv` without the columns, or a `.` cell).
    pub(crate) fn of(name: Option<&str>, keys: Option<&str>) -> Option<Phenotype> {
        let mut p = Phenotype {
            name: name
                .filter(|n| !matches!(*n, "" | "."))
                .unwrap_or("")
                .to_owned(),
            ..Phenotype::default()
        };
        for k in keys.unwrap_or("").split(';').map(str::trim) {
            if k.is_empty() || k == "." {
                continue;
            }
            if ID_PREFIXES.iter().any(|p| k.starts_with(p)) {
                p.ids.push(k.to_owned());
            } else {
                p.phrases.push(words(k));
            }
        }
        (!p.ids.is_empty() || !p.phrases.is_empty()).then_some(p)
    }

    /// Whether ClinVar's condition is this disease: one of its ids is a key,
    /// or a key phrase starts a word of its name ("multiple endocrine
    /// neoplasia type 2" is in "multiple endocrine neoplasia type 2a").
    pub fn matches(&self, c: &Condition) -> bool {
        c.ids
            .iter()
            .any(|id| self.ids.iter().any(|key| disease_id(key) == disease_id(id)))
            || self.matches_name(&c.name)
    }

    /// Whether a condition label matches one of this phenotype's configured phrases.
    pub fn matches_name(&self, name: &str) -> bool {
        matches_phrase(&words(name), self.phrases.iter().map(String::as_str))
    }

    /// The mark on a hit of `gene`: every condition ClinVar names for the
    /// allele is another disease. A placeholder, a panel term or a name
    /// that only names `gene` counts neither way, so a hit whose only
    /// condition is "not provided", "Hereditary cancer-predisposing
    /// syndrome" or "RYR1-related disorder" (on RYR1) is not marked. A
    /// condition with ids and no name never sets the mark, but its ids can
    /// still be the ACMG disease.
    pub fn other_disease(&self, gene: &str, conditions: &[Condition]) -> bool {
        conditions.iter().any(|c| explicit_disease(gene, c))
            && !conditions.iter().any(|c| self.matches(c))
    }

    /// The VCF class is aggregated for the variant, with no class attached
    /// to individual conditions. Use the existing phenotype keys and shared
    /// condition IDs so known synonyms do not look like competing diseases.
    fn aggregate_review(&self, gene: &str, conditions: &[Condition]) -> Option<String> {
        let matched: Vec<_> = conditions.iter().filter(|c| self.matches(c)).collect();
        if matched.is_empty() {
            // RYR1 also causes myopathies, and CACNA1S periodic paralysis. An
            // umbrella condition alone provides insufficient evidence for an
            // ACMG malignant hyperthermia result.
            return (!conditions.iter().any(|c| explicit_disease(gene, c)))
                .then(|| format!(
                    "ClinVar's aggregate classification lacks a specific condition for {}. Check the condition-specific classification.",
                    self.name
                ));
        }
        let competing: Vec<_> = conditions
            .iter()
            .filter(|c| {
                explicit_disease(gene, c)
                    && !self.matches(c)
                    && !matched
                        .iter()
                        .any(|target| c.ids.iter().any(|id| target.ids.contains(id)))
            })
            .map(|c| c.name.as_str())
            .collect();
        (!competing.is_empty()).then(|| {
            format!(
                "ClinVar also lists {}. Check the condition-specific classification for {} because the VCF class is aggregated across conditions.",
                competing.join(" / "),
                self.name
            )
        })
    }
}

/// The genes ACMG lists for malignant hyperthermia. Each also causes other
/// diseases (RYR1 myopathies, CACNA1S hypokalemic periodic paralysis), so a
/// ClinVar class aggregated across conditions goes to review unless every
/// explicit condition is malignant hyperthermia.
const AGGREGATE_REVIEW: [&str; 2] = ["RYR1", "CACNA1S"];

/// `{gene: phenotype}` of `acmg_sf.tsv`: the genes whose row has keys.
pub fn phenotypes(assets: &str) -> Result<HashMap<String, Phenotype>, String> {
    let mut out = HashMap::new();
    for r in asset_rows(assets, "acmg_sf.tsv")? {
        let cell = |k: &str| r.get(k).flatten();
        if let (Some(g), Some(p)) = (
            cell("gene"),
            Phenotype::of(cell("phenotype"), cell("phenotype_keys")),
        ) {
            out.insert(g.to_owned(), p);
        }
    }
    Ok(out)
}

/// What the ACMG tier reads.
pub struct Inputs<'a> {
    pub assets: &'a str,
    /// Step 06's floor and hits, or the note of a hits VCF that cannot be
    /// read; `None` without one.
    pub hits: Option<&'a Result<HitRecords, String>>,
    /// The clinical VCF, or its note; `None` without one.
    pub clinical: Option<&'a Result<ClinicalVcf, String>>,
    pub deletions: &'a DeletionInputs,
}

/// `acmg_sf_or_note`: the tier, or `Ok` of the unavailable form when a
/// list or an input cannot be read. An `Err` is the collector's note of the
/// whole clinical section.
pub fn acmg_sf(i: &Inputs) -> Result<Value, String> {
    acmg_sf_with_context(i, &Context::default())
}

pub(super) fn acmg_sf_with_context(i: &Inputs, context: &Context) -> Result<Value, String> {
    match tier(i, context)? {
        Ok(v) => Ok(v),
        Err(why) => Ok(obj([
            ("version", Value::Str(ACMG_SF_VERSION.into())),
            ("unavailable", Value::Str(why)),
            ("clinvar_hits", Value::Array(Vec::new())),
            ("high_impact", Value::Array(Vec::new())),
            ("structural", Value::Array(Vec::new())),
            ("not_reported", Value::Array(Vec::new())),
        ])),
    }
}

/// `acmg_sf_tier`: the outer error is the section's note, the inner one
/// the reason the tier is unavailable.
fn tier(i: &Inputs, context: &Context) -> Result<Result<Value, String>, String> {
    let rules = match acmg_sf_rules(i.assets) {
        Ok(r) => r,
        Err(e) => return Ok(Err(e)),
    };
    // The list was read just above, so its phenotypes read too.
    let pheno = phenotypes(i.assets).unwrap_or_default();
    let mut clinvar: Vec<Cand> = Vec::new();
    let mut unverified = HashMap::new();
    // The alleles step 06's cDNA read check flagged: a HIGH-impact record of
    // the same allele is held too, even with a sound call of its own.
    let mut cdna = HashMap::new();
    // What the check says of each hit. The HIGH-impact record of the same
    // allele says it too; step 06 reads no other HIGH-impact record.
    let mut states = HashMap::new();
    if let Some(h) = i.hits {
        let (floor, recs) = match h {
            Ok(x) => x,
            Err(e) => return Ok(Err(e.clone())),
        };
        for r in recs {
            let row = Hit::parse(r, *floor)?;
            if let Some(flag) = &row.cdna_review {
                cdna.insert(row.key(), flag.clone());
            }
            if let Some(state) = &row.cdna_state {
                states.insert(row.key(), state.clone());
            }
            if let Some(reason) = row.evidence() {
                unverified.insert(row.key(), reason);
            }
            let info = info_map(&r[7]);
            if !info.get("CLNSIG").is_some_and(|significance| {
                significance
                    .split('|')
                    .any(|class| og_clinvar::conflicting::plp_class(class.as_bytes()))
            }) {
                continue;
            }
            let gt = text::gt_of(r).to_owned();
            for g in row.gene.split(',') {
                if !rules.contains_key(g) {
                    continue;
                }
                let mut f = IndexMap::new();
                f.insert("gene".into(), Value::Str(g.to_owned()));
                f.insert("variant".into(), Value::Str(row.variant()));
                let ad = gt_field(r, "AD");
                for (k, v) in origin_fields(g, ad.as_deref()) {
                    f.insert(k.into(), v);
                }
                f.insert("significance".into(), Value::Str(row.significance.clone()));
                f.insert("stars".into(), Value::Int(row.stars.into()));
                f.insert("low_confidence".into(), Value::Bool(row.low_confidence));
                if let Some(reason) = row.evidence() {
                    f.insert("call_evidence".into(), Value::Str(reason));
                }
                Hit::put_cdna_state(row.cdna_state.as_ref(), &mut f);
                if row.combined_allele != "." {
                    f.insert(
                        "combined_allele".into(),
                        Value::Str(row.combined_allele.clone()),
                    );
                }
                if let Some(n) = row.neighbour_for_gene(g) {
                    f.insert("neighbour".into(), Value::Str(n));
                }
                // The condition ClinVar names, and whether it is another
                // disease than the one ACMG lists the gene for: GENEINFO
                // alone would put a RET Hirschsprung hit in the MEN2 slot.
                // The card keeps such evidence outside its reported hits.
                let phenotype = pheno.get(g);
                let conditions = row.conditions.as_deref().unwrap_or_default();
                if row.conditions.is_some() {
                    for (k, v) in condition_fields(conditions) {
                        f.insert(k.into(), v);
                    }
                    if let Some(p) = phenotype {
                        f.insert(
                            "acmg_phenotype".into(),
                            Value::Str(shown_phenotype(g, p, conditions)),
                        );
                        f.insert(
                            "condition_not_acmg".into(),
                            Value::Bool(p.other_disease(g, conditions)),
                        );
                    }
                }
                // An aggregate RYR1 or CACNA1S P/LP class can reflect
                // myopathy or periodic paralysis even when the same allele
                // is VUS for malignant hyperthermia.
                let review = phenotype
                    .filter(|_| AGGREGATE_REVIEW.contains(&g))
                    .and_then(|p| p.aggregate_review(g, conditions));
                // GENEINFO can name genes that only overlap the one the variant
                // changes (FBXO11 variants also carry MSH6). That reason comes
                // before the condition's: the hit is not this gene's.
                let mut elsewhere = false;
                let review = match row.verdict(g, |c| phenotype.is_some_and(|p| p.matches(c))) {
                    Verdict::Held(note) => {
                        elsewhere = true;
                        f.insert("gene_elsewhere".into(), Value::Bool(true));
                        Some(note)
                    }
                    Verdict::Counts(note) => {
                        if let Some(note) = note {
                            f.insert("gene_note".into(), Value::Str(note));
                        }
                        review
                    }
                };
                if let Some(reason) = &review {
                    f.insert("rule_condition".into(), Value::Str(reason.clone()));
                }
                clinvar.push(Cand {
                    kind: Kind::ClinVar,
                    gene: g.to_owned(),
                    fields: f,
                    key: Some(row.key()),
                    gq: row.gq,
                    dp: row.dp,
                    ad,
                    floor: *floor,
                    flagged: row.call_doubt.is_some(),
                    gt: gt.clone(),
                    disease: phenotype.map_or_else(Disease::default, |p| {
                        let mut disease = Disease::of(g, conditions, |c| p.matches(c));
                        // Whichever ACMG name ClinVar used, the disease is
                        // one: the allele also carries the ACMG name, as
                        // one the loss-of-function rule below clears does,
                        // so a trans pair of the two shares it.
                        if conditions.iter().any(|c| p.matches(c)) {
                            disease.name_also(g, &p.name);
                        }
                        // The rules below that clear a mismatch are for
                        // variants of this gene.
                        disease.mismatch &= !elsewhere;
                        disease
                    }),
                    recessive_condition: phenotype
                        .is_some_and(|p| recessive_condition(g, p, conditions)),
                    dominant_missense_condition: dominant_missense_condition(g, conditions),
                    apart: review.or_else(|| row.evidence()),
                });
            }
        }
    }
    let mut high: Vec<Cand> = Vec::new();
    if let Some(c) = i.clinical {
        let c = match c {
            Ok(c) => c,
            Err(e) => return Ok(Err(e.clone())),
        };
        let mut recs: Vec<(&Key, &HighRecord)> =
            c.high.as_ref().map_err(Clone::clone)?.iter().collect();
        recs.sort_by(|a, b| a.0.cmp(b.0));
        for ((ch, pos, r, a), x) in recs {
            if x.frequency == "common" {
                continue;
            }
            let mut genes: Vec<(&String, &String)> = x.genes.iter().collect();
            genes.sort();
            for (g, cons) in genes {
                if !rules.contains_key(g) {
                    continue;
                }
                let mut f = IndexMap::new();
                f.insert("gene".into(), Value::Str(g.clone()));
                f.insert("variant".into(), Value::Str(format!("{ch}:{pos} {r}>{a}")));
                f.insert("consequence".into(), Value::Str(cons.clone()));
                for (k, v) in origin_fields(g, x.ad.as_deref()) {
                    f.insert(k.into(), v);
                }
                let class = x.transcript.get(g).copied().unwrap_or("ANY");
                f.insert("transcript".into(), Value::Str(class.into()));
                if let Some(id) = x.transcript_id.get(g) {
                    f.insert("transcript_id".into(), Value::Str(id.clone()));
                }
                f.insert("frequency".into(), Value::Str(x.frequency.into()));
                f.insert(
                    "frequency_unknown".into(),
                    Value::Bool(x.frequency != "rare"),
                );
                f.insert("weak_call".into(), Value::Bool(x.weak));
                // A stop-gain or frameshift in the last exon can escape
                // nonsense-mediated decay. The exon number cannot see the
                // last 50 bases of the exon before it.
                if x.last_exon.contains(g)
                    && cons
                        .split(',')
                        .any(|c| matches!(c, "stop_gained" | "frameshift_variant"))
                {
                    f.insert("last_exon".into(), Value::Bool(true));
                }
                let key = (ch.clone(), *pos, r.clone(), a.clone());
                let unverified = x
                    .call_evidence()
                    .map(|reason| {
                        if reason == og_clinvar::ARRAY_REVIEW {
                            cdna.get(&key).map_or_else(
                                || reason.to_owned(),
                                |flag| super::clinvar::with_cdna_reason(reason, flag),
                            )
                        } else {
                            unverified
                                .get(&key)
                                .cloned()
                                .unwrap_or_else(|| reason.to_owned())
                        }
                    })
                    .or_else(|| cdna.get(&key).cloned());
                if let Some(reason) = &unverified {
                    f.insert("call_evidence".into(), Value::Str(reason.clone()));
                }
                Hit::put_cdna_state(states.get(&key), &mut f);
                if x.partial_genotype() {
                    f.insert("partial_genotype".into(), Value::Bool(true));
                }
                if x.unverified() {
                    f.insert("call_unverified".into(), Value::Bool(true));
                }
                f.insert(
                    "call_note".into(),
                    if x.why.is_empty() {
                        Value::Null
                    } else {
                        Value::Str(x.why.join("; "))
                    },
                );
                f.insert("gq".into(), opt_int(x.gq));
                f.insert("dp".into(), opt_int(x.dp));
                f.insert("ad".into(), opt_s(x.ad.as_deref()));
                high.push(Cand {
                    kind: Kind::High,
                    gene: g.clone(),
                    fields: f,
                    key: Some(key),
                    gq: x.gq,
                    dp: x.dp,
                    ad: x.ad.clone(),
                    floor: Floor::default(),
                    flagged: x.weak,
                    gt: x.genotype.clone(),
                    disease: Disease::default(),
                    recessive_condition: false,
                    dominant_missense_condition: false,
                    apart: unverified,
                });
            }
        }
    }
    // Each gene's mechanism and footnote: a HIGH-impact call in a gene where
    // loss of function is not the disease mechanism, or a TTN variant that
    // is no truncating one in the exons with high PSI, is listed apart and
    // counts nothing. A ClinVar hit reads its consequence from its record
    // in the clinical VCF.
    let clinical_vcf = match i.clinical {
        Some(Ok(c)) if c.high.is_ok() => Some(c),
        _ => None,
    };
    let clinical_high = clinical_vcf.and_then(|c| c.high.as_ref().ok());
    // ACMG lists a gene for its disease, and ClinVar's CLNDN is every
    // condition any submitter named, not the one the class rests on. In a
    // gene where loss of function causes that disease (lof yes), a P/LP
    // variant that truncates the protein in the clinical VCF counts for it
    // whatever other condition ClinVar names: an LMNA stop-gain named for
    // Charcot-Marie-Tooth type 2, a BRCA2 frameshift named for Fanconi
    // anemia D1. A variant that does not truncate, or whose consequence is
    // not known here, keeps the condition check.
    for x in clinvar
        .iter_mut()
        .filter(|x| x.disease.mismatch && rules[&x.gene].lof == Lof::Yes)
    {
        let truncates = x
            .key
            .as_ref()
            .and_then(|k| clinical_high.and_then(|h| h.get(k)))
            .and_then(|r| r.genes.get(&x.gene))
            .is_some_and(|c| truncating(c));
        if !truncates {
            continue;
        }
        x.disease
            .clear_mismatch(&x.gene, pheno.get(&x.gene).map(|p| p.name.as_str()));
        x.fields
            .insert("condition_not_acmg".into(), Value::Bool(false));
        let named = match x.fields.get("clinvar_condition") {
            Some(Value::Str(name)) => name.clone(),
            _ => "another condition".into(),
        };
        let listed = match x.fields.get("acmg_phenotype") {
            Some(Value::Str(name)) => name.clone(),
            _ => "the disease ACMG lists it for".into(),
        };
        x.fields.insert(
            "mechanism_note".into(),
            Value::Str(format!(
                "ClinVar names {named}. Loss of function causes {listed} in {gene}, so a \
                 truncating variant of {gene} counts for {listed}",
                gene = x.gene
            )),
        );
    }
    // DES: ClinVar names most dominant DES variants for desmin-related
    // myofibrillar myopathy, whose carriers have the cardiomyopathy ACMG
    // lists DES for. A variant the clinical VCF gives as missense or in-frame
    // counts for it. A truncating one stays apart (DES
    // null alleles cause a recessive myopathy), and so do one whose
    // consequence is not known here, one that is neither missense nor
    // in-frame, and a missense one that truncates or
    // removes another transcript (no transcript speaks for the others);
    // each says why.
    for x in clinvar
        .iter_mut()
        .filter(|x| x.disease.mismatch && x.dominant_missense_condition)
    {
        let Some(k) = &x.key else { continue };
        let consequence = clinical_vcf
            .and_then(|c| c.held.get(k))
            .and_then(|g| g.get(&x.gene))
            .filter(|c| !c.is_empty());
        let truncates = clinical_high
            .and_then(|h| h.get(k))
            .and_then(|r| r.genes.get(&x.gene))
            .is_some_and(|c| truncating(c))
            || consequence.is_some_and(|c| truncating(c));
        let named = match x.fields.get("clinvar_condition") {
            Some(Value::Str(name)) => name.clone(),
            _ => "another condition".into(),
        };
        let listed = match x.fields.get("acmg_phenotype") {
            Some(Value::Str(name)) => name.clone(),
            _ => "the disease ACMG lists it for".into(),
        };
        let gene = &x.gene;
        let missense = consequence.is_some_and(|c| {
            c.split([',', '&']).any(|term| {
                matches!(
                    term,
                    "missense_variant" | "inframe_insertion" | "inframe_deletion"
                )
            })
        });
        let note = if truncates {
            format!(
                "ClinVar names {named}. A truncating {gene} variant causes the recessive \
                 myopathy, not {listed}, so it is not counted for {listed}"
            )
        } else if missense && consequence.is_some_and(|c| null_on_a_transcript(c)) {
            format!(
                "ClinVar names {named}. A missense or in-frame {gene} variant that causes \
                 it also causes {listed}, a null one does not; this variant is missense or \
                 in-frame on one transcript and removes another, so check it"
            )
        } else if missense {
            x.disease
                .clear_mismatch(&x.gene, pheno.get(&x.gene).map(|p| p.name.as_str()));
            x.fields
                .insert("condition_not_acmg".into(), Value::Bool(false));
            format!(
                "ClinVar names {named}. A dominant missense or in-frame {gene} variant \
                 that causes it also causes {listed} and conduction disease, so this \
                 variant counts for {listed}"
            )
        } else {
            let gives = match consequence {
                Some(c) => format!(
                    "the clinical VCF gives this variant as {}, which is neither, so check it",
                    c.replace(['&', ','], ", ")
                ),
                None => "the clinical VCF does not give this variant's consequence, so check it"
                    .to_owned(),
            };
            format!(
                "ClinVar names {named}. A missense or in-frame {gene} variant that causes \
                 it also causes {listed}, a truncating one does not; {gives}"
            )
        };
        x.fields.insert("mechanism_note".into(), Value::Str(note));
    }
    // A held call still gets its gene rule's review condition.
    for x in clinvar
        .iter_mut()
        .chain(high.iter_mut())
        .filter(|x| x.apart.is_none() || x.held_only())
    {
        let Some(k) = &x.key else { continue };
        let is_high = x.kind == Kind::High;
        let consequence = if is_high {
            match x.fields.get("consequence") {
                Some(Value::Str(s)) => Some(s.clone()),
                _ => None,
            }
        } else {
            // The HIGH consequence first, else the terms of every
            // transcript when none of them changes an amino acid, plus any
            // splice-region and coding terms for TTN splice review.
            let base = clinical_high
                .and_then(|h| h.get(k))
                .and_then(|r| r.genes.get(&x.gene))
                .or_else(|| {
                    clinical_vcf
                        .and_then(|c| c.held.get(k))
                        .and_then(|g| g.get(&x.gene))
                        .filter(|c| keeps_protein(c))
                })
                .cloned();
            let splice = clinical_vcf
                .and_then(|c| c.splice.get(k))
                .and_then(|v| v.iter().find(|(g, _)| *g == x.gene))
                .map(|(_, t)| t.clone());
            match (base, splice) {
                (Some(b), Some(s)) => Some(format!("{b},{s}")),
                (b, s) => b.or(s),
            }
        };
        let held = if is_high {
            Some(true)
        } else {
            clinical_vcf.map(|c| c.held.contains_key(k))
        };
        match gate(
            &x.gene,
            &rules[&x.gene],
            k,
            is_high,
            consequence.as_deref(),
            held,
        ) {
            Err(why) => x.apart = Some(why),
            Ok(Some(condition)) => {
                x.fields
                    .insert("rule_condition".into(), Value::Str(condition.clone()));
                x.apart = Some(condition);
            }
            Ok(None) => {}
        }
    }
    for x in clinvar.iter_mut().chain(high.iter_mut()) {
        if let Some(s) = x.key.as_ref().and_then(|k| rules[&x.gene].severity.get(k))
            && let Some(kind @ ("hypomorph" | "pseudodeficiency")) = s.kind.as_deref()
        {
            x.fields
                .insert("severity".into(), Value::Str(kind.to_owned()));
            x.apart = Some(format!("{}: {kind} allele", s.name));
        }
    }
    let (mut svs, sv_checked, sv_note) = sf_structural(i.deletions, &rules);
    // The disease ACMG lists each gene for, on every row: the cards name it
    // in a finding's first sentence, whatever the row's source.
    for x in clinvar
        .iter_mut()
        .chain(high.iter_mut())
        .chain(svs.iter_mut())
    {
        if let Some(p) = pheno.get(&x.gene) {
            x.fields
                .entry("acmg_phenotype".into())
                .or_insert_with(|| Value::Str(p.name.clone()));
        }
    }
    // Each gene's candidate alleles with an alternate copy called, so a
    // lone predicted loss-of-function call can be told from one of two. A
    // variant that lies in another gene is no second one of this gene.
    let mut alleles = HashMap::<String, Vec<Key>>::new();
    for x in clinvar.iter().chain(&high) {
        if phase::has_alt(&x.gt)
            && !x.fields.contains_key("gene_elsewhere")
            && let Some(k) = &x.key
        {
            alleles.entry(x.gene.clone()).or_default().push(k.clone());
        }
    }

    let (evidence, _, _) = locus_records(i.deletions);
    let combined = i
        .hits
        .and_then(|h| h.as_ref().ok())
        .map_or_else(phase::CombinedAlleles::default, |(_, hits)| {
            phase::CombinedAlleles::from_hits(hits)
        });
    let mut by_gene = IndexMap::<(&str, bool), Vec<usize>>::new();
    let mut held_alternates = HashMap::<&str, Vec<&Key>>::new();
    for (i, x) in clinvar.iter().enumerate() {
        by_gene
            .entry((&x.gene, x.recessive_condition))
            .or_default()
            .push(i);
        if x.held_only()
            && !x.disease.mismatch
            && phase::has_alt(&x.gt)
            && let Some(key) = &x.key
            && !rules[&x.gene].severity.contains_key(key)
        {
            held_alternates.entry(&x.gene).or_default().push(key);
        }
    }
    let mut rows = Vec::new();
    for ((gene, recessive), indexes) in by_gene {
        let rule = &rules[gene];
        let mode = match (rule.report_if.as_str(), recessive) {
            ("hom_variant", _) => PhaseRule::SpecificHomozygous,
            ("biallelic", _) | (_, true) => PhaseRule::Recessive,
            ("hemizygous", _) => PhaseRule::Hemizygous,
            _ => PhaseRule::Single,
        };
        let calls: Vec<_> = indexes
            .iter()
            .map(|&i| {
                let x = &clinvar[i];
                let key = x.key.as_ref().expect("small candidate");
                Call {
                    key,
                    gt: &x.gt,
                    quality: Quality {
                        gq: x.gq,
                        dp: x.dp,
                        ad: x.ad.as_deref(),
                        floor: x.floor,
                        flagged: x.flagged,
                    },
                    disease: &x.disease,
                    excluded: x.apart.is_some() || rule.severity.contains_key(key),
                    specific: rule.variants.contains_key(key),
                    predicted: false,
                }
            })
            .collect();
        let mut result = phase::evaluate(gene, &calls, &evidence, context, mode, &combined);
        if mode == PhaseRule::Recessive
            && let Some(held) = held_alternates.get(gene)
        {
            for (call, row) in calls.iter().zip(&mut result.rows) {
                if !call.excluded
                    && !call.disease.mismatch
                    && row.genotype == Genotype::Het
                    && !matches!(row.decision, Some(Decision::Definitive(_)))
                    && held.iter().any(|key| {
                        !same_allele(key, call.key) && !combined.shares_call_sequence(key, call.key)
                    })
                {
                    row.decision = Some(Decision::Unclear);
                    row.report = false;
                }
            }
        }
        // A heterozygous call outside the PARs of a sample with one
        // measured X copy cannot be a germline het, as on the carrier card:
        // its genotype is unknown and the result unclear.
        for (call, row) in calls.iter().zip(&mut result.rows) {
            if row.genotype == Genotype::Het && context.verified_one_copy_x_het(call.key) {
                row.genotype = Genotype::Unknown;
                row.decision = Some(Decision::Unclear);
            }
        }
        rows.extend(indexes.into_iter().zip(result.rows));
    }
    rows.sort_by_key(|(i, _)| *i);
    let mut clinvar_rows = Vec::new();
    let mut high_rows = Vec::new();
    let mut sv_rows = Vec::new();
    let mut not_reported = Vec::new();
    for (x, (_, row)) in clinvar.into_iter().zip(rows) {
        let rule = &rules[&x.gene];
        let held_only = x.held_only();
        let mut f = x.fields;
        f.insert("genotype".into(), Value::Str(row.genotype.word().into()));
        if !f.contains_key("rule_condition")
            && !f.contains_key("call_evidence")
            && !f.contains_key("severity")
        {
            row.record(&mut f);
        }
        let rule_text = if x.recessive_condition {
            "P and LP (2 variants)"
        } else {
            &rule.table_text
        };
        if row.report {
            f.insert("rule".into(), Value::Str(rule_text.to_owned()));
            f.insert("rule_note".into(), opt_s(rule.note.as_deref()));
            f.insert("severity".into(), Value::Null);
            clinvar_rows.push(Value::Object(f));
        } else {
            // A condition mismatch names the row before a held call does; a
            // rule condition, a gate or a severity reason still comes first.
            let mismatch = f.get("condition_not_acmg") == Some(&Value::Bool(true));
            let apart = x.apart.filter(|_| !(held_only && mismatch));
            let reason = apart.unwrap_or_else(|| {
                if f.get("condition_not_acmg") == Some(&Value::Bool(true)) {
                    let condition = match f.get("clinvar_condition") {
                        Some(Value::Str(name)) => name.as_str(),
                        _ => "unspecified",
                    };
                    format!("ClinVar lists {condition}. Check whether the variant is P/LP for the ACMG-listed condition.")
                } else if row.genotype == Genotype::Reference {
                    format!("no alt copy called (GT {})", x.gt)
                } else {
                    row.decision.as_ref().map_or_else(
                        || format!("{} is reported for {rule_text}", x.gene),
                        |decision| decision.message().to_owned(),
                    )
                }
            });
            f.insert("source".into(), Value::Str(x.kind.source().into()));
            f.insert("reason".into(), Value::Str(reason));
            not_reported.push(Value::Object(f));
        }
    }
    // Keep predictions in the review list without using them as evidence
    // of a pathogenic allele, including in the tentative recessive pairs.
    for x in high {
        let mut f = x.fields;
        f.insert(
            "genotype".into(),
            Value::Str(
                String::from_utf8_lossy(&og_clinvar::zygosity(x.gt.as_bytes())).into_owned(),
            ),
        );
        let excluded = x
            .apart
            .or_else(|| {
                (!phase::has_alt(&x.gt)).then(|| format!("no alt copy called (GT {})", x.gt))
            })
            .or_else(|| {
                let key = x.key.as_ref()?;
                let others = alleles
                    .get(&x.gene)
                    .is_some_and(|ks| ks.iter().any(|k| !same_allele(k, key)));
                // A deletion step 5 was not checked for may be the other
                // copy: only a checked negative lists the call apart.
                let deletion = svs.iter().any(|sv| sv.gene == x.gene)
                    || called_deletion(i.deletions, &x.gene) != Some(false);
                let why = high_out_of_scope(
                    &x.gene,
                    &rules[&x.gene],
                    key,
                    &x.gt,
                    others || deletion,
                    context,
                )?;
                // The gene rule's reason names the row wherever it is shown,
                // as a structural variant's does.
                f.insert("rule_condition".into(), Value::Str(why.clone()));
                Some(why)
            });
        if let Some(why) = excluded {
            f.insert("source".into(), Value::Str(Kind::High.source().into()));
            f.insert("reason".into(), Value::Str(why));
            not_reported.push(Value::Object(f));
            continue;
        }
        if rules[&x.gene].lof == Lof::Mark {
            f.insert("mechanism_note".into(), Value::Str(format!(
                "{}: disease is usually caused by missense variants, so loss of function is a less certain cause; confirm with clinical testing",
                x.gene
            )));
        }
        high_rows.push(Value::Object(f));
    }
    for x in svs {
        let rule = &rules[&x.gene];
        let mut f = x.fields;
        if let Some(reason) = x.apart {
            f.insert("source".into(), Value::Str(Kind::Sv.source().into()));
            f.insert("reason".into(), Value::Str(reason.clone()));
            f.insert("rule_condition".into(), Value::Str(reason));
            not_reported.push(Value::Object(f));
            continue;
        }
        f.insert("rule".into(), Value::Str(rule.table_text.clone()));
        f.insert("rule_note".into(), opt_s(rule.note.as_deref()));
        f.insert("severity".into(), Value::Null);
        sv_rows.push(Value::Object(f));
    }
    let flag =
        |x: &Value, k: &str| matches!(x, Value::Object(m) if m.get(k) == Some(&Value::Bool(true)));
    let sure = high_rows
        .iter()
        .filter(|x| {
            !(flag(x, "weak_call")
                || flag(x, "frequency_unknown")
                || flag(x, "call_unverified")
                || flag(x, "partial_genotype"))
        })
        .count();
    let unverified = not_reported
        .iter()
        .filter(|x| flag(x, "call_unverified"))
        .count();
    let weak = high_rows.iter().filter(|x| flag(x, "weak_call")).count();
    let unknown = high_rows
        .iter()
        .filter(|x| flag(x, "frequency_unknown"))
        .count();
    // A HIGH-impact call with nothing to judge it by is counted apart, and
    // only a run that has one gets the count.
    let mut tail = vec![("high_impact_frequency_unknown", Value::Int(unknown as i128))];
    if unverified > 0 {
        tail.push(("high_impact_unverified", Value::Int(unverified as i128)));
    }
    let partial = high_rows
        .iter()
        .filter(|x| flag(x, "partial_genotype"))
        .count();
    if partial > 0 {
        tail.push(("high_impact_partial", Value::Int(partial as i128)));
    }
    Ok(Ok(obj([
        ("version", Value::Str(ACMG_SF_VERSION.into())),
        ("genes_on_list", Value::Int(rules.len() as i128)),
        ("rules", Value::Str("assets/acmg_sf.tsv".into())),
        ("clinvar_hits", Value::Array(clinvar_rows)),
        ("clinvar_checked", Value::Bool(i.hits.is_some())),
        ("high_impact", Value::Array(high_rows)),
        ("high_impact_checked", Value::Bool(i.clinical.is_some())),
        ("high_impact_rare", Value::Int(sure as i128)),
        ("high_impact_weak", Value::Int(weak as i128)),
    ]
    .into_iter()
    .chain(tail)
    .chain([
        ("structural", Value::Array(sv_rows)),
        ("structural_checked", Value::Bool(sv_checked)),
        ("structural_note", opt_s(sv_note.as_deref())),
        ("not_reported", Value::Array(not_reported)),
        ("two_hit_note", Value::Null),
    ]))))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    const SF_CASE_ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

    /// A supported P/LP call with only the supplied ClinVar condition.
    /// The collector receives a verified normalized allele.
    fn sf_case(
        assets: &str,
        gene: &str,
        condition: &str,
        id: Option<&str>,
        homozygous: bool,
        gt_override: Option<&str>,
    ) -> Value {
        let consequence = matches!(gene, "TTN" | "LMNA").then_some("stop_gained");
        sf_case_with_consequence(
            assets,
            gene,
            condition,
            id,
            homozygous,
            gt_override,
            consequence,
        )
    }

    /// [`sf_case`] with the clinical VCF holding the variant with
    /// `consequence` (a HIGH-impact record when it truncates), or with no
    /// clinical VCF for `None`.
    fn sf_case_with_consequence(
        assets: &str,
        gene: &str,
        condition: &str,
        id: Option<&str>,
        homozygous: bool,
        gt_override: Option<&str>,
        consequence: Option<&str>,
    ) -> Value {
        let rules = acmg_sf_rules(assets).unwrap();
        let rule = &rules[gene];
        let (gt, ad, copies) = if homozygous
            || matches!(
                rule.report_if.as_str(),
                "biallelic" | "hom_variant" | "hemizygous"
            ) {
            ("1/1", "0,35", 2)
        } else {
            ("0/1", "17,18", 1)
        };
        let gt = gt_override.unwrap_or(gt);
        let key = match gene {
            "HFE" => rule
                .variants
                .first()
                .expect("specific HFE allele")
                .0
                .clone(),
            "TTN" => {
                let Limit::TruncatingIn { regions, .. } = &rule.limit else {
                    panic!("TTN truncating region missing");
                };
                let (chrom, start, _) = &regions[0];
                (chrom.clone(), start + 10, "C".into(), "T".into())
            }
            "GLA" | "OTC" | "ABCD1" => ("chrX".into(), 20_000_000, "C".into(), "T".into()),
            _ => ("chr1".into(), 1_000_000, "C".into(), "T".into()),
        };
        let (chrom, pos, reference, alt) = &key;
        let name = condition.replace(' ', "_");
        let mut info = format!(
            "GENEINFO={gene}:1;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN={name}"
        );
        if let Some(id) = id {
            info.push_str(";CLNDISDB=");
            info.push_str(id);
        }
        let hits: Result<HitRecords, String> = Ok((
            Floor::default(),
            vec![vec![
                chrom.clone(),
                pos.to_string(),
                ".".into(),
                reference.clone(),
                alt.clone(),
                ".".into(),
                "PASS".into(),
                info,
                "GT:GQ:DP:AD".into(),
                format!("{gt}:60:35:{ad}"),
            ]],
        ));
        let clinical = consequence.map(|consequence| {
            let mut record = rec(gt, Some(60), Some(35), Some(ad));
            record.genes.insert(gene.into(), consequence.into());
            let high = if truncating(consequence) {
                IndexMap::from([(key.clone(), record)])
            } else {
                IndexMap::new()
            };
            Ok(ClinicalVcf {
                records: 1,
                high: Ok(high),
                held: HashMap::from([(
                    key.clone(),
                    IndexMap::from([(gene.into(), consequence.into())]),
                )]),
                splice: HashMap::new(),
            })
        });
        let mut context = Context::production(assets);
        context.copies = (Some(2.0), Some(0.0));
        let normalized = (
            chrom.strip_prefix("chr").unwrap_or(chrom).to_owned(),
            *pos,
            reference.clone(),
            alt.clone(),
        );
        context.source = phase::SourceSites::Verified([(normalized, copies)].into_iter().collect());
        acmg_sf_with_context(
            &Inputs {
                assets,
                hits: Some(&hits),
                clinical: clinical.as_ref(),
                deletions: &DeletionInputs {
                    annotsv: Ok(None),
                    annotsv_unclassified: None,
                    annotsv_doubt: None,
                    step35: Ok(None),
                },
            },
            &context,
        )
        .unwrap()
    }

    fn qualifying_sf_row(gene: &str, condition: &str, id: Option<&str>) -> Value {
        reported_sf_row(gene, condition, id, false)
    }

    fn reported_sf_row(gene: &str, condition: &str, id: Option<&str>, homozygous: bool) -> Value {
        reported_sf_row_with_gt(gene, condition, id, homozygous, None)
    }

    fn reported_sf_row_with_gt(
        gene: &str,
        condition: &str,
        id: Option<&str>,
        homozygous: bool,
        gt_override: Option<&str>,
    ) -> Value {
        let summary = sf_case(SF_CASE_ASSETS, gene, condition, id, homozygous, gt_override);
        let Value::Object(fields) = &summary else {
            panic!("{gene}: {summary:?}");
        };
        let Some(Value::Array(reported)) = fields.get("clinvar_hits") else {
            panic!("{gene}: {summary:?}");
        };
        assert_eq!(
            reported.len(),
            1,
            "{gene}, {condition}, {id:?}: {summary:?}"
        );
        let Value::Object(row) = &reported[0] else {
            panic!("{gene}: {reported:?}");
        };
        assert_eq!(row.get("gene"), Some(&Value::Str(gene.into())));
        assert_ne!(row.get("condition_not_acmg"), Some(&Value::Bool(true)));
        reported[0].clone()
    }

    /// The ClinVar row of `gene` in one of the tier's lists, if any.
    fn clinvar_row<'a>(summary: &'a Value, list: &str, gene: &str) -> Option<&'a Value> {
        let Value::Object(fields) = summary else {
            panic!("{summary:?}");
        };
        let Some(Value::Array(rows)) = fields.get(list) else {
            panic!("{list}: {summary:?}");
        };
        rows.iter().find(|row| {
            matches!(row, Value::Object(m)
                if m.get("gene") == Some(&Value::Str(gene.into()))
                    && m.get("source").is_none_or(|s| *s == Value::Str("ClinVar".into())))
        })
    }

    fn field<'a>(row: &'a Value, key: &str) -> Option<&'a Value> {
        let Value::Object(m) = row else {
            panic!("{row:?}");
        };
        m.get(key)
    }

    /// A truncating P/LP variant of a gene where loss of function causes the
    /// ACMG disease counts for it whatever other condition ClinVar names
    /// (ACMG SF v3.2 and v3.3 report every P/LP variant of these genes).
    #[test]
    fn a_truncating_variant_counts_whatever_condition_clinvar_names() {
        for (gene, condition, id, consequence) in [
            (
                "LMNA",
                "Charcot-Marie-Tooth disease type 2B1",
                Some("OMIM:605588"),
                "stop_gained",
            ),
            (
                "LMNA",
                "Cardiovascular phenotype|Charcot-Marie-Tooth disease, type II",
                None,
                "stop_gained",
            ),
            (
                "BRCA1",
                "Fanconi anemia, complementation group S",
                Some("MONDO:MONDO:0054748,OMIM:617883"),
                "frameshift_variant",
            ),
            (
                "BRCA2",
                "Fanconi anemia complementation group D1",
                Some("OMIM:605724"),
                "frameshift_variant",
            ),
            (
                "PALB2",
                "Fanconi anemia complementation group N",
                Some("OMIM:610832"),
                "splice_donor_variant",
            ),
            ("PALB2", "Gastric cancer", None, "stop_gained"),
        ] {
            let summary = sf_case_with_consequence(
                SF_CASE_ASSETS,
                gene,
                condition,
                id,
                false,
                None,
                Some(consequence),
            );
            let row = clinvar_row(&summary, "clinvar_hits", gene)
                .unwrap_or_else(|| panic!("{gene} {condition} not counted: {summary:?}"));
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(false)),
                "{row:?}"
            );
            // One allele is enough: the Fanconi anemia label is the
            // recessive disease of the same gene, not a two-allele rule.
            let rule = if gene == "LMNA" {
                "All P and LP (See text)"
            } else {
                "All P and LP"
            };
            assert_eq!(
                field(row, "rule"),
                Some(&Value::Str(rule.into())),
                "{row:?}"
            );
            let Some(Value::Str(note)) = field(row, "mechanism_note") else {
                panic!("{row:?}");
            };
            assert!(note.contains("ClinVar names"), "{note}");
            assert!(
                note.contains(&format!("truncating variant of {gene}")),
                "{note}"
            );
            assert!(clinvar_row(&summary, "not_reported", gene).is_none());
        }
    }

    /// The condition check still holds where the variant does not truncate,
    /// where its consequence is not known (no clinical VCF), and where loss
    /// of function is not how the gene causes the ACMG disease.
    #[test]
    fn the_condition_check_still_holds_for_other_variants() {
        for (gene, condition, id, consequence) in [
            (
                "LMNA",
                "Charcot-Marie-Tooth disease type 2B1",
                Some("OMIM:605588"),
                Some("missense_variant"),
            ),
            (
                "BRCA2",
                "Fanconi anemia complementation group D1",
                Some("OMIM:605724"),
                Some("missense_variant"),
            ),
            (
                "BRCA2",
                "Fanconi anemia complementation group D1",
                Some("OMIM:605724"),
                None,
            ),
            (
                "RET",
                "Hirschsprung disease, susceptibility to, 1",
                Some("OMIM:142623"),
                Some("stop_gained"),
            ),
        ] {
            let summary = sf_case_with_consequence(
                SF_CASE_ASSETS,
                gene,
                condition,
                id,
                false,
                None,
                consequence,
            );
            assert!(
                clinvar_row(&summary, "clinvar_hits", gene).is_none(),
                "{gene} {condition} {consequence:?} counted: {summary:?}"
            );
            let row = clinvar_row(&summary, "not_reported", gene)
                .unwrap_or_else(|| panic!("{gene}: {summary:?}"));
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(true)),
                "{row:?}"
            );
            assert!(field(row, "mechanism_note").is_none(), "{row:?}");
        }
    }

    /// DES variants ClinVar names only for desmin-related myofibrillar
    /// myopathy (MFM1): a missense or in-frame one counts for the
    /// cardiomyopathy ACMG lists DES for; a truncating one, or one whose
    /// consequence the clinical VCF does not give, stays apart with a note.
    #[test]
    fn a_des_missense_named_for_myofibrillar_myopathy_counts() {
        for (condition, id, consequence) in [
            (
                "Myofibrillar myopathy 1",
                Some("OMIM:601419"),
                "missense_variant",
            ),
            (
                "Desmin-related myofibrillar myopathy",
                Some("MONDO:MONDO:0011076,OMIM:601419"),
                "missense_variant",
            ),
            ("Myofibrillar myopathy 1", None, "inframe_deletion"),
        ] {
            let summary = sf_case_with_consequence(
                SF_CASE_ASSETS,
                "DES",
                condition,
                id,
                false,
                None,
                Some(consequence),
            );
            let row = clinvar_row(&summary, "clinvar_hits", "DES")
                .unwrap_or_else(|| panic!("{condition} {consequence} not counted: {summary:?}"));
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(false)),
                "{row:?}"
            );
            let Some(Value::Str(note)) = field(row, "mechanism_note") else {
                panic!("{row:?}");
            };
            assert!(note.contains("counts for dilated cardiomyopathy"), "{note}");
        }
        for (consequence, says) in [
            (Some("stop_gained"), "recessive myopathy"),
            (Some("frameshift_variant"), "recessive myopathy"),
            (
                Some("transcript_ablation"),
                "the clinical VCF gives this variant as transcript_ablation, which is neither, \
                 so check it",
            ),
            (
                None,
                "the clinical VCF does not give this variant's consequence, so check it",
            ),
        ] {
            let summary = sf_case_with_consequence(
                SF_CASE_ASSETS,
                "DES",
                "Myofibrillar myopathy 1",
                Some("OMIM:601419"),
                false,
                None,
                consequence,
            );
            assert!(
                clinvar_row(&summary, "clinvar_hits", "DES").is_none(),
                "{consequence:?} counted: {summary:?}"
            );
            let row = clinvar_row(&summary, "not_reported", "DES")
                .unwrap_or_else(|| panic!("{consequence:?}: {summary:?}"));
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(true)),
                "{row:?}"
            );
            let Some(Value::Str(note)) = field(row, "mechanism_note") else {
                panic!("{row:?}");
            };
            assert!(note.contains(says), "{note}");
        }
        // A DES variant named for the cardiomyopathy counts as before.
        let summary = sf_case_with_consequence(
            SF_CASE_ASSETS,
            "DES",
            "Dilated cardiomyopathy 1I",
            Some("OMIM:604765"),
            false,
            None,
            Some("missense_variant"),
        );
        let row =
            clinvar_row(&summary, "clinvar_hits", "DES").unwrap_or_else(|| panic!("{summary:?}"));
        assert!(field(row, "mechanism_note").is_none(), "{row:?}");
        // Another gene's myofibrillar myopathy is not this rule.
        assert!(!dominant_missense_condition(
            "FLNC",
            &[Condition {
                name: "Myofibrillar myopathy 1".into(),
                ids: vec!["OMIM:601419".into()],
            }]
        ));
    }

    #[test]
    fn a_des_mfm1_record_without_des_consequence_stays_in_review() {
        let key: Key = ("chr2".into(), 219_418_500, "C".into(), "T".into());
        let hits: Result<HitRecords, String> = Ok((
            Floor::default(),
            vec![vec![
                key.0.clone(),
                key.1.to_string(),
                ".".into(),
                key.2.clone(),
                key.3.clone(),
                ".".into(),
                "PASS".into(),
                "GENEINFO=DES:1674;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN=Myofibrillar_myopathy_1;CLNDISDB=OMIM:601419".into(),
                "GT:GQ:DP:AD".into(),
                "0/1:60:35:17,18".into(),
            ]],
        ));
        let mut context = Context::production(SF_CASE_ASSETS);
        context.copies = (Some(2.0), Some(0.0));
        context.source = phase::SourceSites::Verified(
            [(("2".into(), key.1, key.2.clone(), key.3.clone()), 1)]
                .into_iter()
                .collect(),
        );
        for (label, genes) in [
            ("empty CSQ map", IndexMap::new()),
            (
                "other gene CSQ only",
                IndexMap::from([("SPEG".into(), "missense_variant".into())]),
            ),
        ] {
            let clinical = Ok(ClinicalVcf {
                records: 1,
                high: Ok(IndexMap::new()),
                held: HashMap::from([(key.clone(), genes)]),
                splice: HashMap::new(),
            });
            let summary = acmg_sf_with_context(
                &Inputs {
                    assets: SF_CASE_ASSETS,
                    hits: Some(&hits),
                    clinical: Some(&clinical),
                    deletions: &DeletionInputs {
                        annotsv: Ok(None),
                        step35: Ok(None),
                        annotsv_unclassified: None,
                        annotsv_doubt: None,
                    },
                },
                &context,
            )
            .unwrap();
            assert!(
                clinvar_row(&summary, "clinvar_hits", "DES").is_none(),
                "{label} counted: {summary:?}"
            );
            let row = clinvar_row(&summary, "not_reported", "DES")
                .unwrap_or_else(|| panic!("{label}: {summary:?}"));
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(true)),
                "{label}: {row:?}"
            );
            let Some(Value::Str(note)) = field(row, "mechanism_note") else {
                panic!("{label}: {row:?}");
            };
            assert!(note.contains("check it"), "{label}: {note}");
        }
    }

    /// The clinical VCF's consequences cover every transcript: a DES MFM1
    /// hit that is missense on one transcript and removes another stays in
    /// review, while the same record missense on both counts.
    #[test]
    fn a_des_mfm1_hit_missense_on_one_transcript_and_ablated_on_another_stays_in_review() {
        let key: Key = ("chr2".into(), 219_418_500, "C".into(), "T".into());
        let hits: Result<HitRecords, String> = Ok((
            Floor::default(),
            vec![vec![
                key.0.clone(),
                key.1.to_string(),
                ".".into(),
                key.2.clone(),
                key.3.clone(),
                ".".into(),
                "PASS".into(),
                "GENEINFO=DES:1674;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN=Myofibrillar_myopathy_1;CLNDISDB=OMIM:601419".into(),
                "GT:GQ:DP:AD".into(),
                "0/1:60:35:17,18".into(),
            ]],
        ));
        let mut context = Context::production(SF_CASE_ASSETS);
        context.copies = (Some(2.0), Some(0.0));
        context.source = phase::SourceSites::Verified(
            [(("2".into(), key.1, key.2.clone(), key.3.clone()), 1)]
                .into_iter()
                .collect(),
        );
        let dir = crate::testutil::Dir::new("des-mfm1-ablated-transcript");
        for (label, other, counted) in [
            (
                "ablated",
                "T|transcript_ablation|HIGH|DES|ENSG1|ENST1||",
                false,
            ),
            (
                "missense",
                "T|missense_variant|MODERATE|DES|ENSG1|ENST1||",
                true,
            ),
        ] {
            let vcf = dir.put(
                &format!("{label}.vcf"),
                format!(
                    "##fileformat=VCFv4.2\n\
                     ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|MANE_SELECT|CANONICAL\">\n\
                     #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
                     chr2\t219418500\t.\tC\tT\t50\tPASS\tCSQ={other},T|missense_variant|MODERATE|DES|ENSG1|ENST2|NM_1.1|YES\tGT:GQ:DP:AD\t0/1:60:35:17,18\n"
                ),
            );
            let clinical = ClinicalVcf::read(&vcf);
            let summary = acmg_sf_with_context(
                &Inputs {
                    assets: SF_CASE_ASSETS,
                    hits: Some(&hits),
                    clinical: Some(&clinical),
                    deletions: &DeletionInputs {
                        annotsv: Ok(None),
                        step35: Ok(None),
                        annotsv_unclassified: None,
                        annotsv_doubt: None,
                    },
                },
                &context,
            )
            .unwrap();
            assert_eq!(
                clinvar_row(&summary, "clinvar_hits", "DES").is_some(),
                counted,
                "{label}: {summary:?}"
            );
            if counted {
                continue;
            }
            let row = clinvar_row(&summary, "not_reported", "DES")
                .unwrap_or_else(|| panic!("{label}: {summary:?}"));
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(true)),
                "{label}: {row:?}"
            );
            let Some(Value::Str(note)) = field(row, "mechanism_note") else {
                panic!("{label}: {row:?}");
            };
            assert!(note.contains("removes another, so check it"), "{note}");
        }
    }

    /// Two truncating MUTYH hits in trans: named for another condition both,
    /// or one of them for an ACMG name of the disease (familial adenomatous
    /// polyposis 2), they share the disease and give the trans witness.
    #[test]
    fn trans_truncating_mutyh_hits_with_other_condition_get_trans_witness() {
        for second in ["Colorectal_cancer", "Familial_adenomatous_polyposis_2"] {
            trans_truncating_mutyh_pair(second, "PASS");
        }
    }

    #[test]
    fn a_filtered_call_cannot_complete_a_confirmed_trans_pair() {
        trans_truncating_mutyh_pair("Colorectal_cancer", "LowGQ");
    }

    fn trans_truncating_mutyh_pair(second: &str, second_filter: &str) {
        let dir = crate::testutil::Dir::new("mutyh-trans-lof");
        let phase = dir.put(
            "phase.tsv",
            format!(
                "{}\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tGENE\tCIS_READS\tTRANS_READS\tPHASE\nS\tchr1\t45331500\tC\tT\t45331600\tG\tA\tMUTYH\t0\t12\ttrans\n",
                og_bam::comphet::PROVENANCE_COLUMN,
            ),
        );
        let k1: Key = ("chr1".into(), 45_331_500, "C".into(), "T".into());
        let k2: Key = ("chr1".into(), 45_331_600, "G".into(), "A".into());
        let hits: Result<HitRecords, String> = Ok((
            Floor::default(),
            [(&k1, "Colorectal_cancer"), (&k2, second)]
                .map(|(k, named)| {
                    vec![
                        k.0.clone(),
                        k.1.to_string(),
                        ".".into(),
                        k.2.clone(),
                        k.3.clone(),
                        ".".into(),
                        "PASS".into(),
                        format!("GENEINFO=MUTYH:4595;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN={named}"),
                        "GT:GQ:DP:AD:FT".into(),
                        format!("0/1:60:35:17,18:{}", if k == &k2 { second_filter } else { "PASS" }),
                    ]
                })
                .to_vec(),
        ));
        let mut r1 = rec("0/1", Some(60), Some(35), Some("17,18"));
        r1.genes.insert("MUTYH".into(), "stop_gained".into());
        let mut r2 = rec("0/1", Some(60), Some(35), Some("17,18"));
        r2.genes.insert("MUTYH".into(), "frameshift_variant".into());
        let clinical = Ok(ClinicalVcf {
            records: 2,
            high: Ok(IndexMap::from([(k1.clone(), r1), (k2.clone(), r2)])),
            held: HashMap::from([
                (
                    k1.clone(),
                    IndexMap::from([("MUTYH".into(), "stop_gained".into())]),
                ),
                (
                    k2.clone(),
                    IndexMap::from([("MUTYH".into(), "frameshift_variant".into())]),
                ),
            ]),
            splice: HashMap::new(),
        });
        let mut context = Context::production(SF_CASE_ASSETS);
        context.copies = (Some(2.0), Some(0.0));
        context.source = phase::SourceSites::Verified(
            [
                (("1".into(), k1.1, k1.2.clone(), k1.3.clone()), 1),
                (("1".into(), k2.1, k2.2.clone(), k2.3.clone()), 1),
            ]
            .into_iter()
            .collect(),
        );
        context.load_phase(&phase, "S", "phase.tsv").unwrap();
        let summary = acmg_sf_with_context(
            &Inputs {
                assets: SF_CASE_ASSETS,
                hits: Some(&hits),
                clinical: Some(&clinical),
                deletions: &DeletionInputs {
                    annotsv: Ok(None),
                    step35: Ok(None),
                    annotsv_unclassified: None,
                    annotsv_doubt: None,
                },
            },
            &context,
        )
        .unwrap();
        let Value::Object(map) = &summary else {
            panic!("{summary:?}");
        };
        let Some(Value::Array(rows)) = map.get("clinvar_hits") else {
            panic!("{summary:?}");
        };
        if second_filter != "PASS" {
            assert!(rows.is_empty(), "{summary:?}");
            assert_eq!(genes_in(&summary, "not_reported"), ["MUTYH", "MUTYH"]);
            return;
        }
        assert_eq!(rows.len(), 2, "{second}: {summary:?}");
        for row in rows {
            assert_eq!(
                field(row, "condition_not_acmg"),
                Some(&Value::Bool(false)),
                "{second}: {row:?}"
            );
            let Some(Value::Object(assessment)) = field(row, "clinical_assessment") else {
                panic!("missing clinical_assessment: {row:?}");
            };
            assert_eq!(
                assessment.get("outcome"),
                Some(&Value::Str("trans".into())),
                "{second}: {row:?}"
            );
        }
    }

    #[test]
    fn accents_do_not_part_a_disease_from_its_plain_spelling() {
        assert_eq!(words("Muir-Torré syndrome"), "muir torre syndrome");
        assert_eq!(words("Alström syndrome"), "alstrom syndrome");
        assert_eq!(
            words("Imerslund-Gräsbeck syndrome"),
            "imerslund grasbeck syndrome"
        );
        // The same letter written as a base letter and a combining mark.
        assert_eq!(words("Muir-Torre\u{301} syndrome"), "muir torre syndrome");
        for gene in ["MLH1", "MSH2"] {
            // Counted: qualifying_sf_row checks the gene and no set-aside mark.
            qualifying_sf_row(gene, "Muir-Torré syndrome", None);
            // Muir-Torre's own OMIM id, under a name no key holds.
            qualifying_sf_row(gene, "Sebaceous neoplasia syndrome", Some("OMIM:158320"));
        }
        assert!(super::super::carrier::matches_condition(
            "ALMS1",
            "Alström syndrome",
            "Alstrom syndrome"
        ));
    }

    #[test]
    fn hfe_specific_homozygote_has_the_same_witness_when_phased() {
        let report = |gt| {
            reported_sf_row_with_gt(
                "HFE",
                "HFE-related hemochromatosis",
                Some("OMIM:235200"),
                false,
                Some(gt),
            )
        };
        let unphased = report("1/1");
        let phased = report("1|1");
        assert_eq!(unphased, phased);
        assert!(matches!(
            phase::interpretation(&phased),
            Some((phase::TWO, _))
        ));
    }

    #[test]
    fn every_acmg_sf_v3_3_table_one_disorder_can_report() {
        // MIM disorder identifiers from ACMG SF v3.3 Table 1 (PMID 40568962).
        // Keep these expectations independent of the asset edited by the pipeline.
        let table = "
            APC:175100 RET:155240,171400,162300 BRCA1:604370 BRCA2:612555 PALB2:114480
            SDHD:168000 SDHAF2:601650 SDHC:605373 SDHB:115310 MAX:171300 TMEM127:171300
            BMPR1A:174900 SMAD4:175050 TP53:151623 MLH1:609310 MSH2:120435 MSH6:614350
            PMS2:614337 MEN1:131100 MUTYH:608456 NF2:101000 STK11:175200 PTEN:158350
            RB1:180200 TSC1:191100 TSC2:613254 VHL:193300 WT1:194070
            FBN1:154700 TGFBR1:609192 TGFBR2:610168 SMAD3:613795 ACTA2:611788 MYH11:132900
            PKP2:609040 DSP:607450 DSC2:610476 TMEM43:604400 DSG2:610193
            RYR2:604772 CASQ2:611938 TRDN:615441
            TNNT2:601494 LMNA:115200 FLNC:617047 TTN:604145 BAG3:613881 DES:604765
            RBM20:613172 TNNC1:611879 PLN:609909 COL3A1:130050 LDLR:143890 APOB:144010
            PCSK9:603776 MYH7:192600 MYBPC3:115197 TNNI3:613690 TPM1:115196 MYL3:608751
            ACTC1:612098 PRKAG2:600858 MYL2:608758 KCNQ1:192500 KCNH2:613688
            SCN5A:603830,601144 CALM1:616247 CALM2:616249 CALM3:618782
            BTD:253260 CYP27A1:213700 GLA:301500 HFE:235200 OTC:311250 GAA:232300
            ABCD1:300100 ACVRL1:600376 ENG:187300 TTR:105210 RYR1:145600 CACNA1S:601887
            HNF1A:600496 RPE65:204100,613794 ATP7B:277900
        ";
        let phenotypes = phenotypes(SF_CASE_ASSETS).unwrap();
        let rules = acmg_sf_rules(SF_CASE_ASSETS).unwrap();
        let mut seen = HashSet::new();
        for entry in table.split_whitespace() {
            let (gene, ids) = entry.split_once(':').unwrap();
            assert!(seen.insert(gene), "{gene} occurs twice in the test table");
            let phenotype = &phenotypes[gene];
            for disorder in ids.split(',') {
                let id = format!("OMIM:{disorder}");
                assert!(phenotype.ids.contains(&id), "{gene} must recognize {id}");
                qualifying_sf_row(gene, &phenotype.name, Some(&id));
            }
        }
        assert_eq!(seen.len(), 84);
        assert_eq!(seen.len(), rules.len());
        assert!(rules.keys().all(|gene| seen.contains(gene.as_str())));
    }

    #[test]
    fn every_clingen_sf_v3_3_reportable_pair_has_matching_keys_and_a_positive_witness() {
        let snapshot =
            include_str!("../../../../../tests/fixtures/acmg/clingen-sf-v3.3-reportable.tsv");
        let phenotypes = phenotypes(SF_CASE_ASSETS).unwrap();
        let rules = acmg_sf_rules(SF_CASE_ASSETS).unwrap();
        let mut lines = snapshot.lines().filter(|line| !line.starts_with('#'));
        assert_eq!(
            lines.next(),
            Some("gene\thgnc_id\tcondition\tmondo\tinheritance")
        );
        let mut pairs = HashSet::new();
        let mut genes = HashSet::new();
        for line in lines {
            let fields: Vec<_> = line.split('\t').collect();
            let [gene, _, condition, mondo, inheritance] = fields.as_slice() else {
                panic!("{line}")
            };
            assert!(pairs.insert((*gene, *mondo, *inheritance)), "{line}");
            genes.insert(*gene);
            let phenotype = &phenotypes[*gene];
            assert!(
                phenotype.matches(&Condition {
                    name: (*condition).to_owned(),
                    ids: Vec::new()
                }),
                "{line}: no name alias"
            );
            let biallelic = *inheritance == "AR";
            reported_sf_row(gene, condition, None, biallelic);
            for id in [(*mondo).to_owned(), format!("MONDO:{mondo}")] {
                assert!(
                    phenotype.matches(&Condition {
                        name: String::new(),
                        ids: vec![id.clone()]
                    }),
                    "{line}: no ID alias for {id}"
                );
                let row = reported_sf_row(gene, "", Some(&id), biallelic);
                if biallelic {
                    let (meaning, _) = phase::interpretation(&row)
                        .unwrap_or_else(|| panic!("{line}: no biallelic witness"));
                    assert_eq!(meaning, phase::TWO, "{line}");
                }
                // A label that independently misses the keys exercises the
                // disease veto through the MONDO alias rather than the name.
                reported_sf_row(gene, "alternate submitted label", Some(&id), biallelic);
            }
            if biallelic && rules[*gene].report_if == "any" {
                let rejected = sf_case(SF_CASE_ASSETS, gene, condition, Some(mondo), false, None);
                let Value::Object(fields) = rejected else {
                    panic!("{line}")
                };
                assert_eq!(
                    fields["clinvar_hits"],
                    Value::Array(Vec::new()),
                    "{line}: one allele is insufficient"
                );
            }
        }
        assert_eq!(pairs.len(), 104);
        assert_eq!(genes.len(), 81);
    }

    #[test]
    fn short_qt_and_smooth_muscle_dysfunction_fail_with_the_701_keys_restored() {
        let shipped = std::fs::read_to_string(format!("{SF_CASE_ASSETS}/acmg_sf.tsv")).unwrap();
        let mut reverted = String::new();
        for line in shipped.lines() {
            let (gene, _) = line.split_once('\t').unwrap_or_default();
            let exact = match gene {
                "KCNH2" => "OMIM:613688; long qt; romano ward",
                "ACTA2" => {
                    "OMIM:611788; aortic aneurysm; thoracic aortic; aortic dissection; aortopathy"
                }
                _ => "",
            };
            if exact.is_empty() {
                reverted.push_str(line);
            } else {
                let mut columns: Vec<_> = line.split('\t').collect();
                columns[12] = exact;
                reverted.push_str(&columns.join("\t"));
            }
            reverted.push('\n');
        }
        let dir = crate::testutil::Dir::new("sf-clingen-red");
        dir.put("acmg_sf.tsv", reverted);
        std::fs::copy(
            format!("{SF_CASE_ASSETS}/par_grch38.bed"),
            dir.path("par_grch38.bed"),
        )
        .unwrap();
        let assets = dir.0.to_str().unwrap();
        for (gene, condition, id, omim, continuing, other) in [
            (
                "KCNH2",
                "Short QT syndrome 1",
                "MONDO:0000453",
                "OMIM:609620",
                "Long QT syndrome 2",
                "Brugada syndrome",
            ),
            (
                "ACTA2",
                "Multisystemic smooth muscle dysfunction syndrome",
                "MONDO:0013452",
                "OMIM:613834",
                "Familial thoracic aortic aneurysm and aortic dissection",
                "Moyamoya disease",
            ),
        ] {
            let previous = phenotypes(assets).unwrap();
            assert!(
                !previous[gene].matches(&Condition {
                    name: String::new(),
                    ids: vec![id.to_owned()]
                }),
                "{gene}: previous keys must miss {id}"
            );
            for (name, database_id) in [(condition, None), ("alternate submitted label", Some(id))]
            {
                let rejected = sf_case(assets, gene, name, database_id, false, None);
                assert!(
                    matches!(&rejected, Value::Object(f) if f["clinvar_hits"] == Value::Array(Vec::new())),
                    "{gene}: reverted keys must set the variant aside: {rejected:?}"
                );
                qualifying_sf_row(gene, name, database_id);
            }
            qualifying_sf_row(gene, "", Some(id));
            qualifying_sf_row(gene, "alternate submitted label", Some(omim));
            qualifying_sf_row(gene, continuing, None);
            let vetoed = sf_case(SF_CASE_ASSETS, gene, other, None, false, None);
            assert!(
                matches!(&vetoed, Value::Object(f) if f["clinvar_hits"] == Value::Array(Vec::new())),
                "{gene}: unrelated condition must remain in review"
            );
        }
    }

    #[test]
    fn a_short_qt_hit_is_not_shown_as_long_qt() {
        let shown = |gene: &str, condition: &str, id: Option<&str>| {
            let Value::Object(row) = qualifying_sf_row(gene, condition, id) else {
                unreachable!()
            };
            match row.get("acmg_phenotype") {
                Some(Value::Str(p)) => p.clone(),
                other => panic!("{gene} {condition}: {other:?}"),
            }
        };
        for (gene, long, short_id) in [
            ("KCNH2", "long QT syndrome type 2", "OMIM:609620"),
            ("KCNQ1", "long QT syndrome type 1", "OMIM:609621"),
        ] {
            // Short QT alone, by name or by id: shown as short QT.
            assert_eq!(
                shown(gene, "Short QT syndrome 1", None),
                "short QT syndrome"
            );
            assert_eq!(
                shown(gene, "alternate submitted label", Some(short_id)),
                "short QT syndrome"
            );
            // Long QT: the listed disease, unchanged.
            assert_eq!(shown(gene, "Long QT syndrome", None), long);
            // A panel term beside short QT does not make it long QT.
            assert_eq!(
                shown(gene, "Short QT syndrome|not provided", None),
                "short QT syndrome"
            );
            // Both named: either one.
            assert_eq!(
                shown(gene, "Short QT syndrome|Long QT syndrome", None),
                format!("{long} or short QT syndrome")
            );
        }
        // Other genes keep the listed disease.
        assert_eq!(
            shown("SCN5A", "Long QT syndrome", None),
            phenotypes(SF_CASE_ASSETS).unwrap()["SCN5A"].name
        );
    }

    #[test]
    fn the_cardiac_footnote_phenotypes_can_report_by_name_alone() {
        // Table 1 footnotes b, c, d, g and h, including ClinVar's two
        // word orders for cardiomyopathy and CPVT.
        for (genes, aliases) in [
            (
                &["DSP", "MYH7", "SCN5A"][..],
                &["Dilated cardiomyopathy", "Cardiomyopathy, dilated"][..],
            ),
            (
                &["TRDN"][..],
                &["Long QT syndrome", "Triadin knockout syndrome"][..],
            ),
            (
                &["TNNT2", "FLNC", "PLN"][..],
                &[
                    "Hypertrophic cardiomyopathy",
                    "Cardiomyopathy, hypertrophic",
                ][..],
            ),
            (
                &["PLN"][..],
                &[
                    "Arrhythmogenic right ventricular cardiomyopathy",
                    "Cardiomyopathy, arrhythmogenic right ventricular",
                    "Arrhythmogenic right ventricular dysplasia",
                ][..],
            ),
            (
                &["CALM1", "CALM2", "CALM3"][..],
                &[
                    "Catecholaminergic polymorphic ventricular tachycardia",
                    "Ventricular tachycardia, catecholaminergic polymorphic",
                    "CPVT",
                ][..],
            ),
        ] {
            for gene in genes {
                for alias in aliases {
                    qualifying_sf_row(gene, alias, None);
                }
            }
        }

        qualifying_sf_row(
            "CALM1",
            "Catecholaminergic polymorphic ventricular tachycardia 4",
            None,
        );
        qualifying_sf_row(
            "CALM3",
            "Ventricular tachycardia, catecholaminergic polymorphic 6",
            None,
        );

        let row = qualifying_sf_row("TRDN", "Long QT syndrome", None);
        let (meaning, witness) = phase::interpretation(&row).expect("homozygous TRDN witness");
        assert_eq!(meaning, phase::TWO);
        assert_eq!(witness, ["chr1:1000000 C>T"]);
    }

    fn fmt(s: &str) -> Vec<String> {
        s.split('|').map(str::to_owned).collect()
    }

    #[test]
    fn plus_clinical_survives_an_intronic_select_in_secondary_findings() {
        let fields = "Consequence|IMPACT|SYMBOL|Feature|MANE_SELECT|MANE_PLUS_CLINICAL|MAX_AF";
        let select = "intron_variant|MODIFIER|SCN5A|ENST1|NM_1||";
        let plus = "stop_gained|HIGH|SCN5A|ENST2||NM_2|";
        let dir = crate::testutil::Dir::new("acmg-plus");
        let vcf = dir.put("S.vcf",format!(
            "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: {fields}\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr3\t100\t.\tC\tT\t50\tPASS\tCSQ={select},{plus}\tGT:GQ:DP:AD\t0/1:60:40:20,20\n"
        ));
        let clinical = ClinicalVcf::read(&vcf);
        let hits = Ok((Floor::default(), Vec::new()));
        let summary = acmg_sf(&Inputs {
            assets: SF_CASE_ASSETS,
            hits: Some(&hits),
            clinical: Some(&clinical),
            deletions: &DeletionInputs {
                annotsv: Ok(None),
                annotsv_unclassified: None,
                annotsv_doubt: None,
                step35: Ok(None),
            },
        })
        .unwrap();
        let row =
            clinvar_row(&summary, "high_impact", "SCN5A").unwrap_or_else(|| panic!("{summary:?}"));
        for (key, value) in [
            ("transcript", "MANE_PLUS_CLINICAL"),
            ("transcript_id", "ENST2"),
            ("frequency", "unknown"),
        ] {
            assert_eq!(field(row, key), Some(&Value::Str(value.into())));
        }
        let (entries, freq) = csq_rank(
            &fmt(fields),
            &format!("missense_variant|MODERATE|SCN5A|ENST2||NM_2|.001,{select}"),
        );
        assert_eq!(
            (entries[0].impact.as_str(), entries[0].transcript, freq),
            ("MODERATE", "MANE_PLUS_CLINICAL", "rare")
        );
    }

    #[test]
    fn clonal_fraction_never_pools_other_alts_or_uses_an_unknown_denominator() {
        for gene in ["JAK2", "DNMT3A", "TP53", "A,TP53"] {
            for ad in [
                None,
                Some("0,0"),
                Some("31,9,40"),
                Some(".,9"),
                Some("20,-1"),
            ] {
                assert_eq!(
                    origin_fields(gene, ad),
                    vec![("origin_unresolved", Value::Bool(true))]
                );
            }
            for (ad, fraction) in [("31,9", 0.225), ("20,20", 0.5), ("2,38", 0.95)] {
                let fields = origin_fields(gene, Some(ad));
                assert!(fields.contains(&("allele_fraction", Value::Float(fraction))));
                assert!(fields.contains(&("origin_unresolved", Value::Bool(true))));
            }
        }
        assert!(origin_fields("TP53BP1", Some("31,9")).is_empty());
    }

    #[test]
    fn high_impact_rows_keep_their_own_read_evidence() {
        let result = high_case(&[("TP53", "chr17", 100, "0/1")], Vec::new(), 2.0);
        let row = clinvar_row(&result, "high_impact", "TP53").unwrap();
        assert_eq!(field(row, "origin_unresolved"), Some(&Value::Bool(true)));
        assert_eq!(
            field(row, "allele_fraction"),
            Some(&Value::Float(18.0 / 35.0))
        );
        assert_eq!(
            field(row, "fraction_source"),
            Some(&Value::Str("FORMAT/AD".into()))
        );
    }

    #[test]
    fn origin_is_unresolved_on_the_allele_independently_of_step_49() {
        let row = qualifying_sf_row("TP53", "Li-Fraumeni syndrome", None);
        assert_eq!(field(&row, "origin_unresolved"), Some(&Value::Bool(true)));
        assert_eq!(
            field(&row, "allele_fraction"),
            Some(&Value::Float(18.0 / 35.0))
        );
        assert_eq!(
            field(&row, "fraction_source"),
            Some(&Value::Str("FORMAT/AD".into()))
        );
        assert_eq!(
            field(&row, "significance"),
            Some(&Value::Str("Pathogenic".into()))
        );
        let control = qualifying_sf_row("BRCA2", "Hereditary breast ovarian cancer syndrome", None);
        assert!(field(&control, "origin_unresolved").is_none());
    }

    #[test]
    fn mane_then_canonical_then_any() {
        let f = fmt("Allele|IMPACT|SYMBOL|Consequence|CANONICAL|MANE_SELECT|gnomADe_AF");
        let (e, q) = csq_rank(
            &f,
            "T|HIGH|A|stop_gained|YES||0.5,T|LOW|A|synonymous_variant||NM_1|0.001",
        );
        assert_eq!(e.len(), 1);
        assert_eq!((e[0].transcript, q), ("MANE", "common"));
        assert_eq!(e[0].impact, "LOW");
        let (e, q) = csq_rank(&f, "T|HIGH|A|stop_gained&splice|YES||");
        assert_eq!((e[0].transcript, q), ("CANONICAL", "unknown"));
        let f2 = fmt("Allele|IMPACT|SYMBOL|Consequence");
        let (e, q) = csq_rank(&f2, "T|HIGH|A|a&b");
        assert_eq!((e[0].transcript, q), ("ANY", "none"));
        assert_eq!(e[0].consequence, "a,b");
    }

    #[test]
    fn csq_rank_picks_a_severe_entry_for_each_gene() {
        let f = fmt("Allele|IMPACT|SYMBOL|Consequence|CANONICAL|MANE_SELECT");
        let (entries, _) = csq_rank(
            &f,
            "T|MODIFIER|NEIGHBOUR|upstream_gene_variant||NM_N,T|HIGH|BRCA2|frameshift_variant||",
        );
        assert!(
            entries
                .iter()
                .any(|e| e.gene == "BRCA2" && e.impact == "HIGH" && e.transcript == "ANY")
        );
    }

    /// One record, HIGH in two ACMG genes: on the MANE transcript of one, on
    /// a transcript of no set in the other. Each row names its own gene's
    /// class, whichever entry comes first.
    #[test]
    fn a_high_row_names_the_transcript_class_of_its_own_gene() {
        let dir = crate::testutil::Dir::new("acmg-transcript-class");
        let mane = "T|stop_gained|HIGH|LDLR|ENSG1|ENST1|NM_1.1|YES";
        let any = "T|frameshift_variant|HIGH|BRCA2|ENSG2|ENST2||";
        for csq in [format!("{mane},{any}"), format!("{any},{mane}")] {
            let vcf = dir.put(
                "S.vcf",
                format!(
                    "##fileformat=VCFv4.2\n\
                     ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|MANE_SELECT|CANONICAL\">\n\
                     #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
                     chr19\t11100000\t.\tC\tT\t50\tPASS\tCSQ={csq}\tGT:GQ:DP:AD\t0/1:60:35:17,18\n"
                ),
            );
            let clinical = ClinicalVcf::read(&vcf);
            let hits: Result<HitRecords, String> = Ok((Floor::default(), Vec::new()));
            let mut context = Context::production(SF_CASE_ASSETS);
            context.copies = (Some(2.0), Some(0.0));
            let summary = acmg_sf_with_context(
                &Inputs {
                    assets: SF_CASE_ASSETS,
                    hits: Some(&hits),
                    clinical: Some(&clinical),
                    deletions: &DeletionInputs {
                        annotsv: Ok(None),
                        annotsv_unclassified: None,
                        annotsv_doubt: None,
                        step35: Ok(None),
                    },
                },
                &context,
            )
            .unwrap();
            for (gene, class) in [("LDLR", "MANE"), ("BRCA2", "ANY")] {
                let row = clinvar_row(&summary, "high_impact", gene)
                    .unwrap_or_else(|| panic!("{gene}: {summary:?}"));
                assert_eq!(
                    field(row, "transcript"),
                    Some(&Value::Str(class.into())),
                    "{gene} in {csq}"
                );
            }
        }
    }

    #[test]
    fn optional_phase_prefix_cannot_bypass_alt_read_check() {
        let floor = ClinicalFloor::default();
        let ordinary = call_check("GT:GQ:DP:AD", "0/1:60:30:29,1", &floor);
        let prefixed = call_check("GT:GQ:DP:AD", "/0|1:60:30:29,1", &floor);
        assert!(ordinary.0);
        assert_eq!(ordinary, prefixed);
    }

    /// A HIGH-impact candidate with a weak decimal GQ (FreeBayes writes GQ
    /// as a Float) fails the call floor even with good depth and balanced
    /// reads.
    #[test]
    fn a_fractional_gq_is_judged_against_the_floor() {
        let f = ClinicalFloor::default();
        for gq in ["12.5", "2.5e-05", "29.9"] {
            let (weak, why, ..) = call_check("GT:GQ:DP:AD", &format!("0/1:{gq}:30:15,15"), &f);
            assert!(weak, "{gq}");
            assert!(why.iter().any(|w| w.starts_with("GQ ")), "{gq}: {why:?}");
        }
        let (weak, _, gq, ..) = call_check("GT:GQ:DP:AD", "0/1:35.5:30:15,15", &f);
        assert!(!weak);
        assert_eq!(gq, Some(35));
    }

    #[test]
    fn the_genotype_check() {
        let f = ClinicalFloor::default();
        let (weak, why, gq, dp, ad) = call_check("GT:GQ:DP:AD", "0/1:20:30:25,5", &f);
        assert!(weak);
        assert_eq!(
            why,
            [
                "GQ 20 < 30",
                "alt reads 0.17 of the depth on a heterozygote"
            ]
        );
        assert_eq!((gq, dp, ad.as_deref()), (Some(20), Some(30), Some("25,5")));
        let (weak, why, ..) = call_check("GT:AD", "1|1:5,15", &f);
        assert!(weak);
        assert_eq!(why, ["alt reads 0.75 of the depth on a homozygous call"]);
        let (weak, ..) = call_check("GT:GQ:DP:AD", "0/1:40:30:15,15", &f);
        assert!(!weak);
    }

    #[test]
    fn a_haploid_alt_call_gets_the_same_balance_check_as_pgp_call() {
        // A male chrX call (ABCD1) from a ploidy-1 caller: GT is a lone `1`.
        // csq-rank marks AD=24,6 PGP_CALL=weak (AB0.20); the report must too.
        let f = ClinicalFloor::default();
        let (weak, why, ..) = call_check("GT:GQ:DP:AD", "1:60:30:24,6", &f);
        assert!(weak);
        assert_eq!(why, ["alt reads 0.20 of the depth on a haploid call"]);
        let (weak, why, ..) = call_check("GT:GQ:DP:AD", "1:60:30:2,28", &f);
        assert!(!weak, "{why:?}");
    }

    #[test]
    fn a_two_alt_call_is_not_named_homozygous() {
        // 1/2 carries two different alternate alleles: weak on balance, as
        // PGP_CALL says, but the reason must not call it a homozygote.
        let f = ClinicalFloor::default();
        let (weak, why, ..) = call_check("GT:GQ:DP:AD", "1/2:60:100:90,5,5", &f);
        assert!(weak);
        assert_eq!(
            why,
            ["alt reads 0.10 of the depth on an all-alternate call"]
        );
        let (weak, why, ..) = call_check("GT:AD", "1|1:5,15", &f);
        assert!(weak);
        assert_eq!(why, ["alt reads 0.75 of the depth on a homozygous call"]);
    }

    #[test]
    fn a_condition_matches_by_id_or_by_a_phrase_at_a_word_start() {
        let p = Phenotype::of(
            Some("MEN2"),
            Some("OMIM:171400; multiple endocrine neoplasia type 2; men2"),
        )
        .unwrap();
        let c = |name: &str, ids: &[&str]| Condition {
            name: name.into(),
            ids: ids.iter().map(|s| (*s).to_owned()).collect(),
        };
        assert!(p.matches(&c("Multiple endocrine neoplasia, type 2a", &[])));
        assert!(p.matches(&c("MEN2B", &[])));
        assert!(p.matches(&c("Something else", &["OMIM:171400"])));
        assert!(!p.matches(&c("Hirschsprung disease 1", &["OMIM:142623"])));
        // A phrase inside a word is no match.
        assert!(!p.matches(&c("xmen2", &[])));
        let hd = [c(
            "Hirschsprung disease, susceptibility to, 1",
            &["OMIM:142623"],
        )];
        assert!(p.other_disease("RET", &hd));
        // A placeholder or a panel term counts neither way.
        assert!(!p.other_disease("RET", &[c("not provided", &[])]));
        assert!(!p.other_disease("RET", &[c("Hereditary cancer-predisposing syndrome", &[])]));
        assert!(!p.other_disease("RET", &[c("Cardiac arrhythmia", &[])]));
        assert!(p.other_disease("RET", &[hd[0].clone(), c("not provided", &[])]));
        // One condition of the ACMG disease is enough.
        assert!(!p.other_disease("RET", &[hd[0].clone(), c("MEN2A", &[])]));
        assert!(!p.other_disease("RET", &[]));
        // A name that only names the hit's own gene counts neither way;
        // another gene's such name, or a disease named after it, does.
        for own in [
            "RET-related disorder",
            "RET-related disorders",
            "RET related condition",
            "RET-related conditions",
            "RET-related cancer predisposition",
        ] {
            assert!(!p.other_disease("RET", &[c(own, &[])]), "{own}");
        }
        assert!(p.other_disease("RET", &[c("GLA-related disorder", &[])]));
        assert!(p.other_disease("RET", &[c("RET-related myopathy", &[])]));
        assert!(p.other_disease("RET", &[c("RET-related disorder", &[]), hd[0].clone()]));
        assert!(!umbrella("", "related disorder"));
        // A condition with ids and no name never sets the mark, and its ids
        // can still be the ACMG disease.
        assert!(!p.other_disease("RET", &[c("", &["OMIM:142623"])]));
        assert!(!p.other_disease("RET", &[hd[0].clone(), c("", &["OMIM:171400"])]));
        assert!(p.other_disease("RET", &[hd[0].clone(), c("", &["OMIM:1"])]));
        assert_eq!(Phenotype::of(Some("x"), Some(".")), None);
        assert_eq!(
            words("Ehlers-Danlos syndrome, type IV"),
            "ehlers danlos syndrome type iv"
        );
    }

    fn rec(gt: &str, gq: Option<i128>, dp: Option<i128>, ad: Option<&str>) -> HighRecord {
        HighRecord {
            genotype: gt.into(),
            ps: None,
            genes: IndexMap::new(),
            last_exon: Vec::new(),
            transcript: IndexMap::new(),
            transcript_id: IndexMap::new(),
            frequency: "rare",
            weak: false,
            why: Vec::new(),
            gq,
            dp,
            ad: ad.map(str::to_owned),
        }
    }

    /// The card of HIGH-impact `calls` (gene, position, GT) and step 06
    /// `hits`, in a person with `x_copies` X chromosomes.
    fn high_case(
        calls: &[(&str, &str, i128, &str)],
        hits: Vec<Vec<String>>,
        x_copies: f64,
    ) -> Value {
        // Step 5's table was read and called no deletion.
        high_case_sv(calls, hits, x_copies, Ok(Some(Vec::new())))
    }

    /// [`high_case`] with step 5's AnnotSV rows.
    fn high_case_sv(
        calls: &[(&str, &str, i128, &str)],
        hits: Vec<Vec<String>>,
        x_copies: f64,
        annotsv: Result<Option<Vec<super::super::two_hits::SvRow>>, String>,
    ) -> Value {
        let high: IndexMap<Key, HighRecord> = calls
            .iter()
            .map(|&(gene, chrom, pos, gt)| {
                let mut r = rec(gt, Some(60), Some(35), Some("17,18"));
                r.genes.insert(gene.into(), "stop_gained".into());
                ((chrom.into(), pos, "C".into(), "T".into()), r)
            })
            .collect();
        let held = high
            .iter()
            .map(|(k, r)| (k.clone(), r.genes.clone()))
            .collect();
        let clinical = Ok(ClinicalVcf {
            records: high.len(),
            high: Ok(high),
            held,
            splice: HashMap::new(),
        });
        let hits: Result<HitRecords, String> = Ok((Floor::default(), hits));
        let mut context = Context::production(SF_CASE_ASSETS);
        context.copies = (Some(x_copies), Some(2.0 - x_copies));
        acmg_sf_with_context(
            &Inputs {
                assets: SF_CASE_ASSETS,
                hits: Some(&hits),
                clinical: Some(&clinical),
                deletions: &DeletionInputs {
                    annotsv,
                    step35: Ok(None),
                    annotsv_unclassified: None,
                    annotsv_doubt: None,
                },
            },
            &context,
        )
        .unwrap()
    }

    fn genes_in(card: &Value, list: &str) -> Vec<String> {
        let Value::Object(m) = card else {
            panic!("{card:?}")
        };
        let Some(Value::Array(rows)) = m.get(list) else {
            panic!("{list}: {card:?}")
        };
        rows.iter()
            .map(|r| match r {
                Value::Object(o) => match o.get("gene") {
                    Some(Value::Str(g)) => g.clone(),
                    g => panic!("{g:?}"),
                },
                _ => panic!("{r:?}"),
            })
            .collect()
    }

    /// Table 1 reports HFE only for p.C282Y homozygotes, a recessive gene
    /// only with two hits and ABCD1 in a female only with two: a lone
    /// heterozygous prediction there is listed apart with the rule, while
    /// one that may pair with another allele, a homozygous one, a male's
    /// ABCD1 call and a dominant gene's call stay for review.
    #[test]
    fn a_predicted_loss_of_function_call_follows_its_gene_rule() {
        let review = |calls: &[(&str, &str, i128, &str)], hits, x| {
            let card = high_case(calls, hits, x);
            (
                genes_in(&card, "high_impact"),
                genes_in(&card, "not_reported"),
                card,
            )
        };
        // HFE: never p.C282Y, whatever the genotype.
        for gt in ["0/1", "1/1"] {
            let (high, apart, card) = review(&[("HFE", "chr6", 26_093_000, gt)], Vec::new(), 2.0);
            assert!(high.is_empty(), "{gt}: {card:?}");
            assert_eq!(apart, ["HFE"], "{card:?}");
            assert!(
                format!("{card:?}").contains("not a homozygous p.Cys282Tyr"),
                "{card:?}"
            );
            assert!(
                format!("{card:?}").contains("rule_condition\": Str(\"HFE is reported only for"),
                "{card:?}"
            );
        }
        // A lone heterozygous call in a recessive gene, and in a female's ABCD1.
        for (gene, chrom, pos) in [
            ("MUTYH", "chr1", 45_331_556),
            ("ATP7B", "chr13", 51_950_000),
            ("ABCD1", "chrX", 153_725_000),
        ] {
            let (high, apart, card) = review(&[(gene, chrom, pos, "0/1")], Vec::new(), 2.0);
            assert!(high.is_empty(), "{gene}: {card:?}");
            assert_eq!(apart, [gene], "{card:?}");
            assert!(
                format!("{card:?}").contains("no other candidate allele or called deletion"),
                "{card:?}"
            );
            // Homozygous, it may be both copies: review.
            let (high, _, card) = review(&[(gene, chrom, pos, "1/1")], Vec::new(), 2.0);
            assert_eq!(high, [gene], "{card:?}");
        }
        // Two predictions in one recessive gene: both stay for review.
        let (high, _, card) = review(
            &[
                ("MUTYH", "chr1", 45_331_556, "0/1"),
                ("MUTYH", "chr1", 45_332_803, "0/1"),
            ],
            Vec::new(),
            2.0,
        );
        assert_eq!(high, ["MUTYH", "MUTYH"], "{card:?}");
        // A ClinVar allele in the gene may be the other copy.
        let hit = vec![
            "chr13".to_owned(),
            "51960000".to_owned(),
            ".".into(),
            "C".into(),
            "T".into(),
            ".".into(),
            "PASS".into(),
            "GENEINFO=ATP7B:540;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN=Wilson_disease"
                .into(),
            "GT:GQ:DP:AD".into(),
            "0/1:60:35:17,18".into(),
        ];
        let (high, _, card) = review(&[("ATP7B", "chr13", 51_950_000, "0/1")], vec![hit], 2.0);
        assert_eq!(high, ["ATP7B"], "{card:?}");
        // One X chromosome: ABCD1's rule counts one copy, so review.
        let (high, _, card) = review(&[("ABCD1", "chrX", 153_725_000, "0/1")], Vec::new(), 1.0);
        assert_eq!(high, ["ABCD1"], "{card:?}");
        // A dominant gene counts one copy.
        let (high, _, card) = review(&[("BRCA2", "chr13", 32_340_300, "0/1")], Vec::new(), 2.0);
        assert_eq!(high, ["BRCA2"], "{card:?}");
    }

    /// ATP7B's rule counts no deletion on its own (no `sv_cn`, no special
    /// region), so `sf_structural` never lists one. A called deletion of
    /// ATP7B may still be the other copy of a lone heterozygous predicted
    /// loss-of-function call: the call stays for review, is not said to
    /// lack a deletion, and the two are not made a finding.
    #[test]
    fn a_called_deletion_keeps_a_lone_recessive_prediction_for_review() {
        let del = |gene: &str, gt: &str, filter: bool| super::super::two_hits::SvRow {
            sv: "chr13:51900000-51960000".into(),
            sv_type: Some("DEL".into()),
            gt: Some(gt.into()),
            ps: None,
            acmg_class: Some("4".into()),
            genes: vec![gene.into()],
            filter_passed: Some(filter),
            disrupted_genes: vec![gene.into()],
            intragenic_genes: Some(Vec::new()),
            caller: Some("manta".into()),
            support: None,
            common: false,
            clinical_common: Some("no".into()),
        };
        let call = [("ATP7B", "chr13", 51_950_000, "0/1")];
        let card = high_case_sv(
            &call,
            Vec::new(),
            2.0,
            Ok(Some(vec![del("ATP7B", "0/1", true)])),
        );
        assert_eq!(genes_in(&card, "high_impact"), ["ATP7B"], "{card:?}");
        assert!(genes_in(&card, "not_reported").is_empty(), "{card:?}");
        assert!(genes_in(&card, "structural").is_empty(), "{card:?}");
        assert!(
            !format!("{card:?}").contains("no other candidate allele or called deletion"),
            "{card:?}"
        );
        // No called copy, a failed filter or another gene's deletion is no partner.
        for sv in [
            del("ATP7B", "0/0", true),
            del("ATP7B", "0/1", false),
            del("MUTYH", "0/1", true),
        ] {
            let card = high_case_sv(&call, Vec::new(), 2.0, Ok(Some(vec![sv])));
            assert!(genes_in(&card, "high_impact").is_empty(), "{card:?}");
            assert_eq!(genes_in(&card, "not_reported"), ["ATP7B"], "{card:?}");
        }
    }

    /// The rule lists a lone recessive prediction apart only when step 5's
    /// table was checked and called no deletion of the gene. A missing or
    /// unreadable table, or one without the source filter column, says
    /// nothing about a deletion: the call stays for review, and no reason
    /// says no deletion was found.
    #[test]
    fn a_lone_recessive_prediction_stays_for_review_when_step_5_was_not_checked() {
        let old = super::super::two_hits::SvRow {
            sv: "chr13:51900000-51960000".into(),
            sv_type: Some("DEL".into()),
            gt: Some("0/1".into()),
            ps: None,
            acmg_class: Some("4".into()),
            genes: vec!["ATP7B".into()],
            filter_passed: None,
            disrupted_genes: Vec::new(),
            intragenic_genes: None,
            caller: Some("manta".into()),
            support: None,
            common: false,
            clinical_common: Some("no".into()),
        };
        for (gene, chrom, pos, x) in [
            ("ATP7B", "chr13", 51_950_000, 2.0),
            ("ABCD1", "chrX", 153_725_000, 2.0),
        ] {
            for (what, annotsv) in [
                ("no table", Ok(None)),
                ("unreadable", Err("[Errno 13] Permission denied".to_owned())),
                ("no filter column", Ok(Some(vec![old.clone()]))),
            ] {
                let card = high_case_sv(&[(gene, chrom, pos, "0/1")], Vec::new(), x, annotsv);
                assert_eq!(
                    genes_in(&card, "high_impact"),
                    [gene],
                    "{gene} {what}: {card:?}"
                );
                assert!(
                    genes_in(&card, "not_reported").is_empty(),
                    "{gene} {what}: {card:?}"
                );
                assert!(
                    !format!("{card:?}").contains("no other candidate allele or called deletion"),
                    "{gene} {what}: {card:?}"
                );
            }
            // A table that was read and called no deletion: listed apart.
            let card = high_case_sv(
                &[(gene, chrom, pos, "0/1")],
                Vec::new(),
                x,
                Ok(Some(Vec::new())),
            );
            assert_eq!(genes_in(&card, "not_reported"), [gene], "{gene}: {card:?}");
        }
    }

    /// An allele-depth count alone leaves a clinical call unverified.
    #[test]
    fn a_call_with_nothing_to_judge_it_by_is_unverified() {
        assert!(rec("0/1", None, None, None).unverified());
        assert!(rec("0/1", None, None, Some(".")).unverified());
        assert!(rec("0/1", None, None, Some("0,0")).unverified());
        assert!(rec("1", None, None, Some("3,4")).unverified());
        assert!(!rec("0/1", Some(50), None, None).unverified());
        assert!(!rec("0/1", None, Some(30), None).unverified());
        assert!(rec("0|1", None, None, Some("15,15")).unverified());
        let mut w = rec("0/1", None, None, None);
        w.weak = true;
        assert!(w.unverified());
    }

    #[test]
    fn the_gate_of_a_gene_mechanism_and_footnote() {
        let rule = |lof, limit| Rule {
            report_if: "any".into(),
            variants: IndexMap::new(),
            sv_cn: false,
            sv_regions: Vec::new(),
            severity: IndexMap::new(),
            table_text: "All P and LP".into(),
            note: None,
            lof,
            limit,
        };
        let k = |chrom: &str, pos| (chrom.to_owned(), pos, "C".to_owned(), "T".to_owned());
        let no = rule(Lof::No, Limit::None);
        assert!(
            gate(
                "PCSK9",
                &no,
                &k("chr1", 5),
                true,
                Some("stop_gained"),
                Some(true)
            )
            .is_err()
        );
        // Little evidence for haploinsufficiency is not evidence against it:
        // the reason must not say loss of function is not the mechanism.
        assert_eq!(
            gate(
                "PLN",
                &no,
                &k("chr6", 5),
                true,
                Some("stop_gained"),
                Some(true)
            ),
            Err(
                "a predicted loss-of-function call does not count in PLN: loss of function is not \
                 an established cause of the disease ACMG lists it for (lof no in \
                 assets/acmg_sf.tsv, from ClinGen's haploinsufficiency score); only a ClinVar P/LP \
                 variant counts"
                    .to_owned()
            )
        );
        assert_eq!(
            gate("PCSK9", &no, &k("chr1", 5), false, None, Some(false)),
            Ok(None)
        );
        let ttn = rule(
            Lof::Yes,
            Limit::TruncatingIn {
                regions: vec![("chr2".into(), 100, 200), ("chr2".into(), 300, 400)],
                name: "the TTN exons with PSI over 90%".into(),
            },
        );
        let stop = |pos| {
            gate(
                "TTN",
                &ttn,
                &k("chr2", pos),
                true,
                Some("stop_gained"),
                Some(true),
            )
        };
        // Each end of each region counts; the base beyond it does not.
        for pos in [100, 150, 200, 300, 400] {
            assert_eq!(stop(pos), Ok(None), "{pos}");
        }
        for pos in [99, 201, 250, 299, 401] {
            let e = stop(pos).unwrap_err();
            assert!(
                e.contains("outside") && e.contains("footnote f"),
                "{pos}: {e}"
            );
        }
        // A record counts by the bases its REF spans, not by its POS alone: a
        // frameshift deletion that starts 3 bp before a region and deletes
        // into it (its canonical splice site) counts; one whose REF ends a
        // base before the region does not.
        let del = |pos, r: &str| {
            gate(
                "TTN",
                &ttn,
                &("chr2".to_owned(), pos, r.to_owned(), "C".to_owned()),
                true,
                Some("frameshift_variant"),
                Some(true),
            )
        };
        assert_eq!(del(97, "CAAAAA"), Ok(None), "97 CAAAAA reaches 101");
        assert_eq!(del(97, "CAAA"), Ok(None), "97 CAAA reaches 100");
        assert!(del(97, "CAA").is_err(), "97 CAA ends at 99");
        assert_eq!(del(399, "CAAAAA"), Ok(None), "399 CAAAAA starts inside");
        assert!(del(401, "CAAAAA").is_err(), "401 starts past the end");
        assert_eq!(
            gate(
                "TTN",
                &ttn,
                &k("2", 150),
                true,
                Some("frameshift_variant"),
                Some(true)
            ),
            Ok(None)
        );
        assert!(
            gate(
                "TTN",
                &ttn,
                &k("chr3", 150),
                true,
                Some("stop_gained"),
                Some(true)
            )
            .is_err()
        );
        assert!(
            gate(
                "TTN",
                &ttn,
                &k("chr2", 150),
                true,
                Some("start_lost"),
                Some(true)
            )
            .is_err()
        );
        // A ClinVar hit: a truncating record in the clinical VCF meets the
        // rule. SF v3.2 footnote f also reports a variant known to change
        // the splicing of a high-PSI exon, so a P/LP hit whose record has a
        // splice-region term is held for review, not set apart; a record
        // with neither (a missense one, say) is set apart; a missing record
        // or no clinical VCF leaves a condition to check.
        let hit = |pos, consequence: Option<&str>, clinical| {
            gate("TTN", &ttn, &k("chr2", pos), false, consequence, clinical)
        };
        let review = |r: Result<Option<String>, String>, words: &[&str]| match r {
            Ok(Some(c)) => words.iter().all(|w| c.contains(w)),
            _ => false,
        };
        assert!(review(
            hit(150, Some("splice_region_variant"), Some(true)),
            &["splice_region_variant", "splicing of a high-PSI exon"]
        ));
        assert!(review(
            hit(
                150,
                Some("start_lost,splice_donor_5th_base_variant"),
                Some(true)
            ),
            &["splice_donor_5th_base_variant"]
        ));
        // A coding change with no splice term lies away from the exon's
        // edge: set apart, by what its record shows.
        let e = hit(150, Some("missense_variant"), Some(true)).unwrap_err();
        assert!(
            e.contains("missense_variant, a coding change with no splice-region term"),
            "{e}"
        );
        assert!(!e.contains("does not truncate"), "{e}");
        // An intronic-only record at a junction inside a run, past the reach
        // of VEP's splice tags (acceptor -19, say): the runs hold no exon
        // edges, so it is held for review as not known, never set apart.
        for terms in [None, Some("intron_variant")] {
            let held = hit(150, terms, Some(true));
            assert!(
                review(
                    held.clone(),
                    &[
                        "no coding or splice-region consequence",
                        "21 bases",
                        "not known here"
                    ]
                ),
                "{terms:?}: {held:?}"
            );
        }
        assert_eq!(
            hit(150, Some("stop_gained,splice_region_variant"), Some(true)),
            Ok(None)
        );
        assert!(review(
            hit(150, None, Some(false)),
            &["holds no record", "not known"]
        ));
        assert!(review(
            hit(150, None, None),
            &["no clinical VCF", "not known"]
        ));
        // The rule's text keeps ACMG's words apart from OwnGenome's own
        // counting rule.
        assert!(
            e.contains("known to change the splicing of an exon with high PSI"),
            "{e}"
        );
        assert!(e.contains("OwnGenome counts on its own only"), "{e}");
        // Just outside a run (a donor +5 of its edge exon, say): held for
        // review with what its record shows, splice evidence, no record, no
        // clinical VCF or a truncating record; set apart with none of these.
        for pos in [205, 215, 285, 295] {
            assert!(
                review(
                    hit(pos, Some("splice_donor_region_variant"), Some(true)),
                    &["just outside them", "splice_donor_region_variant"]
                ),
                "{pos}"
            );
            assert!(
                review(
                    hit(pos, None, Some(false)),
                    &["just outside them", "holds no record"]
                ),
                "{pos}"
            );
            assert!(
                review(
                    hit(pos, None, None),
                    &["just outside them", "no clinical VCF"]
                ),
                "{pos}"
            );
            assert!(
                review(
                    hit(pos, Some("stop_gained"), Some(true)),
                    &[
                        "just outside them",
                        "Its record in the clinical VCF is stop_gained"
                    ]
                ),
                "{pos}"
            );
            let e = hit(pos, Some("synonymous_variant"), Some(true)).unwrap_err();
            assert!(
                e.contains("outside them") && e.contains("no splice-region"),
                "{pos}: {e}"
            );
            assert!(
                review(
                    hit(pos, None, Some(true)),
                    &[
                        "just outside them",
                        "no coding or splice-region consequence"
                    ]
                ),
                "{pos}"
            );
        }
        // Farther out, even a ClinVar hit with splice evidence is apart, and
        // so is any HIGH-impact call that does not truncate.
        assert!(hit(250, Some("splice_region_variant"), Some(true)).is_err());
        assert!(hit(250, None, Some(false)).is_err());
        assert!(
            gate(
                "TTN",
                &ttn,
                &k("chr2", 215),
                true,
                Some("splice_region_variant"),
                Some(true)
            )
            .is_err()
        );
        let lmna = rule(Lof::Yes, Limit::MissenseNeedsCaseEvidence);
        assert!(
            matches!(gate("LMNA", &lmna, &k("chr1", 1), false, None, Some(false)), Ok(Some(c)) if c.contains("footnote e"))
        );
        assert_eq!(
            gate(
                "LMNA",
                &lmna,
                &k("chr1", 1),
                false,
                Some("stop_gained"),
                Some(true)
            ),
            Ok(None)
        );
        // A HIGH-impact start-lost call is no predicted loss of function:
        // listed apart, with LMNA's footnote e kept.
        let e = gate(
            "LMNA",
            &lmna,
            &k("chr1", 1),
            true,
            Some("start_lost"),
            Some(true),
        )
        .unwrap_err();
        assert!(e.contains("start-lost") && e.contains("footnote e"), "{e}");
        assert_eq!(
            gate(
                "LMNA",
                &lmna,
                &k("chr1", 1),
                true,
                Some("frameshift_variant"),
                Some(true)
            ),
            Ok(None)
        );
        // In any gene only a truncating call or a removed transcript is a
        // predicted loss of function.
        let any = rule(Lof::Yes, Limit::None);
        for (cons, why) in [
            ("stop_lost", "lengthens the protein"),
            ("start_lost", "first codon"),
            ("transcript_amplification", "extra copy"),
            ("feature_elongation", "does not truncate"),
        ] {
            let e = gate("BRCA1", &any, &k("chr17", 1), true, Some(cons), Some(true)).unwrap_err();
            assert!(
                e.contains(why) && e.contains("not counted as a predicted loss of function"),
                "{cons}: {e}"
            );
        }
        for cons in [
            "stop_gained",
            "frameshift_variant",
            "splice_donor_variant",
            "splice_acceptor_variant",
            "transcript_ablation",
            "stop_gained,splice_region_variant",
        ] {
            assert_eq!(
                gate("BRCA1", &any, &k("chr17", 1), true, Some(cons), Some(true)),
                Ok(None),
                "{cons}"
            );
        }
        // A ClinVar hit keeps its own classification.
        assert_eq!(
            gate(
                "BRCA1",
                &any,
                &k("chr17", 1),
                false,
                Some("start_lost"),
                Some(true)
            ),
            Ok(None)
        );
    }

    #[test]
    fn the_floors_of_the_header() {
        let l = |s: &str| vec![s.to_owned(), "#CHROM".to_owned()];
        let f = ClinicalFloor::read(&l(
            "##PGP_CALL_FLOOR=GQ=20,DP=5,HET_AB=0.25-0.75,HOM_AB=0.9",
        ))
        .unwrap();
        assert_eq!(f.call, Floor { gq: 20, dp: 5 });
        assert_eq!((f.het_ab, f.hom_ab), ((0.25, 0.75), 0.9));
        assert!(ClinicalFloor::read(&l("##PGP_CALL_FLOOR=HOM_AB=0..9")).is_err());
    }
}
