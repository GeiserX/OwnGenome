use std::collections::{HashMap, HashSet};
use std::path::Path;

use pycompat::json::{self, Value};

use super::{Ctx, get, list, obj, origin, put, s, same_diplotype, section, site_variant, text};
use crate::rules::{MAX_TEXT, clean_text, drug_ok, fact_id, gene_ok, term_ok};

/// The PGx calls of steps 07, 27, 32 and 36 (summary.json's `cpic` and
/// `cyp2d6`), with PharmCAT's CPIC and DPWG guidance for the called
/// diplotype.
pub(super) fn pgx_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(cpic) = section(summary, "cpic") else {
        return;
    };
    let report_path = get(summary, &["sections", "pharmcat"])
        .and_then(|p| text(p, &["source"]))
        .map(|p| dir.join(p));
    let report = report_path
        .as_ref()
        .and_then(|p| std::fs::read_to_string(p).ok())
        .and_then(|t| json::loads(&t).ok());
    let (calls, mut guidance) = match &report {
        Some(r) => (
            match og_pgx::report::parse_genes(r) {
                og_pgx::report::Parsed::Ok(c) => c,
                _ => Vec::new(),
            },
            og_pgx::guidance::drug_guidance(r),
        ),
        None => (Vec::new(), Default::default()),
    };
    // An outside call step 27 did not confirm (its row says not called)
    // also withdraws the guidance PharmCAT chose with it for another gene.
    let withdrawn: std::collections::BTreeSet<String> = calls
        .iter()
        .filter(|c| {
            c.outside
                && c.called
                && list(cpic, &["genes"]).iter().any(|r| {
                    text(r, &["gene"]) == Some(c.gene.as_str())
                        && text(r, &["status"]) == Some("not called")
                })
        })
        .map(|c| c.gene.clone())
        .collect();
    og_pgx::guidance::withdraw_dependent(&mut guidance, &withdrawn);
    let pharmcat = section(summary, "pharmcat")
        .and_then(|d| text(d, &["version"]))
        .unwrap_or("unknown version")
        .to_owned();
    let low_gq: Vec<(String, String)> = section(summary, "pypgx")
        .map(|d| {
            list(d, &["low_gq"])
                .iter()
                .filter_map(|x| {
                    Some((
                        text(x, &["gene"])?.to_owned(),
                        text(x, &["weakest"])?.to_owned(),
                    ))
                })
                .collect()
        })
        .unwrap_or_default();
    // The genes PharmCAT and pypgx (step 32) both called with different
    // diplotypes, with pypgx's call and its non-normal copy-number call:
    // PharmCAT's call and guidance for them are not confirmed.
    let disagree: HashMap<String, String> = section(summary, "pypgx")
        .map(|d| {
            list(d, &["comparison", "conflict_genes"])
                .iter()
                .filter_map(|x| {
                    let gene = text(x, &["gene"])?;
                    let pg = text(x, &["pypgx"]).unwrap_or("no call");
                    let cnv = og_pgx::tables::PypgxCall {
                        cnv: text(d, &["cnv_call", gene]).unwrap_or_default().to_owned(),
                        ..Default::default()
                    };
                    let cnv = cnv
                        .structural()
                        .map_or(String::new(), |c| format!(" (copy-number call {c})"));
                    Some((
                        gene.to_owned(),
                        format!("pypgx (step 32) called {gene} {pg}{cnv}"),
                    ))
                })
                .collect()
        })
        .unwrap_or_default();
    for row in list(cpic, &["genes"]) {
        let Some(gene) = text(row, &["gene"]) else {
            continue;
        };
        if gene.starts_with("HLA-") || !gene_ok(gene) {
            continue; // HLA comes from T1K (hla_facts)
        }
        let status = text(row, &["status"]).unwrap_or_default();
        let mut diplotype = text(row, &["diplotype"]).unwrap_or_default().to_owned();
        let mut phenotype = text(row, &["phenotype"]).unwrap_or_default().to_owned();
        let mut tools = vec![s("PharmCAT")];
        // Step 36's agreed or probable call stands in for PharmCAT's.
        let mut step36 = false;
        let (mut conf, mut basis) = if gene == "CYP2D6" {
            // High only when two callers agree (below).
            (
                if ctx.vcf_only { "low" } else { "medium" },
                if ctx.vcf_only {
                    "CYP2D6 from a VCF: copy number and hybrids are not seen".to_owned()
                } else {
                    format!(
                        "PharmCAT {pharmcat}; not confirmed by two read-level callers that agree"
                    )
                },
            )
        } else {
            ("high", format!("PharmCAT {pharmcat} on the genome's calls"))
        };
        if gene == "CYP2D6" {
            let cyp = get(summary, &["cyp2d6"]);
            let consensus = cyp.and_then(|c| text(c, &["consensus", "result"]));
            let passed = cyp.and_then(|c| get(c, &["consensus", "passed_to_pharmcat"]))
                == Some(&Value::Bool(true));
            let probable = cyp
                .and_then(|c| get(c, &["probable"]))
                .filter(|p| matches!(p, Value::Object(_)));
            // Step 36 handed the agreed call to PharmCAT, or PharmCAT's own
            // call is the one the two read-level callers agree on.
            if let Some(c) = consensus
                && cyp.and_then(|c| get(c, &["agree"])) == Some(&Value::Bool(true))
                && ((passed && matches!(status, "not called" | "ambiguous"))
                    || (status != "not called" && same_diplotype(&diplotype, c)))
            {
                let reason = cyp
                    .and_then(|c| text(c, &["consensus", "reason"]))
                    .unwrap_or("two callers agree");
                if !ctx.vcf_only {
                    (conf, basis) = ("high", reason.to_owned());
                }
                tools.extend([s("pypgx"), s("Cyrius")]);
                step36 = true;
                if status == "not called" || status == "ambiguous" {
                    diplotype = c.to_owned();
                    phenotype.clear();
                }
            } else if status == "not called"
                && let Some(p) = probable
            {
                let pypgx = section(summary, "pypgx");
                let supported = og_summary::collect::pgx::verified_cyp2d6_evidence(
                    pypgx.and_then(|d| text(d, &["depth_check", "status"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "defining_filter"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "quality"])),
                );
                let called = text(p, &["diplotype"]).unwrap_or_default();
                let named = text(p, &["phenotype"]);
                if !supported
                    || !cyp
                        .and_then(|c| text(c, &["calls", "pypgx"]))
                        .is_some_and(|d| same_diplotype(d, called))
                    || named.is_none()
                    || named != og_steps::pypgx_summary::cyp2d6_phenotype(called)
                {
                    let source = dir.join(format!("pypgx/{sample}_pypgx_summary.tsv"));
                    let current = source.to_str().is_some_and(|path| {
                        use og_summary::collect::pgx::{Pypgx, verified_cyp2d6_evidence};
                        Pypgx::read(path, sample).is_ok_and(|row| {
                            same_diplotype(&row.cyp2d6, called)
                                && row.cyp2d6_evidence.is_some_and(|[_, filter, quality]| {
                                    verified_cyp2d6_evidence(
                                        row.depth_check
                                            .as_ref()
                                            .and_then(|depth| depth.get("status"))
                                            .map(String::as_str),
                                        Some(&filter),
                                        Some(&quality),
                                    )
                                })
                        })
                    });
                    let recovery = if current {
                        "the saved probable PyPGx call lacks verified CYP2D6 evidence. Regenerate the summary"
                    } else {
                        "the saved probable PyPGx call lacks verified CYP2D6 evidence. Rerun step 32 with the updated caller, then regenerate the summary"
                    };
                    ctx.leave_out(gene, gene, recovery);
                    continue;
                }
                diplotype = called.to_owned();
                phenotype = named.unwrap_or_default().to_owned();
                let label = text(p, &["label"]).unwrap_or("probable, one caller");
                (conf, basis) = (
                    if ctx.vcf_only { "low" } else { "medium" },
                    label.to_owned(),
                );
                tools = vec![s("pypgx")];
                step36 = true;
            } else if status == "not called" {
                continue;
            }
        } else if status == "not called" {
            continue;
        }
        // Step 27 marks a gene ambiguous when its possible diplotypes have
        // different phenotypes: no single result, so no call goes in, and
        // the gene is partial.
        if status == "ambiguous" && !step36 {
            ctx.leave_out(
                gene,
                &format!("{gene} {diplotype}"),
                "PharmCAT could not tell its possible diplotypes apart, and their phenotypes differ",
            );
            continue;
        }
        // Step 27 marks a called gene incomplete when its call rests on
        // positions PharmCAT never read and its phenotype names no changed
        // function: a normal call there is not proven, so no call goes in,
        // as for an ambiguous gene, and the gene is partial.
        if status == "incomplete" {
            ctx.leave_out(
                gene,
                &format!("{gene} {diplotype}"),
                "PharmCAT never read a position that defines one of its alleles, so its call is not proven",
            );
            continue;
        }
        // A non-normal call keeps step 27's mark of the positions PharmCAT
        // never read on its phenotype. The fact keeps the phenotype without
        // it, at medium confidence, and the gene is partial.
        if let Some((base, rest)) = phenotype.split_once(" [incomplete: positions not read: ") {
            let unread = rest.trim_end_matches(']').to_owned();
            phenotype = base.to_owned();
            (conf, basis) = (
                "medium",
                format!("PharmCAT never read a defining position: {unread}"),
            );
            // The call stays in the file, so its coverage note names the
            // position, not a call left out.
            ctx.warn(format!("{gene}: PharmCAT never read {unread}"));
            ctx.left_out.push((
                gene.to_owned(),
                format!("PharmCAT never read {unread}, which defines an allele of {gene}, so the call may hide that allele"),
            ));
        }
        if let Some((_, weakest)) = low_gq.iter().find(|(g, _)| g == gene)
            && conf == "high"
        {
            (conf, basis) = (
                "medium",
                format!("a defining site has a low genotype quality: {weakest}"),
            );
        }
        // The second caller disagrees: not high, and the basis says so.
        let disagreement = disagree.get(gene).map(|pg| {
            format!("{pg}, a different diplotype: the two callers disagree, so this call is not confirmed")
        });
        if let Some(d) = &disagreement {
            if conf == "high" {
                conf = "medium";
            }
            basis = format!("{basis}; {d}");
        }
        // genomics.md 2.2 rule 1: a call without variants[] carries its own
        // call_state; a one-site gene also cites its site.
        let call_state = pgx_call_state(gene, &diplotype);
        let site = ctx.panels.pgx_site(gene).cloned();
        let shown = single_site(&diplotype);
        let mut variants = Vec::new();
        if let Some(site) = &site
            && let Some(bases) = shown.strip_prefix(&format!("{} ", site.rsid))
            && bases
                .split('/')
                .all(|b| !b.is_empty() && b.bytes().all(|x| b"ACGT".contains(&x)))
        {
            // An uncited site leaves the call standing and its gene partial.
            match site_variant(ctx, site, "called", bases) {
                Ok(v) => variants.push(v),
                Err(e) => ctx.leave_out(
                    gene,
                    &format!("{gene} site {}", site.rsid),
                    &format!("no VRS identifier ({e})"),
                ),
            }
        }
        let mut value = obj([]);
        if term_ok(&shown, Some(gene)) {
            put(&mut value, "diplotype", s(&shown));
        } else if !shown.is_empty() {
            ctx.warn(format!(
                "{gene}: diplotype {shown:?} left out, not a term OwnHealth reads"
            ));
        }
        // PharmCAT's placeholders say it named no phenotype, so the word is
        // left out, never counted as a finding; value.call_state stays.
        if PHENOTYPE_PLACEHOLDERS.contains(&phenotype.trim().to_lowercase().as_str()) {
            phenotype.clear();
        }
        let pheno_ok = term_ok(&phenotype, Some(gene));
        if pheno_ok {
            put(&mut value, "phenotype", s(&phenotype));
        } else if !phenotype.is_empty() {
            ctx.warn(format!(
                "{gene}: phenotype {phenotype:?} left out, not a term OwnHealth reads"
            ));
        }
        put(&mut value, "call_state", s(call_state));
        // PharmCAT's guidance for the diplotype it called, only when that
        // is the call this fact holds: none for a CYP2D6 call PharmCAT did
        // not make, and none from an outside call step 27 did not confirm.
        let mut dg = Vec::new();
        let mut seen = HashSet::new();
        let mut omitted = HashSet::new();
        let mut guidance_limits = Vec::new();
        let held = diplotype.split(" (1 of ").next().unwrap_or_default();
        if let Some(call) = calls.iter().find(|c| {
            c.gene == gene
                && c.called
                && !c.ambiguous()
                && !(c.outside && status == "not called")
                && same_diplotype(&c.labels[0], held)
        }) && let Some(entries) = guidance.get(gene)
        {
            let matching = og_pgx::guidance::matching(call, entries);
            for g in &matching.common {
                let src = match g.source {
                    og_pgx::guidance::Source::Cpic => "CPIC",
                    og_pgx::guidance::Source::Dpwg => "DPWG",
                    _ => continue,
                };
                let drug = g.drug.to_lowercase();
                if !drug_ok(&drug)
                    || !seen.insert((
                        drug.clone(),
                        src,
                        g.class.as_str(),
                        g.population.as_str(),
                        g.rec.as_str(),
                    ))
                {
                    continue;
                }
                if matching.unscoped_conflict(g) {
                    if omitted.insert((drug.clone(), src)) {
                        let note = format!(
                            "{src} guidance for {drug} has conflicting recommendations without full population or indication labels. See the PharmCAT report and the current guideline."
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                    }
                    continue;
                }
                let class = if g.class.trim().is_empty() {
                    "not rated"
                } else {
                    g.class.trim()
                };
                let mut o = obj([("drug", s(&drug)), ("source", s(src)), ("level", s(class))]);
                if pheno_ok {
                    put(&mut o, "phenotype", s(&phenotype));
                }
                let recommendation = match (g.population.as_str(), g.rec.trim()) {
                    ("", rec) => rec.to_owned(),
                    (scope, "") => format!("Population or indication: {scope}."),
                    (scope, rec) => format!("{scope}: {rec}"),
                };
                // Guidance that rests on a call pypgx does not confirm.
                let recommendation = match disagree.get(gene) {
                    Some(pg) => format!(
                        "Not confirmed: {pg}, not PharmCAT's diplotype; confirm {gene} with a clinical test first. {recommendation}"
                    ),
                    None => recommendation,
                };
                if !recommendation.is_empty() {
                    if recommendation.chars().count() <= MAX_TEXT {
                        put(&mut o, "recommendation", s(&clean_text(&recommendation)));
                    } else {
                        let note = format!(
                            "{src} guidance for {drug} exceeds the export's text limit. See the PharmCAT report for the full recommendation."
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                        continue;
                    }
                }
                dg.push(o);
            }
            for g in matching.varying {
                let src = match g.source {
                    og_pgx::guidance::Source::Cpic => "CPIC",
                    og_pgx::guidance::Source::Dpwg => "DPWG",
                    _ => continue,
                };
                let drug = g.drug.to_lowercase();
                if drug_ok(&drug) && omitted.insert((drug, src)) {
                    let note = og_pgx::guidance::varying_guidance_note(g);
                    ctx.warn(format!("{gene}: {note}"));
                    guidance_limits.push(s(&note));
                }
            }
        }
        let on_cpic = ctx.panels.cpic.iter().any(|g| g == gene);
        let (level, native) = if on_cpic {
            ("E1", "CPIC guideline gene")
        } else {
            ("E2", "PharmCAT call; no CPIC guideline for this gene")
        };
        let what = [shown.as_str(), phenotype.as_str()]
            .iter()
            .filter(|x| !x.is_empty())
            .copied()
            .collect::<Vec<_>>()
            .join(": ");
        let mut fact = obj([
            ("id", s(&fact_id("pgx", gene, gene))),
            ("category", s("pgx")),
            ("gene", s(gene)),
        ]);
        if !variants.is_empty() {
            put(&mut fact, "variants", Value::Array(variants));
        }
        put(&mut fact, "value", value);
        put(
            &mut fact,
            "summary",
            s(&clean_text(&format!("{gene} {what}."))),
        );
        if !dg.is_empty() {
            put(&mut fact, "drug_guidance", Value::Array(dg));
        }
        if let Some(pg) = disagree.get(gene) {
            guidance_limits.insert(0, s(&clean_text(&format!(
                "{pg}, a different diplotype. PharmCAT's call and its drug guidance are not confirmed: confirm {gene} with a clinical test before acting on it."
            ))));
        }
        if !guidance_limits.is_empty() {
            put(&mut fact, "limitations", Value::Array(guidance_limits));
        }
        put(
            &mut fact,
            "evidence",
            obj([
                ("level", s(level)),
                ("native", s(native)),
                ("tools", Value::Array(tools)),
            ]),
        );
        put(
            &mut fact,
            "confidence",
            obj([("level", s(conf)), ("basis", s(&clean_text(&basis)))]),
        );
        put(&mut fact, "sensitivity", obj([("level", s("normal"))]));
        put(&mut fact, "origin", origin(summary, "cpic", "27"));
        ctx.push(fact);
    }
}

/// The phenotypes PharmCAT writes when it names none.
const PHENOTYPE_PLACEHOLDERS: &[&str] = &[
    "n/a",
    "no result",
    "indeterminate",
    "unclassified",
    "no phenotype assigned",
];

/// The call_state of a star-allele call: `ref` when every allele is the
/// gene's reference allele as PharmCAT names it (`*1`, `Reference`, `B
/// (reference)`, `rsN reference (X)`, CYP2C19 `*38`, NAT2 `*4`, and CFTR's
/// `No CPIC variants found`: PharmCAT read its sites and found none of the
/// variants CPIC names), `no_call`
/// when an allele is unknown, else `alt`.
pub fn pgx_call_state(gene: &str, diplotype: &str) -> &'static str {
    let alleles: Vec<&str> = diplotype.split('/').map(str::trim).collect();
    let unknown = |a: &str| {
        a.is_empty() || a == "?" || matches!(a.to_lowercase().as_str(), "unknown" | "indeterminate")
    };
    let reference = |a: &str| {
        a.to_lowercase().contains("reference")
            || matches!(a, "*1" | "*1A" | "*1.001")
            || (gene == "CYP2C19" && a == "*38")
            || (gene == "NAT2" && a == "*4")
            || a.eq_ignore_ascii_case("No CPIC variants found")
    };
    if alleles.iter().any(|a| unknown(a)) {
        "no_call"
    } else if alleles.iter().all(|a| reference(a)) {
        "ref"
    } else {
        "alt"
    }
}

/// PharmCAT's diplotype of a one-site gene, `rsN reference (X)/rsN variant
/// (Y)`, as `rsN X/Y`, a term OwnHealth reads; any other diplotype unchanged.
fn single_site(diplotype: &str) -> String {
    let half = |h: &str| -> Option<(String, String)> {
        let (rs, rest) = h.trim().split_once(' ')?;
        let base = rest.trim().strip_suffix(')')?.rsplit_once('(')?.1;
        let ok = rs.len() > 2
            && rs.starts_with("rs")
            && rs[2..].bytes().all(|b| b.is_ascii_digit())
            && !base.is_empty()
            && base.bytes().all(|b| b"ACGT".contains(&b));
        ok.then(|| (rs.to_owned(), base.to_owned()))
    };
    match diplotype.split_once('/').map(|(a, b)| (half(a), half(b))) {
        Some((Some((rs, a)), Some((rs2, b)))) if rs == rs2 => format!("{rs} {a}/{b}"),
        _ => diplotype.to_owned(),
    }
}
