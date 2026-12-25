use std::collections::{HashMap, HashSet};
use std::path::Path;

use pycompat::json::{self, Value};

use super::{
    Ctx, get, list, obj, old_report, origin, put, s, same_diplotype, section, site_variant, text,
};
use crate::rules::{MAX_TEXT, clean_text, drug_ok, fact_id, gene_ok, sha256_hex, term_ok};

/// The PGx calls of steps 07, 27, 32 and 36 (summary.json's `cpic` and
/// `cyp2d6`), with PharmCAT's CPIC and DPWG guidance for the called
/// diplotype.
pub(super) fn pgx_facts(ctx: &mut Ctx<'_>, sample: &str, dir: &Path, summary: &Value) {
    let Some(cpic) = section(summary, "cpic") else {
        return;
    };
    if let Some(why) = old_report(summary) {
        ctx.warn(why.to_owned());
        return;
    }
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
    let mut withdrawn = withdrawn;
    // A PharmCAT CYP2D6 call that step 36 contradicts is left out below, so
    // the guidance PharmCAT chose with it for another gene (amitriptyline
    // under CYP2C19 names CYP2D6 too) goes with it.
    let cyp = get(summary, &["cyp2d6"]);
    let consensus = cyp.and_then(|c| text(c, &["consensus", "result"]));
    if list(cpic, &["genes"]).iter().any(|r| {
        let status = text(r, &["status"]).unwrap_or_default();
        let diplotype = text(r, &["diplotype"]).unwrap_or_default();
        text(r, &["gene"]) == Some("CYP2D6")
            && status != "not called"
            && agreed_consensus(cyp, status, diplotype).is_none()
            && cyp2d6_conflict(cyp, consensus, diplotype).is_some()
    }) {
        withdrawn.insert("CYP2D6".to_owned());
    }
    og_pgx::guidance::withdraw_dependent(&mut guidance, &withdrawn);
    let pharmcat = section(summary, "pharmcat")
        .and_then(|d| text(d, &["version"]))
        .unwrap_or("unknown version")
        .to_owned();
    // What the summary says about the calls PharmCAT's report was made from.
    let made_from = section(summary, "pharmcat").and_then(|d| text(d, &["origin"]));
    if let Some(note) = made_from {
        ctx.warn(note.to_owned());
    }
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
    // The calls as step 27 reads them: an outside call it did not confirm is
    // not called, and a gene PharmCAT left Indeterminate has the phenotype
    // its drug annotations give. A recommendation for several genes together
    // is checked against these (og_pgx::guidance::unresolved_co_genes_held).
    let mut step27_calls = calls.clone();
    for c in &mut step27_calls {
        let not_called = list(cpic, &["genes"]).iter().any(|row| {
            text(row, &["gene"]) == Some(c.gene.as_str())
                && text(row, &["status"]) == Some("not called")
        });
        if c.outside && not_called {
            c.called = false;
        }
        if let Some(p) = og_pgx::guidance::drug_level_phenotype(c, &guidance) {
            c.phenotype = p;
        }
    }
    // An outside call of another gene in a combined recommendation gets the
    // same current step 36 checks as that gene's own fact (the CYP2D6 block
    // above, hla_facts): step 36 still passes it on with this genotype, and
    // the saved summary still stands behind it.
    let co_held = outside_calls_held(sample, dir, summary, &calls);
    // The genes PharmCAT and pypgx (step 32) both called with different
    // diplotypes: PharmCAT's call and guidance for them are not confirmed,
    // unless both phenotypes are normal without a copy-number change.
    // A disagreement is a warning, so it stays when pypgx's call is from an
    // earlier run: step 27 read that call for its own table.
    let disagree: HashMap<String, Disagree> = og_summary::pgx_disagreement::disagreements(summary)
        .into_iter()
        .map(|d| {
            let cnv = text(summary, &["sections", "pypgx", "data", "cnv_call", &d.gene]);
            (d.gene.clone(), Disagree::new(&d, cnv))
        })
        .collect();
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
        } else if ctx.vcf_only {
            // No reads: the depth and quality at the defining sites were
            // not checked here, as for a ClinVar hit.
            (
                "medium",
                format!(
                    "PharmCAT {pharmcat} on a VCF given as input; the reads were not checked here"
                ),
            )
        } else {
            ("high", format!("PharmCAT {pharmcat} on the genome's calls"))
        };
        if gene == "CYP2D6" {
            let cyp = get(summary, &["cyp2d6"]);
            let consensus = cyp.and_then(|c| text(c, &["consensus", "result"]));
            let probable = cyp
                .and_then(|c| get(c, &["probable"]))
                .filter(|p| matches!(p, Value::Object(_)));
            if let Some(c) = agreed_consensus(cyp, status, &diplotype) {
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
            } else if status != "not called"
                && let Some(why) = cyp2d6_conflict(cyp, consensus, &diplotype)
            {
                // PharmCAT has a call, but the two read-level callers of step
                // 36 disagree, or agree on another pair: PharmCAT's call (an
                // outside call step 07 read before step 36 changed) and its
                // guidance are not the genome's current CYP2D6 result.
                ctx.leave_out(gene, &format!("{gene} {diplotype}"), &why);
                continue;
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
        // Step 07 held an increased-risk MT-RNR1 allele back. The fact says so
        // in its sentence: no call, unconfirmed, and the gene is partial. A
        // coverage row alone would not do, as a reader that looks for the
        // facts of a drug's genes can take a partial gene without one for a
        // gene with no finding.
        let unclear = status == "unclear";
        if unclear {
            diplotype.clear();
            (conf, basis) = ("unconfirmed", phenotype.clone());
            ctx.warn(format!("{gene}: {phenotype}"));
            ctx.left_out.push((gene.to_owned(), phenotype.clone()));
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
        // Step 27 derives VKORC1's -1639 genotype itself when PharmCAT
        // names no phenotype (3.3 and later), and marks the phenotype. The
        // fact keeps the genotype as a term the importer reads and says in
        // its limitations that step 27 derived it.
        let derived = phenotype
            .strip_suffix(&format!(" [{}]", og_pgx::report::VKORC1_DERIVED_NOTE))
            .map(str::to_owned);
        if let Some(base) = &derived {
            phenotype.clone_from(base);
        }
        if gene == "VKORC1"
            && let Some(term) = vkorc1_term(&phenotype)
        {
            phenotype = term;
        }
        if let Some((_, weakest)) = low_gq.iter().find(|(g, _)| g == gene)
            && conf == "high"
        {
            (conf, basis) = (
                "medium",
                format!("a defining site has a low genotype quality: {weakest}"),
            );
        }
        // Step 27 gives a gene PharmCAT left Indeterminate the phenotype its
        // drug annotations agree on, with a note. The fact keeps the
        // phenotype without the note, which goes in the basis, at medium
        // confidence at most: the gene-level call was Indeterminate.
        let note = format!(" [{}]", og_pgx::guidance::INDETERMINATE_NOTE);
        if let Some(base) = phenotype.strip_suffix(&note) {
            phenotype = base.to_owned();
            if conf == "high" {
                conf = "medium";
            }
            basis = format!("{basis}; {}", og_pgx::guidance::INDETERMINATE_NOTE);
        }
        // The second caller disagrees: not high, and the basis says so.
        let own = disagree.get(gene);
        if let Some(d) = own {
            if conf == "high" {
                conf = "medium";
            }
            basis = format!("{basis}; {}", d.basis);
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
        let pheno_ok = !unclear && term_ok(&phenotype, Some(gene));
        if unclear {
            // The sentence is no phenotype: it is the summary.
        } else if pheno_ok {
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
        let mut omitted = HashSet::new();
        let mut guidance_limits = Vec::new();
        if derived.is_some() {
            guidance_limits.push(s(VKORC1_DERIVED_LIMIT));
        }
        // PharmCAT's notes on a drug (the HLA-B*15:02 prerequisite of the
        // CYP2C9 phenytoin dose) go with its recommendation; one that does not
        // fit there, or a drug whose guidance is left out, keeps them here,
        // each once per drug.
        let mut noted = HashSet::new();
        let mut note_limits = |limits: &mut Vec<Value>, drug: &str, notes: &[&str]| {
            for n in notes {
                if noted.insert((drug.to_owned(), (*n).to_owned())) {
                    limits.extend(note_entries(drug, n).iter().map(|t| s(&clean_text(t))));
                }
            }
        };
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
            for (g, unresolved) in matching.common_rows(&step27_calls, &co_held) {
                let src = match g.source {
                    og_pgx::guidance::Source::Cpic => "CPIC",
                    og_pgx::guidance::Source::Dpwg => "DPWG",
                    _ => continue,
                };
                let drug = g.drug.to_lowercase();
                if !drug_ok(&drug) {
                    continue;
                }
                let notes = og_pgx::guidance::drug_notes(entries, &g.drug);
                if !unresolved.is_empty() {
                    if omitted.insert((drug.clone(), src)) {
                        let note = format!(
                            "{src} guidance for {drug} is for a combined genotype and also depends on {}. See the PharmCAT report.",
                            unresolved.join("; ")
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                        note_limits(&mut guidance_limits, &drug, &notes);
                    }
                    continue;
                }
                if matching.unscoped_conflict(g) {
                    if omitted.insert((drug.clone(), src)) {
                        let note = format!(
                            "{src} guidance for {drug} has conflicting recommendations without full population or indication labels. See the PharmCAT report and the current guideline."
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                        note_limits(&mut guidance_limits, &drug, &notes);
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
                // Guidance that rests on a call pypgx does not confirm, of this
                // gene or of another one the recommendation is for.
                let in_doubt: String = std::iter::once(gene)
                    .chain(g.co_genes.iter().map(|co| co.gene.as_str()))
                    .filter_map(|gene| disagree.get(gene)?.guidance.as_deref())
                    .collect();
                let recommendation = format!("{in_doubt}{recommendation}");
                let with_notes = notes.iter().fold(recommendation.clone(), |r, n| {
                    format!("{r} PharmCAT note: {n}").trim_start().to_owned()
                });
                if with_notes.chars().count() <= MAX_TEXT {
                    if !with_notes.is_empty() {
                        put(&mut o, "recommendation", s(&clean_text(&with_notes)));
                    }
                } else if recommendation.chars().count() <= MAX_TEXT {
                    put(&mut o, "recommendation", s(&clean_text(&recommendation)));
                    note_limits(&mut guidance_limits, &drug, &notes);
                } else {
                    let note = format!(
                        "{src} guidance for {drug} exceeds the export's text limit. See the PharmCAT report for the full recommendation."
                    );
                    ctx.warn(format!("{gene}: {note}"));
                    guidance_limits.push(s(&note));
                    note_limits(&mut guidance_limits, &drug, &notes);
                    continue;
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
                if drug_ok(&drug) && omitted.insert((drug.clone(), src)) {
                    let note = og_pgx::guidance::varying_guidance_note(g);
                    ctx.warn(format!("{gene}: {note}"));
                    guidance_limits.push(s(&note));
                    let notes = og_pgx::guidance::drug_notes(entries, &g.drug);
                    note_limits(&mut guidance_limits, &drug, &notes);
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
            s(&clean_text(&if unclear {
                format!("{gene}: {phenotype}")
            } else {
                format!("{gene} {what}.")
            })),
        );
        if !dg.is_empty() {
            put(&mut fact, "drug_guidance", Value::Array(dg));
        }
        if let Some(note) = made_from
            && !step36
        {
            guidance_limits.push(s(note));
        }
        if let Some(limit) = own.and_then(|d| d.limit.as_deref()) {
            guidance_limits.insert(0, s(&clean_text(limit)));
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

/// What the export says of a gene PharmCAT and pypgx called differently.
struct Disagree {
    basis: String,
    /// The start of each recommendation that rests on the call, and the
    /// limitation of the gene's fact; `None` when both phenotypes are normal.
    guidance: Option<String>,
    limit: Option<String>,
}

impl Disagree {
    /// `cnv` is pypgx's current copy-number call. A disagreement of an
    /// earlier comparison names no diplotype: pypgx's current one may differ.
    fn new(d: &og_summary::pgx_disagreement::Disagreement, cnv: Option<&str>) -> Disagree {
        let gene = &d.gene;
        let limit = "PharmCAT's call and its drug guidance are not confirmed: confirm";
        let Some(pg) = &d.pypgx else {
            let said = format!(
                "step 27 compared an earlier pypgx (step 32) call of {gene}, which was not PharmCAT's diplotype"
            );
            return Disagree {
                basis: format!("{said}: this call is not confirmed; run step 27 again"),
                guidance: Some(format!(
                    "Not confirmed: {said}; run step 27 again, and confirm {gene} with a clinical test first. "
                )),
                limit: Some(format!(
                    "{said}. Run step 27 again. {limit} {gene} with a clinical test before acting on it."
                )),
            };
        };
        let cnv = og_pgx::tables::PypgxCall {
            cnv: cnv.unwrap_or_default().to_owned(),
            ..Default::default()
        };
        let cnv = cnv
            .structural()
            .map_or(String::new(), |c| format!(" (copy-number call {c})"));
        let said = format!("pypgx (step 32) called {gene} {pg}{cnv}");
        if d.both_normal {
            return Disagree {
                basis: format!("{said}, a different diplotype; both phenotypes are normal"),
                guidance: None,
                limit: None,
            };
        }
        Disagree {
            basis: format!(
                "{said}, a different diplotype: the two callers disagree, so this call is not confirmed"
            ),
            guidance: Some(format!(
                "Not confirmed: {said}, not PharmCAT's diplotype; confirm {gene} with a clinical test first. "
            )),
            limit: Some(format!(
                "{said}, a different diplotype. {limit} {gene} with a clinical test before acting on it."
            )),
        }
    }
}

/// The limitation of a VKORC1 fact whose genotype step 27 derived.
const VKORC1_DERIVED_LIMIT: &str = "PharmCAT 3.3 and later assign VKORC1 no phenotype. Step 27 derived the -1639 genotype from the called rs9923231 genotype.";

/// A VKORC1 `-1639 GG`, `GA`, `AG` or `AA` phenotype spelled as a term the
/// importer reads: `-1639 G/G`, `-1639 G/A` or `-1639 A/A`. PharmCAT 3.1 and
/// 3.2 write `AG` where step 27 writes `GA`; both are one genotype and get
/// one term.
fn vkorc1_term(phenotype: &str) -> Option<String> {
    let term = match phenotype.strip_prefix("-1639 ")? {
        "GG" => "-1639 G/G",
        "GA" | "AG" => "-1639 G/A",
        "AA" => "-1639 A/A",
        _ => return None,
    };
    Some(term.to_owned())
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
/// gene's reference allele as PharmCAT 3.4.0 names it (`*1`, `Reference`, `B
/// (reference)`, `rsN reference (X)`, CYP2C19 `*38` (its `*1` carries
/// c.991A>G), and CFTR's `ivacaftor non-responsive CFTR sequence`, or `No
/// CPIC variants found` from older PharmCAT), `no_call` when an allele is
/// unknown, else `alt`. NAT2's reference is `*1`; its `*4` carries rs1208 A.
pub fn pgx_call_state(gene: &str, diplotype: &str) -> &'static str {
    let alleles: Vec<&str> = diplotype.split('/').map(str::trim).collect();
    let unknown = |a: &str| {
        a.is_empty() || a == "?" || matches!(a.to_lowercase().as_str(), "unknown" | "indeterminate")
    };
    let reference = |a: &str| {
        if gene == "CYP2C19" {
            return a == "*38";
        }
        a.to_lowercase().contains("reference")
            || matches!(a, "*1" | "*1A" | "*1.001")
            || (gene == "CFTR" && a.eq_ignore_ascii_case("ivacaftor non-responsive CFTR sequence"))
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

/// Why PharmCAT's CYP2D6 call `called` stands against step 36: Cyrius and
/// PyPGx disagree, or they agree on another diplotype. `None` when step 36
/// has no usable verdict (one caller missing, or a consensus withheld as
/// indeterminate), which leaves PharmCAT's call unconfirmed.
fn cyp2d6_conflict(cyp: Option<&Value>, consensus: Option<&str>, called: &str) -> Option<String> {
    match cyp.and_then(|c| get(c, &["agree"])) {
        Some(Value::Bool(false)) => Some(
            "Cyrius and PyPGx disagree on CYP2D6, so neither PharmCAT's call nor its drug guidance is confirmed"
                .to_owned(),
        ),
        Some(Value::Bool(true)) => consensus
            .filter(|c| c.contains('/') && !same_cyp2d6(called, c))
            .map(|c| {
                format!(
                    "Cyrius and PyPGx agree on {c} instead. Rerun step 07 with step 36's consensus, then regenerate the summary"
                )
            }),
        _ => None,
    }
}

/// Step 36's agreed CYP2D6 call when it stands for PharmCAT's row: step 36
/// handed it to PharmCAT and PharmCAT made no single call, or PharmCAT's own
/// call is the one the two read-level callers agree on.
fn agreed_consensus<'a>(cyp: Option<&'a Value>, status: &str, diplotype: &str) -> Option<&'a str> {
    let c = cyp.and_then(|c| text(c, &["consensus", "result"]))?;
    let passed =
        cyp.and_then(|c| get(c, &["consensus", "passed_to_pharmcat"])) == Some(&Value::Bool(true));
    (cyp.and_then(|c| get(c, &["agree"])) == Some(&Value::Bool(true))
        && ((passed && matches!(status, "not called" | "ambiguous"))
            || (status != "not called" && same_cyp2d6(diplotype, c))))
    .then_some(c)
}

/// Two CYP2D6 diplotypes are the same call, also when one spells a tandem
/// copy as `*36x2+*10` and the other as `*36+*36+*10` (step 36's rule).
fn same_cyp2d6(a: &str, b: &str) -> bool {
    og_steps::pgx_rules::same_diplotype(a, b)
}

/// PharmCAT's note on `drug` as limitation texts. The importer takes at most
/// [`MAX_TEXT`] characters in each, so a longer note is split between words
/// into numbered parts, and none of it is lost.
fn note_entries(drug: &str, note: &str) -> Vec<String> {
    let whole = format!("{drug}: PharmCAT note: {note}");
    if whole.chars().count() <= MAX_TEXT {
        return vec![whole];
    }
    let label = |i: usize, n: usize| format!("{drug}: PharmCAT note (part {i} of {n}): ");
    let room = MAX_TEXT - label(999, 999).chars().count();
    let (mut parts, mut rest) = (Vec::new(), note.trim());
    while let Some((end, _)) = rest.char_indices().nth(room) {
        let cut = rest[..end].rfind(' ').filter(|i| *i > 0).unwrap_or(end);
        parts.push(rest[..cut].trim_end());
        rest = rest[cut..].trim_start();
    }
    parts.push(rest);
    let n = parts.len();
    parts
        .iter()
        .enumerate()
        .map(|(i, p)| format!("{}{p}", label(i + 1, n)))
        .collect()
}

/// Each outside call (step 36) in `calls` that the current step 36 table or
/// the saved summary does not support, with why.
fn outside_calls_held(
    sample: &str,
    dir: &Path,
    summary: &Value,
    calls: &[og_pgx::report::GeneCall],
) -> HashMap<String, String> {
    let mut held = HashMap::new();
    let outside: Vec<&og_pgx::report::GeneCall> =
        calls.iter().filter(|c| c.step36_outside()).collect();
    if outside.is_empty() {
        return held;
    }
    let path = dir.join(format!("pgx_consensus/{sample}_pgx_consensus.tsv"));
    let table = std::fs::read_to_string(&path).ok().and_then(|contents| {
        og_pgx::tables::parse_consensus(&contents)
            .ok()
            .map(|rows| (rows, sha256_hex(contents.as_bytes())))
    });
    let Some((rows, digest)) = table else {
        for c in outside {
            held.insert(
                c.gene.clone(),
                "cannot be checked: step 36's consensus table is missing or unreadable".to_owned(),
            );
        }
        return held;
    };
    let mut current = calls.to_vec();
    for i in og_pgx::sections::unconfirm_outside(&mut current, &rows) {
        held.insert(
            calls[i].gene.clone(),
            "is not the one step 36 now passes on. Rerun step 07, then regenerate the summary"
                .to_owned(),
        );
    }
    let hla = section(summary, "hla");
    for c in outside {
        if held.contains_key(&c.gene) {
            continue;
        }
        let why = if c.gene == "CYP2D6" {
            let cyp = get(summary, &["cyp2d6"]);
            let agreed = cyp.and_then(|c| get(c, &["agree"])) == Some(&Value::Bool(true))
                && cyp.and_then(|c| get(c, &["consensus", "passed_to_pharmcat"]))
                    == Some(&Value::Bool(true))
                && cyp
                    .and_then(|c| text(c, &["consensus", "result"]))
                    .is_some_and(|r| c.labels.iter().any(|l| same_diplotype(l, r)));
            (!agreed).then(|| {
                "is not the agreed, passed-on call the saved summary holds. Regenerate the summary"
                    .to_owned()
            })
        } else if let Some(hla) = hla {
            if text(hla, &["step36_sha256"]).is_some_and(|saved| saved != digest) {
                Some(
                    "comes from a step 36 run other than the one the saved HLA summary read. Regenerate the summary"
                        .to_owned(),
                )
            } else if og_summary::collect::group_c::saved_t1k_rows_conflict(
                list(hla, &["loci"]),
                &c.gene,
            ) {
                Some("rests on saved T1K rows that conflict".to_owned())
            } else {
                let step36 = rows.iter().find(|row| row.gene == c.gene);
                super::hla::hla_support(
                    hla,
                    &c.gene,
                    step36,
                    true,
                    text(hla, &["step36_sha256"]) == Some(digest.as_str()),
                    super::hla::old_optitype(summary),
                    None,
                )
                .err()
                .map(|reason| format!("is unresolved because {reason}"))
            }
        } else {
            Some("has no saved HLA summary to check it against. Regenerate the summary".to_owned())
        };
        if let Some(why) = why {
            held.insert(c.gene.clone(), why);
        }
    }
    held
}
