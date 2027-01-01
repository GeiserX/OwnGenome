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
    og_pgx::guidance::strip_blocked_unscoped_messages(&mut guidance, &calls);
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
        if let Some(p) = og_pgx::guidance::drug_level_phenotype_for(c, &calls, &guidance) {
            c.phenotype = p;
        }
    }
    // Step 36's consensus table as it is on disk now. The saved summary's
    // CYP2D6 agreement and every outside call are checked against it: a
    // saved copy of a result proves nothing once its table is gone or says
    // something else.
    let table = step36_table(sample, dir);
    // An outside call of another gene in a combined recommendation gets the
    // same current step 36 checks as that gene's own fact (the CYP2D6 block
    // above, hla_facts): step 36 still passes it on with this genotype, and
    // the saved summary still stands behind it.
    let co_held = outside_calls_held(summary, &calls, table.as_ref());
    // The genes the saved summary lists in more than one row, with rows
    // that differ. Step 27 writes one row for a gene, so neither row can be
    // chosen over the other, whatever their order: the gene has no fact,
    // and no recommendation for several genes rests on it.
    let saved_rows = list(cpic, &["genes"]);
    let mut differ: HashSet<&str> = HashSet::new();
    for (i, row) in saved_rows.iter().enumerate() {
        let gene = text(row, &["gene"]);
        if gene.is_some()
            && saved_rows[..i]
                .iter()
                .any(|r| text(r, &["gene"]) == gene && r != row)
        {
            differ.extend(gene);
        }
    }
    // What holds a recommendation for several genes together, for each gene
    // of PharmCAT's report: its unverified outside call, or what the saved
    // summary's own row says of the gene when PharmCAT's report does not say
    // it (the row is gone, not called, has no single result, or marks
    // positions not read). The report and the summary are two copies of one
    // run, and a recommendation for a pair must hold in both.
    let mut joint_held: HashMap<String, String> = co_held
        .iter()
        .map(|(gene, why)| (gene.clone(), format!("whose {why}")))
        .collect();
    for c in &step27_calls {
        if !joint_held.contains_key(&c.gene)
            && let Some(why) = saved_row_state(cpic, c, &differ)
        {
            joint_held.insert(c.gene.clone(), why);
        }
    }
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
    let row_call_source_review = |row: &Value| match get(row, &["call_source"]) {
        None | Some(Value::Null) => None,
        Some(Value::Str(source)) => og_summary::collect::pgx::call_source_review(source),
        Some(_) => Some(og_summary::collect::pgx::UNKNOWN_SOURCE_REVIEW),
    };
    let row_reviews: HashMap<&str, &'static str> = saved_rows
        .iter()
        .filter_map(|r| Some((text(r, &["gene"])?, row_call_source_review(r)?)))
        .collect();
    let mut read: HashSet<&str> = HashSet::new();
    for row in saved_rows {
        let Some(gene) = text(row, &["gene"]) else {
            continue;
        };
        if gene.starts_with("HLA-") || !gene_ok(gene) {
            continue; // HLA comes from T1K (hla_facts)
        }
        // One fact for a gene: a repeated row adds none.
        if !read.insert(gene) {
            continue;
        }
        if differ.contains(gene) {
            ctx.leave_out(
                gene,
                gene,
                "the saved summary lists the gene in more than one row, and the rows differ. Regenerate the summary",
            );
            continue;
        }
        let status = text(row, &["status"]).unwrap_or_default();
        let mut diplotype = text(row, &["diplotype"]).unwrap_or_default().to_owned();
        let saved_phenotype = text(row, &["phenotype"]).unwrap_or_default();
        let mut phenotype = saved_phenotype.to_owned();
        // The gene's own outside call in PharmCAT's report, when the current
        // step 36 table or the saved summary does not stand behind it (the
        // table is missing, step 36 now withholds the gene or passes another
        // pair, or the saved summary no longer agrees). The same check holds
        // a combined recommendation under the other gene, so a fact that
        // rests on that call goes out with it: no confidence and no guidance
        // is set from a call nothing verifies. A fact from another source
        // (pypgx's probable CYP2D6 call, when step 27 gave PharmCAT none)
        // does not rest on it and keeps its own checks below.
        let held = co_held.get(gene);
        let mut tools = vec![s("PharmCAT")];
        // Step 36's agreed or probable call stands in for PharmCAT's.
        let mut step36 = false;
        // The fact holds the saved row's own result (PharmCAT's call), not
        // a call of step 36 that stands in for it.
        let mut from_row = true;
        // The positions PharmCAT never read under its own call of a pair
        // that stands in for the saved row.
        let mut replaced_unread: Option<String> = None;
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
            // The gene's call in PharmCAT's report as it is now. The saved
            // row is a copy of it, and a copy proves nothing by itself:
            // without the same call in the report (the report is missing
            // or unreadable, does not hold the gene, does not call it, or
            // gives another diplotype) the saved row may be an outside call
            // of an earlier step 36 run. A call whose source the report
            // does not give, or an outside call nothing verifies, is in
            // `held`.
            let own_call = calls.iter().find(|c| c.gene == gene);
            let not_in_report = report_gap(own_call, &diplotype);
            if let Some(c) = agreed_consensus(cyp, status, &diplotype) {
                // Before the saved agreement gives the call `high`, or stands
                // in for PharmCAT's: it is a saved copy, of the outside call
                // and of step 36's table. Both are checked as they are now.
                let handed_over = matches!(status, "not called" | "ambiguous");
                let unverified = agreement_unverified(table.as_ref(), c);
                // The report must give the call now: the saved row's own
                // call, or the agreed call that stands in for a row with
                // none. Step 36's table says what was handed to PharmCAT,
                // not that PharmCAT's report holds it: until step 07 has
                // run with it, the report is of another call or of none.
                let gap = if handed_over {
                    report_gap(own_call, c).map(|why| match own_call {
                        None => why.to_owned(),
                        Some(_) => format!(
                            "PharmCAT's report does not give the call the two callers agree on ({c}) now. Rerun step 07, then regenerate the summary"
                        ),
                    })
                } else {
                    not_in_report.map(str::to_owned)
                };
                let why = held
                    .map(|why| format!("its {why}"))
                    .or(gap)
                    // The agreed call stands in for PharmCAT's: it rests on
                    // the agreement alone. PharmCAT's own call from the VCF
                    // (the report gives it now, with `MATCHER` as its
                    // source) does not: it stays, without `high` (below).
                    .or_else(|| {
                        unverified.as_ref().filter(|_| handed_over).map(|why| {
                            format!("the agreement of the two callers in the saved summary {why}")
                        })
                    });
                if let Some(why) = why {
                    if own_call.is_some_and(|call| call.undocumented) {
                        ctx.leave_out(gene, gene, UNDOC_REPORT_LEAVE_OUT);
                    } else {
                        let shown = if handed_over { c } else { diplotype.as_str() };
                        ctx.leave_out(gene, &format!("{gene} {shown}"), &why);
                    }
                    continue;
                }
                if let Some(why) = unverified {
                    ctx.warn(format!(
                        "{gene}: the agreement of the two callers in the saved summary {why}"
                    ));
                } else {
                    let reason = cyp
                        .and_then(|c| text(c, &["consensus", "reason"]))
                        .unwrap_or("two callers agree");
                    if !ctx.vcf_only {
                        (conf, basis) = ("high", reason.to_owned());
                    }
                    tools.extend([s("pypgx"), s("Cyrius")]);
                    step36 = true;
                    if handed_over {
                        // The report's call of the agreed pair can be
                        // PharmCAT's own (`MATCHER`), on positions it never
                        // read. The fact then gets what a saved row with
                        // that mark gets: no fact when the phenotype names
                        // no changed function, and medium confidence with
                        // the positions named otherwise.
                        if let Some(call) = own_call.filter(|call| call.incomplete()) {
                            if call.status() == og_pgx::Status::Incomplete {
                                ctx.leave_out(gene, &format!("{gene} {c}"), UNREAD_NOT_PROVEN);
                                continue;
                            }
                            replaced_unread = unread_mark(&call.shown()).map(str::to_owned);
                        }
                        diplotype = c.to_owned();
                        phenotype.clear();
                        from_row = false;
                    }
                }
            } else if status != "not called"
                && let Some(why) = cyp2d6_conflict(cyp, consensus, &diplotype)
            {
                // PharmCAT has a call, but the two read-level callers of step
                // 36 disagree, or agree on another pair: PharmCAT's call (an
                // outside call step 07 read before step 36 changed) and its
                // guidance are not the genome's current CYP2D6 result.
                if own_call.is_some_and(|call| call.undocumented) {
                    ctx.leave_out(gene, gene, UNDOC_REPORT_LEAVE_OUT);
                } else {
                    ctx.leave_out(gene, &format!("{gene} {diplotype}"), &why);
                }
                continue;
            } else if status == "not called"
                && let Some(p) = probable
            {
                let pypgx = section(summary, "pypgx");
                let called = text(p, &["diplotype"]).unwrap_or_default();
                let named = text(p, &["phenotype"]);
                // The proof is of the CYP2D6 row of pypgx's saved section:
                // that row must hold this diplotype, with its own
                // copy-number call.
                let saved = og_summary::collect::pgx::verified_saved_cyp2d6_probable(
                    called,
                    named,
                    cyp.and_then(|c| text(c, &["calls", "pypgx"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6"])),
                    pypgx.and_then(|d| text(d, &["cnv_call", "CYP2D6"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "status"])),
                    pypgx.and_then(|d| text(d, &["depth_check", "status"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "defining_filter"])),
                    pypgx.and_then(|d| text(d, &["cyp2d6_evidence", "quality"])),
                );
                // The saved proof is a copy. pypgx's table and the depth
                // check, as they are on disk now, must give the same call
                // with the same proof: a table that is gone, cannot be
                // read, lists the gene in rows that differ, or holds
                // another diplotype, status, copy-number call, filter or
                // quality is not the run the saved proof is of.
                let source = dir.join(format!("pypgx/{sample}_pypgx_summary.tsv"));
                let current = source.to_str().is_some_and(|path| {
                    use og_summary::collect::pgx::{Pypgx, verified_cyp2d6_call};
                    Pypgx::read(path, sample).is_ok_and(|row| {
                        same_diplotype(&row.cyp2d6, called)
                            && row
                                .cyp2d6_evidence
                                .is_some_and(|[_, filter, quality, status]| {
                                    verified_cyp2d6_call(
                                        called,
                                        row.cnv_call.get("CYP2D6").map(String::as_str),
                                        Some(&status),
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
                if !saved || !current {
                    let recovery = match (saved, current) {
                        (false, true) => {
                            "the saved probable PyPGx call lacks verified CYP2D6 evidence. Regenerate the summary"
                        }
                        (false, false) => {
                            "the saved probable PyPGx call lacks verified CYP2D6 evidence. Rerun step 32 with the updated caller, then regenerate the summary"
                        }
                        _ => {
                            "PyPGx's summary, as it is now, does not give the saved probable call with verified CYP2D6 evidence. Rerun step 32, then regenerate the summary"
                        }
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
                from_row = false;
            } else if status == "not called" {
                continue;
            } else if let Some(why) = held {
                if own_call.is_some_and(|call| call.undocumented) {
                    ctx.leave_out(gene, gene, UNDOC_REPORT_LEAVE_OUT);
                } else {
                    ctx.leave_out(gene, &format!("{gene} {diplotype}"), &format!("its {why}"));
                }
                continue;
            } else if let Some(why) = not_in_report {
                if own_call.is_some_and(|call| call.undocumented) {
                    ctx.leave_out(gene, gene, UNDOC_REPORT_LEAVE_OUT);
                } else {
                    ctx.leave_out(gene, &format!("{gene} {diplotype}"), why);
                }
                continue;
            }
        } else if status == "not called" {
            continue;
        } else if let Some(why) = held {
            if calls
                .iter()
                .any(|call| call.gene == gene && call.undocumented)
            {
                ctx.leave_out(gene, gene, UNDOC_REPORT_LEAVE_OUT);
            } else {
                ctx.leave_out(gene, &format!("{gene} {diplotype}"), &format!("its {why}"));
            }
            continue;
        }
        // The saved row is a copy of the gene's call in PharmCAT's report. A
        // fact made from the row goes out only while the report, as it is
        // now, gives that result: the same state, diplotype and phenotype.
        // A report whose entries of the gene differ gives no call, and a
        // row with another result than the report is of another run.
        // Without a result of the gene in the report (the report is missing
        // or unreadable, does not name the gene, or names it with no
        // diplotype) nothing shows that the row is the current result.
        if from_row {
            let matched = step27_calls.iter().find(|c| c.gene == gene);
            let why = match matched {
                Some(call) => row_gap(cpic, &differ, status, call),
                None => Some(NO_REPORT_ENTRY.to_owned()),
            };
            if let Some(why) = why {
                if matched.is_some_and(|c| c.undocumented) {
                    ctx.leave_out(gene, gene, UNDOC_REPORT_LEAVE_OUT);
                } else {
                    ctx.leave_out(gene, &format!("{gene} {diplotype}"), &why);
                }
                continue;
            }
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
            ctx.leave_out(gene, &format!("{gene} {diplotype}"), UNREAD_NOT_PROVEN);
            continue;
        }
        // A non-normal call keeps step 27's mark of the positions PharmCAT
        // never read on its phenotype. The fact keeps the phenotype without
        // it, at medium confidence, and the gene is partial.
        let row_unread = phenotype.split_once(UNREAD_MARK).map(|(base, rest)| {
            (
                base.to_owned(),
                rest.trim_end_matches(']').to_owned(),
                "medium",
            )
        });
        // An agreed pair that stands in for the row keeps the confidence
        // the agreement gave it, and no more than medium.
        let replaced = replaced_unread.map(|unread| {
            (
                phenotype.clone(),
                unread,
                if conf == "high" { "medium" } else { conf },
            )
        });
        if let Some((base, unread, capped)) = row_unread.or(replaced) {
            phenotype = base;
            (conf, basis) = (
                capped,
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
        // PharmCAT could not name one allele of the call (`*38/Unknown`,
        // `*1/?`): what was observed stays, at low confidence, with the
        // call state `no_call` and none of PharmCAT's guidance. The
        // genotype is not known, so a recommendation for it, or for the
        // phenotype beside it, is not this sample's.
        // The report's own call says so, read over every possible
        // diplotype it lists: the row shows only the first one, so a
        // partial second one must not depend on its place in the list.
        let exported = diplotype.split(" (1 of ").next().unwrap_or_default();
        let partial = !unclear
            && (og_pgx::report::partial_call(gene, exported)
                || (from_row
                    && step27_calls
                        .iter()
                        .any(|call| call.gene == gene && call.partial())));
        // Read the allele names before single_site shortens a reference to its base.
        let observation = partial.then(|| {
            let multiple = diplotype.contains(" (1 of ")
                || (from_row
                    && step27_calls
                        .iter()
                        .any(|c| c.gene == gene && c.labels.len() > 1));
            partial_observation(gene, exported, multiple)
        });
        if partial {
            (conf, basis) = ("low", og_pgx::report::ONE_ALLELE_UNNAMED.to_owned());
            phenotype.clear();
        }
        // genomics.md 2.2 rule 1: a call without variants[] carries its own
        // call_state; a one-site gene also cites its site.
        let call_state = if partial {
            "no_call"
        } else {
            pgx_call_state(gene, &diplotype)
        };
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
        let term = match &observation {
            Some((pair, _)) => pair.as_deref(),
            None => Some(shown.as_str()),
        };
        if let Some(term) = term {
            if term_ok(term, Some(gene)) {
                put(&mut value, "diplotype", s(term));
            } else if !term.is_empty() {
                ctx.warn(format!(
                    "{gene}: diplotype {term:?} left out, not a term OwnHealth reads"
                ));
            }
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
        let mut co_reviews: Vec<(String, &'static str)> = Vec::new();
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
        // The guidance is for the report's call of the gene. A fact made
        // from the saved row holds that call's diplotype and phenotype
        // (checked above).
        let guided = calls.iter().find(|c| {
            c.gene == gene
                && c.called
                && !c.ambiguous()
                && !(c.outside && status == "not called")
                && same_call(gene, &c.labels[0], exported)
        });
        // A fact that is not the saved row's own result (pypgx's probable
        // call, or the agreed pair that stands in for the row) is supported
        // without PharmCAT. The guidance is PharmCAT's: it goes with the
        // fact only from a call of the report that has a source to trust
        // (its own, or an outside call step 36 passes on now) and the
        // phenotype of the fact. The phenotype of a fact without one is the
        // one CPIC's table gives its diplotype, and a diplotype the table
        // gives none takes no guidance.
        let no_guidance = guided.filter(|_| !from_row).and_then(|c| {
            let expected = if phenotype.is_empty() {
                og_steps::pypgx_summary::cyp2d6_phenotype(exported)
            } else {
                Some(phenotype.as_str())
            };
            held.map(|why| format!("its {why}")).or_else(|| match expected {
                // CPIC's table knows no phenotype of the pair (a copy
                // count it does not list, an allele without a function):
                // nothing shows that the report's phenotype, which chose
                // the guidance, is the pair's.
                None => Some(format!(
                    "PharmCAT's report gives this call the phenotype {}, and CPIC's table gives {exported} none to check it against",
                    c.phenotype.trim()
                )),
                Some(p) if !same_saved_phenotype(p, c) => Some(format!(
                    "PharmCAT's report gives this call the phenotype {}, and the call exported here has the phenotype {p}",
                    c.phenotype.trim()
                )),
                Some(_) => None,
            })
        });
        let no_guidance = if partial {
            Some("PharmCAT could not call one allele, so the genotype the guidance would be for is not known".to_owned())
        } else {
            no_guidance
        };
        if let Some(why) = &no_guidance {
            let note = format!(
                "PharmCAT's drug guidance for {gene} is left out: {}. See the PharmCAT report.",
                why.trim_end_matches('.')
            );
            ctx.warn(format!("{gene}: {note}"));
            guidance_limits.push(s(&clean_text(&note)));
        }
        if no_guidance.is_none()
            && let Some(call) = guided
            && let Some(raw_entries) = guidance.get(gene)
        {
            let filtered =
                og_pgx::guidance::filter_undocumented(raw_entries, &guidance, &step27_calls);
            let entries = filtered.surviving.as_slice();
            for (g, undoc_genes) in &filtered.held_by_undoc {
                let src = match g.source {
                    og_pgx::guidance::Source::Cpic => "CPIC",
                    og_pgx::guidance::Source::Dpwg => "DPWG",
                    _ => continue,
                };
                let drug = g.drug.to_lowercase();
                if drug_ok(&drug) && omitted.insert((drug.clone(), src)) {
                    let note = format!(
                        "{src} guidance for {drug} is withheld because {} has an undocumented PharmCAT variation.",
                        undoc_genes.join(", ")
                    );
                    ctx.warn(format!("{gene}: {note}"));
                    guidance_limits.push(s(&note));
                }
            }
            let matching = og_pgx::guidance::matching(call, entries);
            for (g, unresolved) in matching.common_rows(&step27_calls, &joint_held) {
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
                            "{src} guidance for {drug} is for a combined genotype and also depends on {}. Confirm with clinical testing.",
                            unresolved.join("; ")
                        );
                        ctx.warn(format!("{gene}: {note}"));
                        guidance_limits.push(s(&note));
                    }
                    continue;
                }
                if matching.unscoped_conflict(g) {
                    if omitted.insert((drug.clone(), src)) {
                        let note = format!(
                            "{src} guidance for {drug} has conflicting recommendations without full population or indication labels. Confirm with the current guideline."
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
                for co in &g.co_genes {
                    if let Some(&rev) = row_reviews.get(co.gene.as_str())
                        && !co_reviews.iter().any(|(cg, _)| *cg == co.gene)
                    {
                        co_reviews.push((co.gene.clone(), rev));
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
            s(&clean_text(&if let Some((_, summary)) = observation {
                summary
            } else if unclear {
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
        // Step 27 marked the call as genotyping array data, or its input
        // VCF's header could not be read: the call and its drug guidance
        // need clinical testing, so the fact is low confidence and says so.
        let review = if from_row {
            row_call_source_review(row)
        } else {
            None
        };
        let (mut conf, mut basis) = match review {
            Some(review) => {
                guidance_limits.insert(0, s(&format!("{review}.")));
                let combined = if basis.is_empty() {
                    review.to_owned()
                } else {
                    format!("{review}; {basis}")
                };
                ("low", combined)
            }
            None => (conf, basis),
        };
        for (co_gene, co_rev) in co_reviews {
            let lim = format!("Joint drug guidance also rests on {co_gene}: {co_rev}.");
            guidance_limits.insert(0, s(&lim));
            conf = "low";
            basis = if basis.is_empty() {
                format!("joint drug guidance rests on {co_gene}: {co_rev}")
            } else {
                format!("{basis}; joint drug guidance rests on {co_gene}: {co_rev}")
            };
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

fn reference_allele(gene: &str, allele: &str) -> bool {
    if gene == "CYP2C19" {
        return allele == "*38";
    }
    allele.to_lowercase().contains("reference")
        || matches!(allele, "*1" | "*1A" | "*1.001")
        || (gene == "CFTR" && allele.eq_ignore_ascii_case("ivacaftor non-responsive CFTR sequence"))
        || allele.eq_ignore_ascii_case("No CPIC variants found")
}

/// Only a single partial diplotype establishes which allele was observed.
/// Keep the pair only when that allele differs from the reference.
fn partial_observation(gene: &str, label: &str, multiple: bool) -> (Option<String>, String) {
    use og_pgx::report::{ONE_ALLELE_UNNAMED, label_alleles, partial_call, unnamed_allele};
    if multiple || !partial_call(gene, label) {
        return (None, format!("{gene}: {ONE_ALLELE_UNNAMED}."));
    }
    let alleles = label_alleles(label);
    let observed: Vec<_> = alleles
        .iter()
        .map(String::as_str)
        .filter(|a| !unnamed_allele(a))
        .collect();
    let pair = observed
        .iter()
        .any(|a| !reference_allele(gene, a))
        .then(|| {
            // OwnHealth's allele terms accept Unknown but not a question mark.
            if term_ok(label, Some(gene)) {
                label.to_owned()
            } else {
                alleles
                    .iter()
                    .map(|a| if unnamed_allele(a) { "Unknown" } else { a })
                    .collect::<Vec<_>>()
                    .join("/")
            }
        });
    let summary = format!(
        "{gene}: {} observed; {ONE_ALLELE_UNNAMED}.",
        observed.join("/")
    );
    (pair, summary)
}

/// The call_state of a star-allele call: `ref` when every allele is the
/// gene's reference allele as PharmCAT 3.4.0 names it (`*1`, `Reference`, `B
/// (reference)`, `rsN reference (X)`, CYP2C19 `*38` (its `*1` carries
/// c.991A>G), and CFTR's `ivacaftor non-responsive CFTR sequence`, or `No
/// CPIC variants found` from older PharmCAT), `no_call` when an allele is
/// unknown, else `alt`. NAT2's reference is `*1`; its `*4` carries rs1208 A.
pub fn pgx_call_state(gene: &str, diplotype: &str) -> &'static str {
    let alleles = og_pgx::report::label_alleles(diplotype);
    if alleles.iter().any(|a| og_pgx::report::unnamed_allele(a)) {
        "no_call"
    } else if alleles.iter().all(|a| reference_allele(gene, a)) {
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

/// Two diplotypes of `gene` are the same call ([`same_cyp2d6`] for CYP2D6).
fn same_call(gene: &str, a: &str, b: &str) -> bool {
    if gene == "CYP2D6" {
        same_cyp2d6(a, b)
    } else {
        same_diplotype(a, b)
    }
}

/// Step 36's consensus table as it is on disk now, with the digest of its
/// contents; `None` when it is missing or unreadable.
type Step36Table = (Vec<og_pgx::tables::ConsensusRow>, String);

fn step36_table(sample: &str, dir: &Path) -> Option<Step36Table> {
    let path = dir.join(format!("pgx_consensus/{sample}_pgx_consensus.tsv"));
    let contents = std::fs::read_to_string(path).ok()?;
    let rows = og_pgx::tables::parse_consensus(&contents).ok()?;
    Some((rows, sha256_hex(contents.as_bytes())))
}

/// Why step 36's table, as it is now, does not stand behind the CYP2D6
/// result `agreed` that the saved summary holds as the two callers'
/// agreement; `None` when it does. The table must give CYP2D6 that one
/// result in every row and pass it on. The saved summary is a copy of the
/// table: without the table, with another result in it, or with the result
/// held back, the copy grants no `high` confidence and is no call.
fn agreement_unverified(table: Option<&Step36Table>, agreed: &str) -> Option<String> {
    use og_pgx::sections::{Step36, step36_row};
    let Some((rows, _)) = table else {
        return Some(
            "cannot be checked: step 36's consensus table is missing or unreadable. Run step 36 again, then regenerate the summary"
                .to_owned(),
        );
    };
    match step36_row(rows, "CYP2D6") {
        Step36::Conflict => Some(
            "cannot be checked: step 36's consensus table holds CYP2D6 rows that disagree. Run step 36 again, then regenerate the summary"
                .to_owned(),
        ),
        Step36::NoRow => Some(
            "is not in step 36's consensus table now. Regenerate the summary".to_owned(),
        ),
        Step36::Passed(now) if same_cyp2d6(now, agreed) => None,
        Step36::Withheld(now) if same_cyp2d6(now, agreed) => {
            Some("is no longer passed on by step 36. Regenerate the summary".to_owned())
        }
        Step36::Passed(now) | Step36::Withheld(now) => Some(format!(
            "is not what step 36's consensus table holds now ({now}). Regenerate the summary"
        )),
    }
}

/// Why the saved row of CYP2D6 with `diplotype` is not the call PharmCAT's
/// report gives now (`call`): there is no report or no entry for the gene,
/// the report does not call it, or it gives another diplotype. `None` when
/// the report gives that call.
fn report_gap(call: Option<&og_pgx::report::GeneCall>, diplotype: &str) -> Option<&'static str> {
    let saved = diplotype.split(" (1 of ").next().unwrap_or_default();
    match call {
        None => Some(
            "where PharmCAT's call came from cannot be checked: its report is missing or unreadable, or does not hold the gene. Rerun step 07, then regenerate the summary",
        ),
        Some(c) if !c.called => Some(
            "PharmCAT's report does not call the gene now, so the saved call is not its current result. Regenerate the summary",
        ),
        Some(c) if c.ambiguous() => Some(
            "PharmCAT's report gives more than one possible call of the gene now. Regenerate the summary",
        ),
        Some(c) if !c.labels.first().is_some_and(|l| same_cyp2d6(l, saved)) => {
            Some("PharmCAT's report gives another call of the gene now. Regenerate the summary")
        }
        Some(_) => None,
    }
}

/// The saved row's phenotype is the one PharmCAT's report gives for the
/// gene (`call`, as step 27 reads it). The two are copies of one run, so
/// they give one phenotype. Step 27's marks (` [...]`) are not part of it.
fn same_saved_phenotype(saved: &str, call: &og_pgx::report::GeneCall) -> bool {
    // A heterozygous VKORC1 -1639 genotype is one phenotype in either
    // spelling (`AG`, `GA`).
    let known = |p: &str| vkorc1_term(p).unwrap_or_else(|| p.to_ascii_lowercase());
    let saved = saved.split(" [").next().unwrap_or_default().trim();
    known(saved) == known(call.phenotype.trim())
}

/// What the saved summary's own row says of a gene of PharmCAT's report
/// that the report's call does not say: the row is gone, the gene is not
/// called there or has no single result, a position is marked not read, or
/// the row holds another diplotype or another phenotype. A gene in `differ`
/// has rows that differ, and none of them stands. Worded to follow the
/// gene's name. `None` when the report's call already shows the state (its
/// own wording then holds the recommendation) or the two agree.
fn saved_row_state(
    cpic: &Value,
    call: &og_pgx::report::GeneCall,
    differ: &HashSet<&str>,
) -> Option<String> {
    use og_pgx::Status;
    if matches!(
        call.status(),
        Status::NotCalled | Status::Unclear | Status::Ambiguous
    ) || call.incomplete()
    {
        return None;
    }
    let gene = call.gene.as_str();
    if differ.contains(gene) {
        return Some(
            "which the saved summary lists in more than one row, and the rows differ. Regenerate the summary"
                .to_owned(),
        );
    }
    let Some(row) = list(cpic, &["genes"])
        .iter()
        .find(|r| text(r, &["gene"]) == Some(gene))
    else {
        return Some("which the saved summary does not list. Regenerate the summary".to_owned());
    };
    let phenotype = text(row, &["phenotype"]).unwrap_or_default();
    let state = match text(row, &["status"]).unwrap_or_default() {
        "not called" => "which the saved summary holds as not called",
        "ambiguous" => "which the saved summary holds with more than one possible result",
        "incomplete" => "which the saved summary holds as incomplete",
        "unclear" => "which the saved summary holds as unclear",
        _ => {
            if let Some((_, rest)) = phenotype.split_once(UNREAD_MARK) {
                return Some(format!(
                    "which is incomplete in the saved summary (positions not read: {})",
                    rest.trim_end_matches(']')
                ));
            }
            return saved_call_differs(row, call);
        }
    };
    Some(state.to_owned())
}

/// A saved row that holds another diplotype or another phenotype of the
/// gene than `call`, PharmCAT's report's call of it. Worded to follow the
/// gene's name.
fn saved_call_differs(row: &Value, call: &og_pgx::report::GeneCall) -> Option<String> {
    let gene = call.gene.as_str();
    let phenotype = text(row, &["phenotype"]).unwrap_or_default();
    let saved = text(row, &["diplotype"])
        .unwrap_or_default()
        .split(" (1 of ")
        .next()
        .unwrap_or_default();
    if !call.labels.iter().any(|l| same_call(gene, l, saved)) {
        return Some(format!(
            "which the saved summary holds as {saved}, another call than PharmCAT's report gives. Regenerate the summary"
        ));
    }
    // The two are copies of one run, so they give one phenotype. A
    // recommendation can depend on a gene's phenotype alone, and then no
    // diplotype check catches a saved row that says another one.
    let saved = phenotype.split(" [").next().unwrap_or_default().trim();
    (!same_saved_phenotype(phenotype, call)).then(|| {
        format!(
            "which the saved summary holds as {}, another phenotype than PharmCAT's report gives ({}). Regenerate the summary",
            if saved.is_empty() { "no phenotype" } else { saved },
            call.phenotype.trim()
        )
    })
}

/// How step 27 starts its mark of the positions PharmCAT never read
/// (`GeneCall::shown`).
const UNREAD_MARK: &str = " [incomplete: positions not read: ";
const UNDOC_REPORT_LEAVE_OUT: &str =
    "PharmCAT report flags an undocumented variation; re-run step 27";

/// The positions step 27's mark names in a phenotype, as it wrote them.
fn unread_mark(phenotype: &str) -> Option<&str> {
    phenotype
        .split_once(UNREAD_MARK)
        .map(|(_, rest)| rest.trim_end_matches(']'))
}

/// Why a call on positions PharmCAT never read is no fact when its
/// phenotype names no changed function.
const UNREAD_NOT_PROVEN: &str =
    "PharmCAT never read a position that defines one of its alleles, so its call is not proven";

/// Why a saved row is no fact without a result of its gene in the report.
const NO_REPORT_ENTRY: &str = "PharmCAT's report gives no result of the gene now (the report is missing or unreadable, does not name the gene, or names it with no diplotype), so the saved row is not shown to be its current result. Rerun step 07 if the report is gone, then regenerate the summary";

/// Why the saved row of a gene, with `status`, is not the result that
/// PharmCAT's report gives the gene now (`call`, as step 27 reads it). The
/// row is a copy of that result, so the two hold one state (called, not
/// called, ambiguous, unclear, positions not read), one diplotype and one
/// phenotype. `None` when they do.
fn row_gap(
    cpic: &Value,
    differ: &HashSet<&str>,
    status: &str,
    call: &og_pgx::report::GeneCall,
) -> Option<String> {
    use og_pgx::Status;
    let gene = call.gene.as_str();
    let regenerate = |why: String| {
        if why.ends_with("Regenerate the summary") {
            why
        } else {
            format!("{why}. Regenerate the summary")
        }
    };
    let reported = call.status();
    match reported {
        Status::NotCalled | Status::Unclear | Status::Ambiguous => {
            (status != reported.as_str()).then(|| {
                format!(
                    "PharmCAT's report holds the gene as {} now, and the saved summary holds it as {}. Regenerate the summary",
                    reported.as_str(),
                    if status.is_empty() { "a call" } else { status }
                )
            })
        }
        _ if call.incomplete() => {
            let row = list(cpic, &["genes"])
                .iter()
                .find(|r| text(r, &["gene"]) == Some(gene))?;
            // The mark names the positions. A row that marks other
            // positions than the report is of another report.
            let shown = call.shown();
            let reported = unread_mark(&shown).unwrap_or_default();
            match text(row, &["phenotype"]).and_then(unread_mark) {
                Some(saved) if saved == reported => {}
                Some(saved) => {
                    return Some(format!(
                        "PharmCAT's report has positions of the gene that it did not read ({reported}), and the saved summary names others ({saved}). Regenerate the summary"
                    ));
                }
                None => {
                    return Some(format!(
                        "PharmCAT's report has positions of the gene that it did not read ({}), and the saved summary does not say so. Regenerate the summary",
                        call.unread.join(", ")
                    ));
                }
            }
            saved_call_differs(row, call).map(|why| {
                regenerate(format!(
                    "PharmCAT's report gives a result of {gene}, {why}"
                ))
            })
        }
        _ => saved_row_state(cpic, call, differ)
            .map(|why| regenerate(format!("PharmCAT's report gives a result of {gene}, {why}"))),
    }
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

/// Each call of a step 36 gene in `calls` that is not PharmCAT's own and
/// that nothing stands behind, with why, worded to follow `its` or `whose`:
/// an outside call the current step 36 table or the saved summary does not
/// support, or a call whose source PharmCAT's report does not give. Only
/// `MATCHER` says a call is PharmCAT's own from the VCF, so a call with no
/// source, `NONE` or another value is never read as one.
fn outside_calls_held(
    summary: &Value,
    calls: &[og_pgx::report::GeneCall],
    table: Option<&Step36Table>,
) -> HashMap<String, String> {
    const NO_SOURCE: &str = "call cannot be checked: PharmCAT's report does not say where it came from (its callSource is not MATCHER or OUTSIDE). Rerun step 07, then regenerate the summary";
    let mut held = HashMap::new();
    let mut outside = Vec::new();
    for c in calls.iter().filter(|c| c.needs_step36()) {
        if c.outside {
            outside.push(c);
        } else {
            held.insert(c.gene.clone(), NO_SOURCE.to_owned());
        }
    }
    if outside.is_empty() {
        return held;
    }
    let Some((rows, digest)) = table else {
        for c in outside {
            held.insert(
                c.gene.clone(),
                "outside call cannot be checked: step 36's consensus table is missing or unreadable"
                    .to_owned(),
            );
        }
        return held;
    };
    let mut current = calls.to_vec();
    for i in og_pgx::sections::unconfirm_outside(&mut current, rows) {
        if calls[i].outside {
            held.insert(
                calls[i].gene.clone(),
                "outside call is not the one step 36 now passes on. Rerun step 07, then regenerate the summary"
                    .to_owned(),
            );
        }
    }
    let hla = section(summary, "hla");
    for c in outside {
        if held.contains_key(&c.gene) {
            continue;
        }
        let why = if c.gene == "CYP2D6" {
            // One diplotype in all three: the one the table passes on now,
            // the saved summary's agreed and passed-on result, and the call
            // PharmCAT's report gives first, which is the one exported. A
            // report with two possible outside diplotypes must not match the
            // table with one and the saved summary with the other.
            let now = match og_pgx::sections::step36_row(rows, "CYP2D6") {
                og_pgx::sections::Step36::Passed(now) => Some(now),
                _ => None,
            };
            let cyp = get(summary, &["cyp2d6"]);
            let agreed = cyp.and_then(|c| get(c, &["agree"])) == Some(&Value::Bool(true))
                && cyp.and_then(|c| get(c, &["consensus", "passed_to_pharmcat"]))
                    == Some(&Value::Bool(true))
                && cyp
                    .and_then(|c| text(c, &["consensus", "result"]))
                    .is_some_and(|saved| {
                        now.is_some_and(|now| same_cyp2d6(now, saved))
                            && c.labels.first().is_some_and(|l| same_cyp2d6(l, saved))
                    });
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
                let step36 = og_pgx::sections::step36_rows_of(rows, &c.gene).next();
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
            held.insert(c.gene.clone(), format!("outside call {why}"));
        }
    }
    held
}

#[cfg(test)]
mod tests {
    use super::partial_observation;

    #[test]
    fn only_a_single_partial_diplotype_can_name_an_observed_allele() {
        // The report reader normally stops entirely unnamed labels and N/A.
        for label in ["Unknown/Unknown", "*1/N/A", "N/A/*1", "*2/*38", "*38/*2"] {
            assert_eq!(
                partial_observation("CYP2C19", label, false),
                (None, "CYP2C19: PharmCAT could not call one allele.".into()),
                "{label}"
            );
        }
    }
}
