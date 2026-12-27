use super::*;
use og_render::sections::qc;
use og_summary::callability::{
    CALLABLE_SHARE, CLINICAL_PANEL, OwnerCounts, OwnerStatus, format_percent,
};
use og_summary::qc::{LOW_DEPTH_WARN, depth_text, low_depth};
use pycompat::fmt::general;

/// indexcov's inferred sex (step 16) and the declared sex, when both are
/// `male` or `female` and differ. The reports flag the same pair.
fn indexcov_sex_differs(summary: &Summary) -> bool {
    let inferred = string(summary.section("sex_check").data, "inferred_sex");
    let declared = string(summary.get("run").unwrap_or(&Value::Null), "declared_sex");
    let known = |s: &str| s == "male" || s == "female";
    summary.section("sex_check").state.ran()
        && known(inferred)
        && known(declared)
        && inferred != declared
}

/// Whether indexcov read neither sex from a whole genome (45,X, 47,XXY, a
/// mixed sample), whether or not a sex was declared. Step 33's `ok` does not settle this:
/// it says which sex fits best, not why the copy numbers fit none. A BAM that
/// is no whole genome, and a summary without `assessed`, give false.
fn indexcov_fits_neither(summary: &Summary) -> Read<bool> {
    Ok(qc::sex_fits_neither(&summary.section("sex_check"))?.is_some())
}

/// Whether step 33's `ok` sex check resolves an indexcov disagreement: a pass
/// from chrY depth only (when chrX could not tell) leaves indexcov's mismatch
/// unresolved.
fn somalier_resolves_sex(d: &Value) -> bool {
    let reason = string(d, "sex_check_reason");
    string(d, "sex_check") == "ok"
        && !reason.contains("chrY depth only")
        && !reason.contains("chrX could not tell")
}

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "qc" => {
            let coverage = summary.section("coverage");
            let sex = summary.section("sex_check");
            let sample = summary.section("sample_qc");
            let reads = summary.section("read_count");
            let low_depth = low_depth(num(coverage.get("mean_depth")?));
            if let Some(n) = num(coverage.get("mean_depth")?) {
                let label =
                    og_render::sections::coverage::depth_label_of(coverage.get("on_target")?);
                let tail = if low_depth.is_some() {
                    format!(" (under {}x: see the warning)", general(LOW_DEPTH_WARN, 6))
                } else {
                    String::new()
                };
                out.fact(label, format!("{}x{tail}", depth_text(n)));
            }
            if reads.state.ran() {
                let tail = if string(reads.data, "read_count_check") == "mismatch" {
                    " (reads lost: see the report)"
                } else {
                    ""
                };
                out.fact(
                    "Reads kept by alignment",
                    format!("{}{tail}", qc::read_count_text(&reads)?),
                );
            }
            let inferred = val(sex.data, "inferred_sex");
            if truthy(inferred) {
                let said = cell(inferred);
                let said = if let Some(why) = qc::sex_not_assessed(&sex)? {
                    format!("{said}. Not checked: {why}")
                } else if let Some(why) = qc::sex_fits_neither(&sex)? {
                    format!("{said}: {why}")
                } else {
                    said
                };
                out.fact("Inferred sex (indexcov)", said);
            }
            let run = summary.get("run").unwrap_or(&Value::Null);
            out.fact(
                "Declared sex",
                text_or(val(run, "declared_sex"), "not declared"),
            );
            if sample.state.ran() {
                let d = sample.data;
                let sex_check = string(d, "sex_check");
                let result = match sex_check {
                    "ok" => "Declared and measured sex agree".into(),
                    "mismatch" => "Declared and measured sex differ".into(),
                    "not_checked" => format!(
                        "Not checked: {}",
                        text_or(val(d, "sex_check_reason"), "no reason given")
                    ),
                    _ => text_or(val(d, "sex_check"), "."),
                };
                out.fact(
                    "Sex from the reads (somalier)",
                    format!("{}. {result}", text_or(val(d, "inferred_sex"), ".")),
                );
                let contam = string(d, "contamination");
                let contam_uncertain = qc::contamination_is_uncertain(&sample)?;
                let contamination = if contam == "ok" && !contam_uncertain {
                    format!(
                        "At or below the contamination flag (FREEMIX {}, flag above {}; {})",
                        text(val(d, "freemix")),
                        text(val(d, "freemix_warn_above")),
                        qc::RELATIVE_READS_LOW
                    )
                } else {
                    qc::freemix_text(&sample)?
                };
                out.fact("Contamination (VerifyBamID2)", contamination);
                let identity = qc::identity_uncertainty(&sample)?;
                if let Some(ref result) = identity {
                    out.fact("Sample identity", result);
                }
                let (firm, possible) = qc::same_person(&sample)?;
                if let Some(ref p) = firm {
                    out.fact(qc::GENETIC_MATCH, format!("{p} ({})", qc::MATCH_CAUSES));
                }
                if let Some(ref p) = possible {
                    out.fact(qc::POSSIBLE_MATCH, p);
                }
                out.attention = sex_check == "mismatch"
                    || contam == "warn"
                    || contam_uncertain
                    || identity.is_some()
                    || firm.is_some()
                    || possible.is_some();
            }
            out.lines = qc::karyotype_lines(summary)?;
            out.attention |= !out.lines.is_empty()
                || indexcov_sex_differs(summary)
                || indexcov_fits_neither(summary)?
                || low_depth.is_some();
            if !out.lines.is_empty() {
                // As both reports: what the name rests on, and to confirm it,
                // beside the line. The card leaves out a line that repeats a
                // note word for word (it is under the caveats), so it says
                // which line it is about.
                out.lines.push(format!(
                    "About the sex-chromosome pattern: {}",
                    og_render::notes::KARYOTYPE_NOTE
                ));
            }
            // Why step 33 named no pattern, when its chrY was too thin.
            out.lines.extend(qc::karyotype_limit_lines(summary)?);
            out.links = vec!["multiqc", "fastp", "_fastp"];
        }
        "callability" => {
            let d = summary.section("callability").data;
            let genes = array(d, "not_read")?;
            out.fact(
                "Hard-to-read genes read",
                format!(
                    "{} of {}",
                    text(val(d, "read")),
                    text(val(d, "catalog_genes"))
                ),
            );
            out.fact(
                "Not read, no other step calls them",
                genes.len().to_string(),
            );
            let owned = array(d, "not_read_owned")?;
            let counts = OwnerCounts::from_rows(owned);
            out.fact(
                "Not read here, called by a step of their own",
                counts.ran.to_string(),
            );
            if counts.ran + counts.no_result > 0 {
                out.fact(
                    "Not read here, their own step gave no result",
                    counts.no_result.to_string(),
                );
            }
            if counts.unknown > 0 {
                out.fact(
                    "Not read here, dedicated caller status unknown",
                    counts.unknown.to_string(),
                );
            }
            // The ACMG SF and CPIC genes that are not hard to read, once step
            // 16b measured them.
            let panel = get(d, CLINICAL_PANEL);
            let panel_unread = match panel {
                Some(p) => {
                    let (read, unread) = (array(p, "read")?, array(p, "not_read")?);
                    out.fact(
                        "Other ACMG SF and CPIC genes read",
                        format!("{} of {}", read.len(), read.len() + unread.len()),
                    );
                    unread
                }
                None => &[],
            };
            // The report's rule: one decimal, never at the bar when under it.
            let min = num(get(d, "min_share")).unwrap_or(CALLABLE_SHARE);
            let pct = |v: Option<&Value>| num(v).map(|n| format!("{}%", format_percent(n, min)));
            let render_row = |g: &Value| {
                object_row(g)?;
                let share = pct(get(g, "share")).unwrap_or_else(|| ".".into());
                let w = val(g, "worst_exon");
                let status = match pct(get(w, "share")) {
                    Some(p) if truthy(val(w, "exon")) => {
                        format!("exon {} not read, {p}", text(val(w, "exon")))
                    }
                    _ => cell(val(g, "status")),
                };
                let owner = string(g, "owner");
                let why = if owner.is_empty() {
                    let reasons = array(g, "reasons")?
                        .iter()
                        .map(text)
                        .map(|r| match r.as_str() {
                            CLINICAL_PANEL => "ACMG SF or CPIC gene".to_owned(),
                            _ => r,
                        })
                        .collect::<Vec<_>>()
                        .join(", ");
                    cell(&s(&reasons))
                } else {
                    let status = OwnerStatus::from_row(g).word();
                    match string(g, "owner_step") {
                        "" => format!("{owner} ({status})"),
                        step => format!("{owner} (step {step} {status})"),
                    }
                };
                Ok(vec![cell(val(g, "gene")), status, share, why])
            };
            let owned_rows = owned.iter().map(render_row).collect::<Read<_>>()?;
            let ordinary_rows = genes.iter().map(render_row).collect::<Read<_>>()?;
            let panel_rows = panel_unread.iter().map(render_row).collect::<Read<_>>()?;
            out.table = Some(table(
                &["Gene", "Status", "Bases read", "Why"],
                [panel_rows, owned_rows, ordinary_rows],
            ));
        }
        "variants" => {
            // Step 03's calls, a chip file or a vendor VCF: the report's rows,
            // no PASS count for a file nobody filtered (the card's title and
            // caveat follow in mod.rs).
            let sec = summary.section("variants");
            let given = og_render::sections::variants::input(&sec)?;
            for (label, k) in og_render::sections::variants::rows(given) {
                if k == "pass_alt_gt" {
                    out.fact(label, og_render::sections::variants::pass_alt_gt(summary)?);
                } else {
                    out.facts(sec.data, &[(label, k)]);
                }
            }
            out.links = vec!["vep"];
        }
        _ => unreachable!(),
    }
    Ok(out)
}

/// What to do when the declared and the measured sex differ: rerunning the
/// same input gives the same answer, and a real sex-chromosome difference
/// (47,XXY, a 45,X mosaic) has its own clinical test.
pub(super) const SEX_MISMATCH_PLAN: &[&str] = &[
    "Read nothing else in this report until this is understood.",
    "Check the sample's label and the sex given to the run. If either was wrong, correct it and run it again.",
    "If both are right, the reads may show a real sex-chromosome difference: ask a doctor about a karyotype or a chromosomal microarray.",
];

/// What to do when two runs hold the same genome: a duplicate row, a
/// resequenced sample or an identical twin is not fixed by a rerun.
pub(super) const SAME_PERSON_PLAN: &[&str] = &[
    "Read nothing else in this report until this is understood.",
    "Check the labels of both samples, and whether one is a known duplicate, a resequenced sample or an identical twin.",
    "Run it again only if an input was wrong.",
];

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    let coverage = data(summary, "coverage");
    if let Some(depth) = low_depth(num(get(coverage, "mean_depth"))) {
        let label = og_render::sections::coverage::depth_label_of(get(coverage, "on_target"));
        // Malformed parts of the summary read as "not measured" here: the
        // card shows the error.
        let callable = og_render::sections::coverage::callable_coverage(summary)
            .unwrap_or_else(|_| "Callable coverage was not measured".to_owned());
        found.push(
            Finding::new(
                Level::Trust,
                "qc",
                &["low-depth"],
                format!(
                    "{label} {}x is under {}x",
                    depth_text(depth),
                    general(LOW_DEPTH_WARN, 6)
                ),
                format!(
                    "Below {}x, small-variant calls (SNVs and small indels) are less accurate, so a negative small-variant result is weaker: a variant that is there can go uncalled. Copy-number, repeat and typing results have their own read checks. Clinical genomes aim for 30x. {callable}.",
                    general(LOW_DEPTH_WARN, 6)
                ),
            )
            .evidence(label, val(coverage, "mean_depth")),
        );
    }
    let d = data(summary, "sample_qc");
    if string(d, "sex_check") == "mismatch" {
        found.push(Finding::new(Level::Trust, "qc", &["sex"], "Declared and measured sex differ",
            "The sex the reads show differs from the one declared: a swapped or mislabelled sample, or a real sex-chromosome difference.")
            .evidence_fields(d, &[("Declared", "declared_sex"), ("From the reads", "inferred_sex")])
            .plan(SEX_MISMATCH_PLAN));
    } else if !somalier_resolves_sex(d) && indexcov_sex_differs(summary) {
        // Step 33 did not run, did not check the sex, or passed from chrY
        // depth only: step 16's indexcov disagreement is still unresolved.
        let run = summary.get("run").unwrap_or(&Value::Null);
        found.push(Finding::new(Level::Trust, "qc", &["sex"], "Declared and measured sex differ",
            "The sex the reads show differs from the one declared: a swapped or mislabelled sample, or a real sex-chromosome difference.")
            .evidence("Declared", val(run, "declared_sex"))
            .evidence("From the reads (indexcov)", val(summary.section("sex_check").data, "inferred_sex"))
            .plan(SEX_MISMATCH_PLAN));
    } else {
        add_row(found, "qc", Level::Trust, || {
            if !indexcov_fits_neither(summary)? {
                return Ok(None);
            }
            let run = summary.get("run").unwrap_or(&Value::Null);
            let sex = summary.section("sex_check").data;
            Ok(Some(Finding::new(Level::Trust, "qc", &["sex"], "The sex chromosomes fit neither male nor female",
                "The chrX and chrY copy numbers fit neither one chrX and one chrY nor two chrX and no chrY: a real sex-chromosome difference such as 45,X or 47,XXY, a mixed sample, or a swapped one.")
                .evidence("Declared", val(run, "declared_sex"))
                .evidence("chrX copy number (indexcov)", val(sex, "cn_chrX"))
                .evidence("chrY copy number (indexcov)", val(sex, "cn_chrY"))
                .plan(SEX_MISMATCH_PLAN)))
        });
    }
    if string(d, "contamination") == "warn" {
        add_row(found, "qc", Level::Review, || {
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["contamination"],
                    "Another person's DNA may be mixed in",
                    qc::freemix_text(&summary.section("sample_qc"))?,
                )
                .evidence("FREEMIX", val(d, "freemix")),
            ))
        });
    } else if summary.section("sample_qc").state.ran() {
        add_row(found, "qc", Level::Trust, || {
            let sample = summary.section("sample_qc");
            if !qc::contamination_is_uncertain(&sample)? {
                return Ok(None);
            }
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["contamination"],
                    "Contamination check is uncertain",
                    qc::freemix_text(&sample)?,
                )
                .evidence("FREEMIX", val(d, "freemix")),
            ))
        });
    }
    if truthy(val(d, "same_person_as")) {
        add_row(found, "qc", Level::Trust, || {
            let sample = summary.section("sample_qc");
            let (firm, _) = qc::same_person(&sample)?;
            let Some(firm) = firm else {
                return Ok(None);
            };
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["same-person"],
                    format!("{} {firm}", qc::GENETIC_MATCH),
                    "Two runs of this server hold the same genome: a duplicate, a sample swap or an identical twin.",
                )
                .evidence("Matches", &Value::Str(firm))
                .plan(SAME_PERSON_PLAN),
            ))
        });
        add_row(found, "qc", Level::Trust, || {
            let sample = summary.section("sample_qc");
            let (_, possible) = qc::same_person(&sample)?;
            let Some(possible) = possible else {
                return Ok(None);
            };
            // With identity uncertain, its reason; else the pair shares
            // too few sites.
            let detail = qc::identity_uncertainty(&sample)?.unwrap_or_else(|| {
                "The two samples share too few genotyped sites to call them the same person."
                    .to_owned()
            });
            Ok(Some(
                Finding::new(
                    Level::Trust,
                    "qc",
                    &["possible-same-person"],
                    format!("{} {possible}", qc::POSSIBLE_MATCH),
                    detail,
                )
                .evidence("Matches", &Value::Str(possible)),
            ))
        });
    }
    if summary.section("sample_qc").state.ran() {
        add_row(found, "qc", Level::Trust, || {
            let sample = summary.section("sample_qc");
            let Some(detail) = qc::identity_uncertainty(&sample)? else {
                return Ok(None);
            };
            // If possible-same-person already surfaced this uncertainty, avoid a duplicate.
            let (_, possible) = qc::same_person(&sample)?;
            if possible.is_some() {
                return Ok(None);
            }
            Ok(Some(Finding::new(
                Level::Trust,
                "qc",
                &["identity"],
                "Sample identity check is uncertain",
                detail,
            )))
        });
    }
    add_row(found, "qc", Level::Trust, || {
        let lines = qc::karyotype_lines(summary)?;
        if lines.is_empty() {
            return Ok(None);
        }
        let pattern = [
            summary.section("sex_check").data,
            summary.section("sample_qc").data,
        ]
        .into_iter()
        .map(|sec| string(sec, "karyotype"))
        .find(|k| !k.is_empty())
        .unwrap_or("");
        let title = if pattern.is_empty() {
            "Sex-chromosome pattern noted".to_owned()
        } else {
            format!("Sex-chromosome pattern consistent with {pattern}")
        };
        Ok(Some(
            Finding::new(
                Level::Trust,
                "qc",
                &["karyotype"],
                title,
                format!("{}. {}", lines.join("; "), og_render::notes::KARYOTYPE_NOTE),
            )
            .plan(SEX_MISMATCH_PLAN),
        ))
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn live_qc_facts_qualify_uncertain_evidence() {
        let summary = Summary::parse(
            r#"{"sections":{"sample_qc":{"state":"ok","data":{
                "contamination":"ok","freemix":"0.0010",
                "contamination_confidence":"uncertain",
                "contamination_confidence_reason":"FREEMIX rests on 300 markers",
                "identity":"uncertain","identity_reason":"only 300 shared sites",
                "same_person_as":"S2 (0.99)"
            }}}}"#,
        )
        .unwrap();
        let shown = card("qc", &summary).unwrap();
        assert_eq!(
            shown.facts[2..],
            [
                strings([
                    "Contamination (VerifyBamID2)",
                    "uncertain (FREEMIX 0.0010): FREEMIX rests on 300 markers; a relative's DNA reads lower than it is",
                ]),
                strings(["Sample identity", "uncertain (only 300 shared sites)"]),
                strings(["Possible match to", "S2 (0.99)"]),
            ]
        );
        assert!(shown.attention);

        let summary = Summary::parse(
            r#"{"sections":{"sample_qc":{"state":"ok","data":{
                "contamination":"ok","freemix":"0.0010",
                "contamination_confidence":"uncertain",
                "contamination_confidence_reason":"FREEMIX rests on 300 markers",
                "identity":"checked"
            }}}}"#,
        )
        .unwrap();
        assert!(card("qc", &summary).unwrap().attention);
    }

    /// The live card shows the karyotype caveat as a line of its own beside
    /// the named pattern (a line equal to a note would be folded away with
    /// the caveats), and says why nothing is named when chrY was too thin.
    #[test]
    fn live_karyotype_line_carries_its_caveat_and_the_chry_limit() {
        let named = Summary::parse(
            r#"{"sections":{"sample_qc":{"state":"ok","data":{
                "karyotype":"45,X","x_depth_ratio":"0.50","y_depth_ratio":"0.08","y_sites":"12"
            }}}}"#,
        )
        .unwrap();
        let shown = card("qc", &named).unwrap();
        assert!(shown.attention);
        assert!(shown.lines[0].starts_with("Sex chromosomes: read depth consistent with 45,X"));
        assert_eq!(
            shown.lines[1],
            format!(
                "About the sex-chromosome pattern: {}",
                og_render::notes::KARYOTYPE_NOTE
            )
        );
        assert!(shown.lines[1].contains("a Y lost in 75% of the cells reads 45,X"));
        let sparse = Summary::parse(
            r#"{"sections":{"sample_qc":{"state":"ok","data":{
                "karyotype":null,"karyotype_sparse_y":true,
                "x_depth_ratio":"0.50","y_depth_ratio":"0.08","y_sites":"3"
            }}}}"#,
        )
        .unwrap();
        let shown = card("qc", &sparse).unwrap();
        assert_eq!(
            shown.lines,
            [
                "Sex chromosomes: no pattern named from somalier's depth: 3 of its chrY sites had \
              reads (7 or more each), and 11 are needed to read chrY's copy number (chrX 0.50, \
              chrY 0.08; one copy reads 0.5)"
            ]
        );
    }

    /// A man with a chrY in part of the cells reads male; the card says what
    /// that can be, once, and only for a reduced chrY.
    #[test]
    fn a_reduced_chry_is_said_on_the_card() {
        let of = |mark: &str| {
            let s = Summary::parse(&format!(
                r#"{{"sections":{{"sex_check":{{"state":"ok","data":{{
                    "inferred_sex":"male","cn_chrX":"1.00","cn_chrY":"0.50","karyotype":null{mark}
                }}}}}}}}"#
            ))
            .unwrap();
            card("qc", &s).unwrap().lines
        };
        let lines = of(r#","chry_reduced":true"#);
        assert_eq!(lines.len(), 1, "{lines:?}");
        assert!(lines[0].contains("loss of Y in blood cells, common with age"));
        assert!(lines[0].contains("A 45,X/46,XY mosaic is not excluded"));
        assert!(of("").is_empty());
    }

    /// A man with two chrY reads male; the card names 47,XYY and says once
    /// what the steps that use the sex did.
    #[test]
    fn two_chry_are_said_on_the_card() {
        let of = |mark: &str| {
            let s = Summary::parse(&format!(
                r#"{{"sections":{{"sex_check":{{"state":"ok","data":{{
                    "inferred_sex":"male","cn_chrX":"1.00","cn_chrY":"1.95","karyotype":"47,XYY"{mark}
                }}}}}}}}"#
            ))
            .unwrap();
            card("qc", &s).unwrap().lines
        };
        let lines = of(r#","chry_two":true"#);
        let said: Vec<_> = lines
            .iter()
            .filter(|l| l.contains("one chrX and about two chrY"))
            .collect();
        assert_eq!(said.len(), 1, "{lines:?}");
        assert!(said[0].contains("This fits 47,XYY") && said[0].contains("go on as male"));
        assert!(lines[0].contains("consistent with 47,XYY"), "{lines:?}");
        assert!(!of("").iter().any(|l| l.contains("about two chrY")));
    }

    /// Step 33's own table for S with these pairs, as a summary with only
    /// the `sample_qc` identity rows.
    fn from_step_33(tag: &str, pairs: &str) -> Summary {
        use og_summary::qc::{FREEMIX_WARN, Inputs, table};
        let d = std::env::temp_dir().join(format!("og-live-thin-{}-{tag}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let (sp, pp) = (d.join("s.samples.tsv"), d.join("s.pairs.tsv"));
        std::fs::write(
            &sp,
            "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\t\
original_pedigree_sex\tgt_depth_mean\tn_hom_ref\tn_het\tn_hom_alt\tp_middling_ab\t\
X_depth_mean\tX_n\tX_hom_ref\tX_het\tX_hom_alt\tY_depth_mean\tY_n\n\
S\tS\t-9\t-9\t1\t-9\t-9\t30.0\t5000\t6000\t4000\t0.010\t15.0\t39\t0\t0\t39\t14.0\t5\n",
        )
        .unwrap();
        std::fs::write(&pp, pairs).unwrap();
        let rows = table(&Inputs {
            sample: "S",
            samples_tsv: sp.to_str().unwrap(),
            pairs_tsv: pp.to_str(),
            freemix_warn: FREEMIX_WARN,
            ..Inputs::default()
        })
        .unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let data = rows
            .iter()
            .filter(|(k, _)| k.contains("identity") || k.contains("same_person"))
            .map(|(k, v)| format!("\"{k}\": \"{v}\""))
            .collect::<Vec<_>>()
            .join(", ");
        Summary::parse(&format!(
            r#"{{"sections":{{"sample_qc":{{"state":"ok","data":{{{data}}}}}}}}}"#
        ))
        .unwrap()
    }

    /// A summary with indexcov's inferred sex, the declared sex and, when
    /// given, step 33's somalier sex check.
    fn sexes(indexcov: &str, declared: &str, somalier: Option<&str>) -> Summary {
        let sample_qc = somalier.map_or(String::new(), |c| {
            format!(
                r#","sample_qc":{{"state":"ok","data":{{"sex_check":"{c}","inferred_sex":"male","declared_sex":"{declared}"}}}}"#
            )
        });
        Summary::parse(&format!(
            r#"{{"run":{{"declared_sex":"{declared}"}},"sections":{{"sex_check":{{"state":"ok","data":{{"inferred_sex":"{indexcov}"}}}}{sample_qc}}}}}"#
        ))
        .unwrap()
    }

    #[test]
    fn an_indexcov_sex_mismatch_draws_attention_without_step_33() {
        const DIFFER: &str = "Declared and measured sex differ";
        let count = |summary: &Summary| {
            titles(summary)
                .into_iter()
                .filter(|(_, t)| t == DIFFER)
                .count()
        };
        // indexcov says male, the sample was declared female, no step 33.
        let summary = sexes("male", "female", None);
        assert!(card("qc", &summary).unwrap().attention);
        assert_eq!(count(&summary), 1, "{:?}", titles(&summary));
        let mut found = Vec::new();
        findings(&summary, &mut found);
        let f = found.iter().find(|f| f.title == DIFFER).unwrap();
        assert_eq!(
            f.evidence,
            [
                strings(["Declared", "female"]),
                strings(["From the reads (indexcov)", "male"]),
            ]
        );
        // Step 33 ran but did not check the sex: the same.
        let summary = sexes("male", "female", Some("not_checked"));
        assert!(card("qc", &summary).unwrap().attention);
        assert_eq!(count(&summary), 1);
        // somalier flags the same pair: one finding, not two.
        let summary = sexes("male", "female", Some("mismatch"));
        assert!(card("qc", &summary).unwrap().attention);
        assert_eq!(count(&summary), 1);
        // An unknown side, or agreement: no flag.
        for (indexcov, declared) in [("unknown", "female"), ("male", "unknown"), ("male", "male")] {
            let summary = sexes(indexcov, declared, None);
            assert!(
                !card("qc", &summary).unwrap().attention,
                "{indexcov} {declared}"
            );
            assert_eq!(count(&summary), 0, "{indexcov} {declared}");
        }
        let summary = Summary::parse(
            r#"{"run":{"declared_sex":null},"sections":{"sex_check":{"state":"ok","data":{"inferred_sex":"male"}}}}"#,
        )
        .unwrap();
        assert!(!card("qc", &summary).unwrap().attention);
        assert_eq!(count(&summary), 0);
    }

    /// A whole genome that fits neither sex is a finding, whatever step 33 or
    /// the declared sex says. A slice is not, and its card says why.
    #[test]
    fn an_assessed_unknown_sex_is_a_finding_and_a_slice_is_not() {
        const NEITHER: &str = "The sex chromosomes fit neither male nor female";
        let of = |sex: &str, rest: &str, declared: &str, somalier: &str| {
            Summary::parse(&format!(
                r#"{{"run":{{"declared_sex":{declared}}},"sections":{{
                    "sex_check":{{"state":"ok","data":{{"inferred_sex":"{sex}"{rest}}}}},
                    "sample_qc":{{"state":"ok","data":{{"sex_check":"{somalier}","inferred_sex":"male","contamination":"ok"}}}}}}}}"#
            ))
            .unwrap()
        };
        let yes = r#","assessed":true,"reason":"fits neither","cn_chrX":"1.50","cn_chrY":"0.00""#;
        let no = r#","assessed":false,"reason":"the BAM is not a whole genome""#;
        let sex_titles = |summary: &Summary| -> Vec<String> {
            titles(summary)
                .into_iter()
                .map(|(_, t)| t)
                .filter(|t| t == NEITHER || t == "Declared and measured sex differ")
                .collect()
        };
        for (declared, somalier) in [
            (r#""female""#, "not_checked"),
            (r#""male""#, "ok"),
            ("null", "not_checked"),
        ] {
            let summary = of("unknown", yes, declared, somalier);
            assert!(card("qc", &summary).unwrap().attention, "{declared}");
            assert_eq!(sex_titles(&summary), [NEITHER], "{declared} {somalier}");
        }
        // Step 33's own mismatch is the one finding.
        assert_eq!(
            sex_titles(&of("unknown", yes, r#""female""#, "mismatch")),
            ["Declared and measured sex differ"]
        );
        // A slice, an older summary, and a man.
        let slice = of("unknown", no, r#""female""#, "not_checked");
        assert!(!card("qc", &slice).unwrap().attention);
        assert!(sex_titles(&slice).is_empty());
        for (sex, rest) in [("unknown", no), ("unknown", ""), ("male", yes)] {
            let summary = of(sex, rest, r#""male""#, "ok");
            assert!(!card("qc", &summary).unwrap().attention, "{sex} {rest}");
            assert!(sex_titles(&summary).is_empty(), "{sex} {rest}");
        }
        for (rest, want) in [
            (yes, "unknown: fits neither"),
            (no, "unknown. Not checked: the BAM is not a whole genome"),
            ("", "unknown"),
        ] {
            let shown = card("qc", &of("unknown", rest, "null", "ok")).unwrap();
            assert!(
                shown
                    .facts
                    .contains(&strings(["Inferred sex (indexcov)", want])),
                "{want}: {:?}",
                shown.facts
            );
        }
        // The map reads this field on the results body; an older summary has
        // none, and there the declared sex stands in for `unknown`.
        for (rest, want) in [
            (yes, Value::Bool(true)),
            (no, Value::Bool(false)),
            ("", Value::Null),
        ] {
            let body =
                super::super::build_summary("S", &of("unknown", rest, "null", "ok"), None, None);
            assert_eq!(val(val(&body, "person"), "inferred_sex_assessed"), &want);
        }
    }

    #[test]
    fn a_chry_only_step_33_pass_keeps_an_indexcov_sex_mismatch() {
        const DIFFER: &str = "Declared and measured sex differ";
        let with_reason = |reason: &str| {
            Summary::parse(&format!(
                r#"{{
                    "run":{{"declared_sex":"male"}},
                    "sections":{{
                        "coverage":{{"state":"ok","data":{{"mean_depth":30.0,"on_target":false}}}},
                        "sex_check":{{"state":"ok","data":{{"inferred_sex":"female"}}}},
                        "sample_qc":{{"state":"ok","data":{{
                            "declared_sex":"male",
                            "inferred_sex":"male",
                            "sex_check":"ok",
                            "sex_check_reason":"{reason}",
                            "contamination":"ok"
                        }}}}
                    }}
                }}"#
            ))
            .unwrap()
        };

        // Step 33 passed from chrY depth only because chrX could not tell:
        // indexcov's female call is still unresolved and must stay a Trust
        // finding so the headline cannot say the checks raised no flag.
        let chry_only = with_reason(
            "declared male, the reads say male from chrY depth only (0.47 of the depth at 17 chrY sites): chrX could not tell",
        );
        let mut found = Vec::new();
        findings(&chry_only, &mut found);
        let f = found
            .iter()
            .find(|f| f.title == DIFFER && f.level == Level::Trust)
            .unwrap_or_else(|| {
                panic!(
                    "expected Trust finding for indexcov mismatch, got {:?}",
                    titles(&chry_only)
                )
            });
        assert_eq!(
            f.evidence,
            [
                strings(["Declared", "male"]),
                strings(["From the reads (indexcov)", "female"]),
            ]
        );
        let headline: String = crate::headlines::lead(&chry_only, &found)
            .into_iter()
            .map(|p| p.text)
            .collect();
        assert!(
            headline.contains("Read the data-quality section first")
                && headline.contains(DIFFER)
                && !headline.contains("raised no flag"),
            "headline should warn instead of saying checks raised no flag: {headline}"
        );

        // A full chrX-backed step 33 pass still resolves the indexcov mismatch.
        let full_pass = with_reason("declared male, somalier infers male");
        let mut full_found = Vec::new();
        findings(&full_pass, &mut full_found);
        assert!(
            !full_found.iter().any(|f| f.title == DIFFER),
            "full chrX step 33 pass should resolve indexcov mismatch, got {:?}",
            titles(&full_pass)
        );
    }

    fn titles(summary: &Summary) -> Vec<(String, String)> {
        let mut found = Vec::new();
        findings(summary, &mut found);
        found.into_iter().map(|f| (f.id, f.title)).collect()
    }

    #[test]
    fn live_callability_card_matches_the_report() {
        // GENEA reads 89.9%, under the 90% bar; GENEB passed on its body but
        // not on an exon; GENEC's own step did not run, GENED's did.
        let summary = Summary::parse(
            r#"{"sections":{"callability":{"state":"ok","data":{
                "min_depth":10,"min_mapq":20,"min_share":0.9,"catalog_genes":120,"read":116,
                "not_read":[
                    {"gene":"GENEA","hgnc_id":"HGNC:1","reasons":["paralog"],"share":0.8988,"status":"not read"},
                    {"gene":"GENEB","hgnc_id":"HGNC:2","reasons":["paralog"],"share":0.95,"status":"exon not read",
                     "worst_exon":{"exon":"GENEB:exon3","share":0.41}}],
                "not_read_owned":[
                    {"gene":"GENEC","owner":"parascopy","owner_step":"35","owner_status":"not run","share":0.3,"status":"not read"},
                    {"gene":"GENED","owner":"pypgx","owner_step":"32","owner_status":"ran","share":0.8,"status":"not read"}],
                "not_on_reference":[]
            }}}}"#,
        )
        .unwrap();
        let shown = card("callability", &summary).unwrap();
        assert_eq!(
            shown.facts[1..],
            [
                strings(["Not read, no other step calls them", "2"]),
                strings(["Not read here, called by a step of their own", "1"]),
                strings(["Not read here, their own step gave no result", "1"]),
            ]
        );
        let table = shown.table.unwrap();
        assert_eq!(
            val(&table, "rows"),
            &Value::Array(vec![
                strings(["GENEC", "not read", "30.0%", "parascopy (step 35 not run)"]),
                strings(["GENED", "not read", "80.0%", "pypgx (step 32 ran)"]),
                strings(["GENEA", "not read", "89.9%", "paralog"]),
                strings([
                    "GENEB",
                    "exon GENEB:exon3 not read, 41.0%",
                    "95.0%",
                    "paralog"
                ]),
            ])
        );

        // A summary from before owner_status has no confirmed result.
        let summary = Summary::parse(
            r#"{"sections":{"callability":{"state":"ok","data":{
                "min_share":0.9,"catalog_genes":120,"read":119,"not_read":[],
                "not_read_owned":[{"gene":"GENED","owner":"pypgx","share":0.8,"status":"not read"}]
            }}}}"#,
        )
        .unwrap();
        assert_eq!(
            card("callability", &summary).unwrap().facts[2..],
            [
                strings(["Not read here, called by a step of their own", "0"]),
                strings(["Not read here, dedicated caller status unknown", "1"]),
            ]
        );
    }

    /// The ACMG SF and CPIC genes that are not hard to read have a count and
    /// rows of their own; the hard-to-read count leaves them out.
    #[test]
    fn live_callability_shows_the_clinical_genes_apart() {
        let summary = Summary::parse(
            r#"{"sections":{"callability":{"state":"ok","data":{
                "min_share":0.9,"catalog_genes":120,"read":120,"not_read":[],"not_read_owned":[],
                "clinical_panel":{
                    "read":[{"gene":"LDLR","exons":18},{"gene":"BRCA2","exons":26}],
                    "not_read":[{"gene":"TP53","hgnc_id":"HGNC:11998","reasons":["clinical_panel"],
                        "share":0.97,"status":"exon not read",
                        "worst_exon":{"exon":"TP53:exon5","share":0.0}}]}
            }}}}"#,
        )
        .unwrap();
        let shown = card("callability", &summary).unwrap();
        assert_eq!(
            shown.facts,
            [
                strings(["Hard-to-read genes read", "120 of 120"]),
                strings(["Not read, no other step calls them", "0"]),
                strings(["Not read here, called by a step of their own", "0"]),
                strings(["Other ACMG SF and CPIC genes read", "2 of 3"]),
            ]
        );
        assert_eq!(
            val(&shown.table.unwrap(), "rows"),
            &Value::Array(vec![strings([
                "TP53",
                "exon TP53:exon5 not read, 0.0%",
                "97.0%",
                "ACMG SF or CPIC gene"
            ])])
        );
    }

    #[test]
    fn live_callability_shows_body_and_exon_percentage_edges() {
        for (share, display) in [
            (0.8999, "89.9%"),
            (0.89995, "89.9%"),
            (0.9, "90.0%"),
            (0.90004, "90.0%"),
            (0.0, "0.0%"),
            (5e-20, "<0.1%"),
            (0.0009, "<0.1%"),
            (0.001, "0.1%"),
            (1.0, "100.0%"),
            (0.4286, "42.9%"),
        ] {
            let summary = Summary::parse(&format!(
                r#"{{"sections":{{"callability":{{"state":"ok","data":{{
                    "min_share":0.9,"catalog_genes":1,"read":0,"not_read_owned":[],
                    "not_read":[{{"gene":"GENE","reasons":[],"share":{share},"status":"exon not read",
                        "worst_exon":{{"exon":"GENE:exon1","share":{share}}}}}]
                }}}}}}}}"#
            ))
            .unwrap();
            let table = card("callability", &summary).unwrap().table.unwrap();
            let exon = format!("exon GENE:exon1 not read, {display}");
            assert_eq!(
                val(&table, "rows"),
                &Value::Array(vec![strings(["GENE", &exon, display, "."])]),
                "{share}"
            );
        }
    }

    #[test]
    fn live_callability_shows_owned_bodies_and_exons_before_the_table_limit() {
        let ordinary = r#"{"gene":"GENE","reasons":[],"share":0.3,"status":"not read"}"#;
        let genes = (0..201)
            .map(|i| ordinary.replace("GENE", &format!("GENE{i}")))
            .collect::<Vec<_>>()
            .join(",");
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"callability":{{"state":"ok","data":{{
                "min_share":0.9,"catalog_genes":203,"read":0,"not_read":[{genes}],
                "not_read_owned":[
                    {{"gene":"RAN","owner":"pypgx","owner_step":"32","owner_status":"ran",
                      "share":0.89995,"status":"not read",
                      "worst_exon":{{"exon":"RAN:exon2","share":0.4286}}}},
                    {{"gene":"NOTRUN","owner":"parascopy","owner_step":"35","owner_status":"not run",
                      "share":0.95,"status":"exon not read",
                      "worst_exon":{{"exon":"NOTRUN:exon3","share":0.89995}}}}]
            }}}}}}}}"#
        ))
        .unwrap();
        let shown = card("callability", &summary).unwrap();
        let table = shown.table.unwrap();
        let displayed = rows(val(&table, "rows"));
        assert_eq!(
            displayed.len(),
            202,
            "both owned rows and the first 200 ordinary rows"
        );
        assert_eq!(rows(&displayed[201])[0], s("GENE199"));
        assert_eq!(val(&table, "more"), &Value::Int(1));
        assert_eq!(
            &rows(val(&table, "rows"))[..2],
            &[
                strings([
                    "RAN",
                    "exon RAN:exon2 not read, 42.9%",
                    "89.9%",
                    "pypgx (step 32 ran)"
                ]),
                strings([
                    "NOTRUN",
                    "exon NOTRUN:exon3 not read, 89.9%",
                    "95.0%",
                    "parascopy (step 35 not run)"
                ]),
            ]
        );
    }

    #[test]
    fn live_qc_shows_a_thin_pair_as_a_possible_match_beside_a_firm_one() {
        // T: the same person on 12,000 shared sites; U: 0.97 on 300; V:
        // unrelated on 15,000. Identity is `checked`.
        let summary = from_step_33(
            "mixed",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n\
             S\tT\t0.99\t0\t300\t12000\nU\tS\t0.97\t0\t300\t300\nS\tV\t0.1\t9\t300\t15000\n",
        );
        let shown = card("qc", &summary).unwrap();
        let tail = &shown.facts[shown.facts.len() - 2..];
        assert_eq!(
            tail,
            [
                strings([
                    "Genetic match with",
                    "T (0.99) (a duplicate, a sample swap or an identical twin)"
                ]),
                strings([
                    "Possible match to",
                    "U (0.97) (on fewer than 1,000 shared sites)"
                ]),
            ]
        );
        assert!(shown.attention);
        let t = titles(&summary);
        assert_eq!(
            t.iter()
                .map(|(_, title)| title.as_str())
                .collect::<Vec<_>>(),
            [
                "Genetic match with T (0.99)",
                "Possible match to U (0.97) (on fewer than 1,000 shared sites)"
            ],
            "{t:?}"
        );
        assert_ne!(t[0].0, t[1].0, "two findings, two ids: {t:?}");

        // Both pairs on enough sites: one firm finding, no possible one.
        let summary = from_step_33(
            "firm",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n\
             S\tT\t0.99\t0\t300\t12000\nU\tS\t0.95\t0\t300\t1000\n",
        );
        let shown = card("qc", &summary).unwrap();
        assert_eq!(
            shown.facts.last(),
            Some(&strings([
                "Genetic match with",
                "T (0.99), U (0.95) (a duplicate, a sample swap or an identical twin)"
            ]))
        );
        let t = titles(&summary);
        assert_eq!(t.len(), 1, "{t:?}");
        assert_eq!(t[0].1, "Genetic match with T (0.99), U (0.95)");
    }

    #[test]
    fn qc_findings_surface_uncertain_contam_identity_and_karyotype_beside_low_depth() {
        let summary = Summary::parse(
            r#"{"sections":{
                "coverage":{"state":"ok","data":{"mean_depth":14.0}},
                "sex_check":{"state":"ok","data":{"inferred_sex":"male","cn_chrX":2.0,"cn_chrY":1.0,"karyotype":"47,XXY"}},
                "sample_qc":{"state":"ok","data":{
                    "sex_check":"ok",
                    "contamination":"ok","freemix":"0.0010",
                    "contamination_confidence":"uncertain",
                    "contamination_confidence_reason":"FREEMIX rests on 300 markers",
                    "identity":"uncertain","identity_reason":"only 300 shared sites"
                }}
            }}"#,
        )
        .unwrap();
        let mut found = Vec::new();
        findings(&summary, &mut found);
        let ids: Vec<&str> = found.iter().map(|f| f.id.as_str()).collect();
        assert!(ids.iter().any(|id| id.contains("low-depth")), "{ids:?}");
        assert!(
            ids.iter().any(|id| id.contains("contamination")),
            "missing uncertain contamination finding beside low-depth: {ids:?}"
        );
        assert!(
            ids.iter().any(|id| id.contains("identity")),
            "missing uncertain identity finding beside low-depth: {ids:?}"
        );
        assert!(
            ids.iter().any(|id| id.contains("karyotype")),
            "missing 47,XXY karyotype finding beside low-depth: {ids:?}"
        );
    }
}
