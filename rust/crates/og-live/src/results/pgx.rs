use super::clinvar::text_or_null;
use super::*;
use og_render::sections::{hla, pgx};

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "pharmcat" => {
            let d = summary.section("pharmcat").data;
            out.fact("PharmCAT report", "Ran");
            out.fact("PharmCAT version", text_or(val(d, "version"), "unknown"));
            out.fact(
                "Its own HTML report",
                if truthy(val(d, "html_report")) {
                    "beside it"
                } else {
                    "not written"
                },
            );
            out.links = vec!["pharmcat"];
        }
        "cpic" => {
            let d = summary.section("cpic").data;
            if truthy(val(d, "parse_failed")) {
                out.lines.push(
                    "The PharmCAT report could not be parsed: see the CPIC report.".to_owned(),
                );
                out.attention = true;
            } else {
                for (label, key) in [
                    ("Genes with a changed-function phenotype", "non_normal"),
                    ("Genes with more than one possible result", "ambiguous"),
                    ("Genes not called", "not_called"),
                ] {
                    out.fact(label, get(d, key).map_or_else(|| "0".into(), cell));
                }
                if let Some(incomplete) =
                    get(d, "incomplete").filter(|v| matches!(v, Value::Int(n) if *n > 0))
                {
                    out.fact(pgx::CPIC_INCOMPLETE_LABEL, cell(incomplete));
                    out.attention = true;
                }
                let genes = array(d, "genes")?;
                // Calls step 27 marked as array data or of unknown source.
                if let Some(review) = pgx::cpic_source_review(genes) {
                    out.fact("Call source", review);
                    out.attention = true;
                }
                let rows = genes
                    .iter()
                    .map(|g| {
                        let phenotype = val(g, "phenotype");
                        let mut shown = if truthy(phenotype) {
                            format!("\"{}\"", text(phenotype))
                        } else {
                            ".".into()
                        };
                        if let Some(review) = pgx::cpic_gene_review(g) {
                            shown.push_str(&format!(" [{review}]"));
                        }
                        vec![
                            cell(val(g, "gene")),
                            cell(val(g, "diplotype")),
                            shown,
                            cell(val(g, "status")),
                        ]
                    })
                    .collect();
                out.table(
                    &["Gene", "Diplotype", "Phenotype (CPIC's words)", "Status"],
                    rows,
                );
            }
            out.lines.extend(
                array(d, "warnings")?
                    .iter()
                    .map(|w| format!("WARNING: {}", text(w))),
            );
        }
        "cyp2d6" => {
            let d = summary.get("cyp2d6").unwrap_or(&Value::Null);
            let rows = fields(val(d, "calls"))
                .map(|(k, v)| {
                    let name = match k {
                        "PharmCAT" => "PharmCAT (step 36's call)",
                        other => other,
                    };
                    vec![name.to_owned(), text_or(v, "not run")]
                })
                .collect();
            out.table(&["Caller", "CYP2D6"], rows);
            let agree = val(d, "agree");
            out.fact(
                "pypgx and Cyrius agree",
                if truthy(agree) {
                    "yes"
                } else if *agree == Value::Bool(false) {
                    "no"
                } else {
                    "fewer than two usable calls"
                },
            );
            if truthy(d) {
                let verdict = pgx::cyp2d6_verdict(d)?;
                if !verdict.is_empty() {
                    out.fact("Step 36", verdict);
                }
            }
            let pypgx = summary.section("pypgx");
            if pypgx.state.ran() {
                out.lines = pgx::pypgx_lines(&pypgx)?;
            }
            out.attention = *agree == Value::Bool(false);
            if let Some(warning) = pgx::cyp2d6_weak_evidence(&pypgx)? {
                out.lines.push(warning);
                out.attention = true;
            }
        }
        "hla" => {
            let d = summary.section("hla").data;
            let dbs = summary.get("databases").unwrap_or(&Value::Null);
            out.fact("HLA database", text_or(val(dbs, "hla_database"), "unknown"));
            let rows = array(d, "loci")?
                .iter()
                .map(|l| Ok(vec![cell(val(l, "gene")), cell(&s(&hla::hla_text(l)?))]))
                .collect::<Read<_>>()?;
            out.table(&["Gene", "Alleles (T1K quality)"], rows);
            out.lines = hla::hla_derived_lines(get(d, "derived"))?;
        }
        "locityper" => {
            let d = summary.section("locityper").data;
            let loci = array(d, "loci")?;
            out.fact(
                "Loci called",
                format!("{} of {}", default(d, "called", "0"), loci.len()),
            );
            out.fact(
                "Passing the authors' filter",
                get(d, "passed").map_or_else(|| "0".into(), cell),
            );
            out.fields_table(
                &[
                    "Locus",
                    "Panel haplotypes",
                    "Quality",
                    "Filter",
                    "Primary caller",
                ],
                loci,
                &["locus", "genotype", "quality", "filter", "primary"],
            );
        }
        _ => unreachable!(),
    }
    Ok(out)
}

/// How step 27 marks a phenotype that rests on unread positions.
const UNREAD_MARK: &str = "[incomplete: positions not read: ";

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    for g in rows(val(data(summary, "cpic"), "genes")) {
        add_row(found, "cpic", Level::Review, || {
            object_row(g)?;
            let status = string(g, "status");
            if !matches!(status, "non-normal" | "ambiguous" | "incomplete") {
                return Ok(None);
            }
            let gene = val(g, "gene");
            let name = text(gene);
            let diplotype = text(val(g, "diplotype"));
            let phenotype = text(val(g, "phenotype"));
            if status == "incomplete" {
                // Step 27 left its drug guidance out: the call rests on
                // allele-defining positions PharmCAT never read. The heading
                // does not repeat the normal-looking phenotype.
                let unread = phenotype
                    .split_once(UNREAD_MARK)
                    .and_then(|(_, rest)| rest.split_once(']'))
                    .map_or_else(
                        || "positions".to_owned(),
                        |(list, _)| format!("positions ({list})"),
                    );
                return Ok(Some(Finding::new(Level::Review, "cpic", &["pgx", &text_or_null(gene)], format!("{name}: positions not read"),
                    format!("PharmCAT never read {unread} that define {name} alleles, so its call {diplotype} is not established and the CPIC report gives no drug guidance for {name}. Before a drug {name} bears on, ask for a clinical test of the gene."))
                    .gene(gene).detail(format!("{name} {diplotype}"))
                    .evidence_fields(g, &[("Diplotype", "diplotype"), ("Phenotype", "phenotype"), ("Status", "status")])));
            }
            let title = if status == "ambiguous" {
                format!("{name}: more than one possible result")
            } else {
                format!("{name}: {phenotype}")
            };
            // Step 27 gives no drug guidance for an ambiguous gene, so the
            // body must not send the reader to the CPIC report for it.
            let mut body = if status == "ambiguous" {
                let n = diplotype
                    .rsplit_once(" (1 of ")
                    .and_then(|(_, r)| r.strip_suffix(" possible)"))
                    .unwrap_or("several");
                let list = phenotype
                    .strip_prefix("ambiguous: one of ")
                    .unwrap_or(&phenotype);
                format!(
                    "PharmCAT could not choose between {n} possible {name} diplotypes with different phenotypes ({list}). No drug guidance is given for {name}; a clinical test can settle it."
                )
            } else {
                format!(
                    "{name} {diplotype} reads as \"{phenotype}\" in CPIC's words. The drugs it bears on are in the CPIC report; tell whoever prescribes."
                )
            };
            // A G6PD Variable result (a woman with one deficient allele) does
            // not say whether her enzyme activity is normal or low. Step 27
            // can append a bracketed note (`Variable [incomplete: ...]`).
            if name == "G6PD" && (phenotype == "Variable" || phenotype.starts_with("Variable [")) {
                body.push_str(" Variable means the genotype cannot tell whether G6PD activity is normal or low (X-inactivation); CPIC bases drug choices on a measured G6PD activity test.");
            }
            // A call step 27 marked as array data or of unknown source says
            // so, before anyone acts on it.
            if let Some(review) = pgx::cpic_gene_review(g) {
                body.push_str(&format!(" {review}."));
            }
            Ok(Some(
                Finding::new(
                    Level::Medicine,
                    "cpic",
                    &["pgx", &text_or_null(gene)],
                    title,
                    body,
                )
                .gene(gene)
                .detail(format!("{name} {diplotype}"))
                .evidence_fields(
                    g,
                    &[
                        ("Diplotype", "diplotype"),
                        ("Phenotype", "phenotype"),
                        ("Status", "status"),
                    ],
                ),
            ))
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cpic_finding(gene: &str, diplotype: &str, phenotype: &str) -> Finding {
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"genes":[{{"gene":"{gene}","diplotype":"{diplotype}","status":"non-normal","phenotype":"{phenotype}"}}]}}}}}}}}"#
        ))
        .expect("summary");
        let mut found = Vec::new();
        findings(&summary, &mut found);
        assert_eq!(found.len(), 1, "one finding");
        found.remove(0)
    }

    #[test]
    fn a_g6pd_variable_result_says_activity_needs_a_test() {
        let variable = cpic_finding("G6PD", "B/A-", "Variable");
        assert!(
            variable.text.ends_with(
                "Variable means the genotype cannot tell whether G6PD activity is normal or low (X-inactivation); CPIC bases drug choices on a measured G6PD activity test."
            ),
            "{}",
            variable.text
        );
        // Step 27 appends an unread-position note to the phenotype it shows,
        // and the summary keeps that string; the result is still Variable.
        let annotated = cpic_finding(
            "G6PD",
            "B/A-",
            "Variable [incomplete: positions not read: c.202G>A]",
        );
        assert!(
            annotated.text.ends_with(
                "Variable means the genotype cannot tell whether G6PD activity is normal or low (X-inactivation); CPIC bases drug choices on a measured G6PD activity test."
            ),
            "{}",
            annotated.text
        );
        let deficient = cpic_finding("G6PD", "A-", "Deficient");
        assert_eq!(
            deficient.text,
            "G6PD A- reads as \"Deficient\" in CPIC's words. The drugs it bears on are in the CPIC report; tell whoever prescribes."
        );
    }

    #[test]
    fn an_incomplete_gene_is_a_finding_beside_a_non_normal_one() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"incomplete":1,"warnings":[],
            "genes":[{"gene":"CYP3A5","diplotype":"*3/*3","status":"non-normal",
            "phenotype":"Poor Metabolizer"},
            {"gene":"CYP2C19","diplotype":"*1/*1","status":"incomplete",
            "phenotype":"Normal Metabolizer [incomplete: positions not read: rs4244285]"}]}}}}"#,
        )
        .expect("summary");
        let mut found = Vec::new();
        findings(&summary, &mut found);
        let got: Vec<(Level, &str)> = found
            .iter()
            .filter(|f| f.card == "cpic")
            .map(|f| (f.level, f.title.as_str()))
            .collect();
        assert_eq!(
            got,
            [
                (Level::Medicine, "CYP3A5: Poor Metabolizer"),
                (Level::Review, "CYP2C19: positions not read"),
            ]
        );
        let f = found
            .iter()
            .find(|f| f.title == "CYP2C19: positions not read")
            .expect("CYP2C19 finding");
        assert!(f.text.contains("rs4244285"), "{}", f.text);
        assert!(f.text.contains("no drug guidance"), "{}", f.text);
        assert!(f.text.contains("not established"), "{}", f.text);
        assert!(
            !f.title.contains("Normal"),
            "the heading does not repeat the normal-looking phenotype"
        );
    }

    #[test]
    fn an_ambiguous_gene_promises_no_drug_guidance() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"ambiguous":1,"warnings":[],
            "genes":[{"gene":"CYP2C19","diplotype":"*1/*2 (1 of 2 possible)","status":"ambiguous",
            "phenotype":"ambiguous: one of Normal Metabolizer, Intermediate Metabolizer"}]}}}}"#,
        )
        .expect("summary");
        let mut found = Vec::new();
        findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        assert_eq!(
            found[0].text,
            "PharmCAT could not choose between 2 possible CYP2C19 diplotypes with different \
             phenotypes (Normal Metabolizer, Intermediate Metabolizer). No drug guidance is \
             given for CYP2C19; a clinical test can settle it."
        );
        assert!(!found[0].text.contains("CPIC report"));
    }

    #[test]
    fn incomplete_cpic_calls_set_attention_and_are_counted_and_named() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"incomplete":1,"warnings":[],
            "genes":[{"gene":"CYP2C19","diplotype":"*1/*1","status":"incomplete",
            "phenotype":"Normal Metabolizer [incomplete: positions not read: rs4244285]"}]}}}}"#,
        )
        .expect("summary");
        let out = card("cpic", &summary).expect("CPIC card");
        assert!(out.attention);
        assert!(out.facts.contains(&strings([
            "Genes called with positions PharmCAT never read (no drug guidance)",
            "1",
        ])));
        let table = out.table.expect("CPIC rows");
        let rows = array(&table, "rows").expect("CPIC rows");
        assert_eq!(
            rows,
            &[strings([
                "CYP2C19",
                "*1/*1",
                "\"Normal Metabolizer [incomplete: positions not read: rs4244285]\"",
                "incomplete",
            ])]
        );
    }

    /// A CPIC summary whose genes step 27 marked with this call source.
    fn sourced(source: &str) -> Summary {
        Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"non_normal":1,"warnings":[],
            "genes":[{{"gene":"DPYD","diplotype":"*1/*2A","status":"non-normal",
            "phenotype":"Intermediate Metabolizer"{source}}}]}}}}}}}}"#
        ))
        .expect("summary")
    }

    /// Array data (or an unknown source) on the live page: the CPIC card
    /// names it and marks the row, and the gene's finding says it before
    /// anyone acts on it; a summary without call_source shows neither.
    #[test]
    fn cpic_calls_from_array_data_are_marked_on_the_card_and_the_finding() {
        let review = "Genotyping array call. Confirm with clinical testing";
        let chip = sourced(r#","call_source":"genotyping array""#);
        let out = card("cpic", &chip).expect("CPIC card");
        assert!(out.attention, "the card asks for attention");
        assert!(out.facts.contains(&strings(["Call source", review])));
        let table = out.table.expect("CPIC rows");
        let rows = array(&table, "rows").expect("CPIC rows");
        assert_eq!(
            rows,
            &[strings([
                "DPYD",
                "*1/*2A",
                &format!("\"Intermediate Metabolizer\" [{review}]"),
                "non-normal",
            ])]
        );
        let mut found = Vec::new();
        findings(&chip, &mut found);
        assert_eq!(found.len(), 1);
        assert!(
            found[0].text.ends_with(&format!(" {review}.")),
            "the finding says it: {}",
            found[0].text
        );

        let unknown = sourced(r#","call_source":"unknown""#);
        let mut found = Vec::new();
        findings(&unknown, &mut found);
        assert!(
            found[0].text.ends_with(&format!(
                " {}.",
                og_summary::collect::pgx::UNKNOWN_SOURCE_REVIEW
            )),
            "a call of unknown source says it: {}",
            found[0].text
        );

        let plain = sourced("");
        let out = card("cpic", &plain).expect("CPIC card");
        assert!(!out.facts.contains(&strings(["Call source", review])));
        let mut found = Vec::new();
        findings(&plain, &mut found);
        assert!(
            !found[0].text.contains(review),
            "control: no call source, no note"
        );
    }
}
