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
                let rows = array(d, "genes")?
                    .iter()
                    .map(|g| {
                        let phenotype = val(g, "phenotype");
                        vec![
                            cell(val(g, "gene")),
                            cell(val(g, "diplotype")),
                            if truthy(phenotype) {
                                format!("\"{}\"", text(phenotype))
                            } else {
                                ".".into()
                            },
                            cell(val(g, "status")),
                        ]
                    })
                    .collect();
                out.table(
                    &[
                        "Gene",
                        "Diplotype",
                        "Phenotype (PharmCAT's words)",
                        "Status",
                    ],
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

/// Genes PharmCAT gives a phenotype for that CPIC does not define: the
/// phenotype and its drug guidance come from DPWG.
const DPWG_ONLY: [&str; 1] = ["CYP3A4"];

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    for g in rows(val(data(summary, "cpic"), "genes")) {
        add_row(found, "cpic", Level::Review, || {
            object_row(g)?;
            let status = string(g, "status");
            if !matches!(status, "non-normal" | "ambiguous") {
                return Ok(None);
            }
            let gene = val(g, "gene");
            let name = text(gene);
            let diplotype = text(val(g, "diplotype"));
            let phenotype = text(val(g, "phenotype"));
            let title = if status == "ambiguous" {
                format!("{name}: more than one possible result")
            } else {
                format!("{name}: {phenotype}")
            };
            // PharmCAT also gives phenotypes CPIC does not define; name their source.
            let said = if DPWG_ONLY.contains(&name.as_str()) {
                format!(
                    "{name} {diplotype} reads as \"{phenotype}\", a phenotype from DPWG via PharmCAT: CPIC defines none for {name}. The drugs it bears on are in the step 27 drug report under DPWG guidance; tell whoever prescribes."
                )
            } else {
                format!(
                    "{name} {diplotype} reads as \"{phenotype}\" in PharmCAT's words. The drugs it bears on are in the CPIC report; tell whoever prescribes."
                )
            };
            Ok(Some(
                Finding::new(
                    Level::Medicine,
                    "cpic",
                    &["pgx", &text_or_null(gene)],
                    title,
                    said,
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

    /// PharmCAT's phenotype is credited to PharmCAT, and a CYP3A4 phenotype,
    /// which CPIC does not define, to DPWG.
    #[test]
    fn a_phenotype_names_its_source_and_cyp3a4_names_dpwg() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"warnings":[],"genes":[
            {"gene":"CYP2C19","diplotype":"*1/*2","status":"non-normal","phenotype":"Intermediate Metabolizer"},
            {"gene":"CYP3A4","diplotype":"*1/*22","status":"non-normal","phenotype":"Intermediate Metabolizer"}]}}}}"#,
        )
        .expect("summary");
        let mut found = Vec::new();
        findings(&summary, &mut found);
        assert_eq!(found.len(), 2);
        let text = |gene: &str| {
            found
                .iter()
                .find(|f| f.title.starts_with(gene))
                .map(|f| f.text.clone())
                .expect("a finding")
        };
        let cyp2c19 = text("CYP2C19");
        assert!(cyp2c19.contains("in PharmCAT's words"), "{cyp2c19}");
        assert!(cyp2c19.contains("the CPIC report"), "{cyp2c19}");
        let cyp3a4 = text("CYP3A4");
        assert!(!cyp3a4.contains("CPIC's words"), "{cyp3a4}");
        assert!(!cyp3a4.contains("the CPIC report"), "{cyp3a4}");
        assert!(cyp3a4.contains("from DPWG via PharmCAT"), "{cyp3a4}");
        assert!(cyp3a4.contains("CPIC defines none for CYP3A4"), "{cyp3a4}");
        let out = card("cpic", &summary).expect("CPIC card");
        let table = out.table.expect("CPIC rows");
        let columns = array(&table, "columns").expect("CPIC columns");
        assert!(
            columns.contains(&Value::Str("Phenotype (PharmCAT's words)".into())),
            "{columns:?}"
        );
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
}
