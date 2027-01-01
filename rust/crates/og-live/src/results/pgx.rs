use super::clinvar::text_or_null;
use super::*;
use og_render::sections::{hla, pgx};
use og_summary::pgx_disagreement::{disagreements, shown_warning};

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "pharmcat" => {
            let d = summary.section("pharmcat").data;
            let html_ok = og_summary::pgx_holds::pharmcat_html_allowed(summary.root())
                && truthy(val(d, "html_report"));
            out.fact("PharmCAT report", "Ran");
            out.fact("PharmCAT version", text_or(val(d, "version"), "unknown"));
            out.fact(
                "Its own HTML report",
                if html_ok {
                    "beside it"
                } else if truthy(val(d, "html_report")) {
                    "withheld"
                } else {
                    "not written"
                },
            );
            if let Some(origin) = get(d, "origin").filter(|v| truthy(v)) {
                out.lines.push(cell(origin));
                out.attention = true;
            }
            if html_ok {
                out.links = vec!["pharmcat"];
            }
        }
        "cpic" => {
            let d = summary.section("cpic").data;
            if truthy(val(d, "parse_failed")) {
                out.lines.push(
                    if og_summary::pgx_holds::cpic_undocumented_checked(summary.root()) {
                        "The PharmCAT report could not be parsed: see the CPIC report."
                    } else {
                        "The PharmCAT report could not be parsed."
                    }
                    .to_owned(),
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
                // These are gene-level reference examples, never a dose or
                // a recommendation. HLA needs allele-specific matching and
                // cannot be represented by a gene-wide list.
                let genes = array(d, "genes")?;
                let mut reference = Obj::new();
                let mut seen = std::collections::HashSet::new();
                for g in genes {
                    if string(g, "status") == "unclear" {
                        out.attention = true;
                    }
                    let gene = string(g, "gene");
                    if !seen.insert(gene) {
                        reference.shift_remove(gene);
                        continue;
                    }
                    if !gene.starts_with("HLA-")
                        && string(g, "status") == "non-normal"
                        && !matches!(string(g, "diplotype"), "" | ".")
                        && !matches!(string(g, "phenotype"), "" | ".")
                        && let Some(names) = og_pgx::guidance::static_drugs(gene)
                    {
                        reference.insert(gene.to_owned(), strings(names.split(',')));
                    }
                }
                if array(d, "warnings")?.is_empty() {
                    out.extra("drug_reference", Value::Object(reference));
                }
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
                    &[
                        "Gene",
                        "Diplotype",
                        "Phenotype (PharmCAT's words)",
                        "Status",
                    ],
                    rows,
                );
            }
            let warnings = array(d, "warnings")?;
            out.lines.extend(warnings.iter().map(|w| {
                let w = text(w);
                format!("WARNING: {}", shown_warning(summary.root(), &w))
            }));
            // A gene the two callers disagree on: its guidance is not confirmed.
            if disagreements(summary.root())
                .iter()
                .any(|d| d.warning.is_some())
            {
                out.attention = true;
            }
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

/// Genes PharmCAT gives a phenotype for that CPIC does not define: the
/// phenotype and the drugs listed for it come from DPWG.
const DPWG_ONLY: [&str; 1] = ["CYP3A4"];

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    let origin = val(data(summary, "pharmcat"), "origin");
    let cpic = data(summary, "cpic");
    let disagreements = disagreements(summary.root());
    for g in rows(val(cpic, "genes")) {
        add_row(found, "cpic", Level::Review, || {
            object_row(g)?;
            let status = string(g, "status");
            let gene = val(g, "gene");
            let name = text(gene);
            // A gene step 27 warns that PharmCAT and pypgx disagree on.
            let called = disagreements.iter().find(|d| d.gene == name);
            let disagree = called.filter(|d| d.warning.is_some());
            if !matches!(
                status,
                "non-normal" | "ambiguous" | "incomplete" | "unclear"
            ) && disagree.is_none()
            {
                return Ok(None);
            }
            let diplotype = text(val(g, "diplotype"));
            let phenotype = text(val(g, "phenotype"));
            if status == "unclear" {
                // Step 07 passed no allele: its sentence is the whole result.
                let mut body = phenotype;
                if let Some(review) = pgx::cpic_gene_review(g) {
                    body.push_str(&format!(" {review}."));
                }
                return Ok(Some(
                    Finding::new(
                        Level::Medicine,
                        "cpic",
                        &["pgx", &text_or_null(gene)],
                        format!("{name}: result unclear"),
                        body,
                    )
                    .gene(gene)
                    .detail(name)
                    .evidence_fields(g, &[("Status", "status")])
                    .evidence("Made from", origin),
                ));
            }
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
                let mut body = format!(
                    "PharmCAT never read {unread} that define {name} alleles, so its call {diplotype} is not established and the CPIC report gives no drug guidance for {name}. Before a drug {name} bears on, ask for a clinical test of the gene."
                );
                if let Some(review) = pgx::cpic_gene_review(g) {
                    body.push_str(&format!(" {review}."));
                }
                return Ok(Some(
                    Finding::new(
                        Level::Review,
                        "cpic",
                        &["pgx", &text_or_null(gene)],
                        format!("{name}: positions not read"),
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
                    )
                    .evidence("Made from", origin),
                ));
            }
            let title = match (status, disagree) {
                ("ambiguous", _) => format!("{name}: more than one possible result"),
                ("non-normal", _) => format!("{name}: {phenotype}"),
                (_, Some(d)) if d.pypgx.is_none() => {
                    format!("{name}: PharmCAT and pypgx disagreed in an earlier comparison")
                }
                _ => format!("{name}: PharmCAT and pypgx disagree"),
            };
            // Step 27 gives no drug guidance for an ambiguous gene, so the
            // body must not send the reader to the CPIC report for it.
            // PharmCAT also gives phenotypes CPIC does not define; name their source.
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
            } else if DPWG_ONLY.contains(&name.as_str()) {
                if og_summary::pgx_holds::pharmcat_html_allowed(summary.root()) {
                    format!(
                        "{name} {diplotype} reads as \"{phenotype}\", a phenotype from DPWG via PharmCAT: CPIC defines none for {name}. The step 27 drug report lists the drugs DPWG names for it, without DPWG's recommendations; those are in PharmCAT's HTML report (step 7). Tell whoever prescribes."
                    )
                } else {
                    format!(
                        "{name} {diplotype} reads as \"{phenotype}\", a phenotype from DPWG via PharmCAT: CPIC defines none for {name}. Confirm with clinical testing before relying on this call; tell whoever prescribes."
                    )
                }
            } else if og_summary::pgx_holds::cpic_undocumented_checked(summary.root()) {
                format!(
                    "{name} {diplotype} reads as \"{phenotype}\" in PharmCAT's words. The drugs it bears on are in the CPIC report; tell whoever prescribes."
                )
            } else {
                format!(
                    "{name} {diplotype} reads as \"{phenotype}\" in PharmCAT's words. Confirm with a clinical pharmacogenomics test and tell whoever prescribes."
                )
            };
            // A G6PD Variable result (a woman with one deficient allele) does
            // not say whether her enzyme activity is normal or low. Step 27
            // can append a bracketed note (`Variable [incomplete: ...]`).
            if name == "G6PD" && (phenotype == "Variable" || phenotype.starts_with("Variable [")) {
                body.push_str(" Variable means the genotype cannot tell whether G6PD activity is normal or low (X-inactivation); CPIC bases drug choices on a measured G6PD activity test.");
            }
            if let Some(w) = disagree.and_then(|d| d.warning.as_deref()) {
                body = format!("{body} {w}");
            }
            let pypgx = called
                .and_then(|d| d.pypgx.as_deref())
                .map_or(Value::Null, s);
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
                )
                .evidence("Made from", origin)
                .evidence("pypgx (step 32)", &pypgx),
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
            r#"{"sections":{"pharmcat":{"state":"ok","data":{"undocumented_checked":true,"undocumented_held":false,"html_report":true,"html_report_sha256":"0000000000000000000000000000000000000000000000000000000000000000"}},"cpic":{"state":"ok","data":{"undocumented_checked":true,"undocumented_held":false,"warnings":[],"genes":[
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
        // Step 27 lists the drugs DPWG names, not DPWG's recommendations.
        assert!(!cyp3a4.contains("DPWG guidance"), "{cyp3a4}");
        assert!(cyp3a4.contains("PharmCAT's HTML report"), "{cyp3a4}");
        let out = card("cpic", &summary).expect("CPIC card");
        let table = out.table.expect("CPIC rows");
        let columns = array(&table, "columns").expect("CPIC columns");
        assert!(
            columns.contains(&Value::Str("Phenotype (PharmCAT's words)".into())),
            "{columns:?}"
        );
    }

    fn cpic_finding(gene: &str, diplotype: &str, phenotype: &str) -> Finding {
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"undocumented_checked":true,"genes":[{{"gene":"{gene}","diplotype":"{diplotype}","status":"non-normal","phenotype":"{phenotype}"}}]}}}}}}}}"#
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
            "G6PD A- reads as \"Deficient\" in PharmCAT's words. The drugs it bears on are in the CPIC report; tell whoever prescribes."
        );
    }

    #[test]
    fn an_incomplete_gene_is_a_finding_beside_a_non_normal_one() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"undocumented_checked":true,"incomplete":1,"warnings":[],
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

    /// Step 27's WARNING for CYP2C19 (PharmCAT *1/*1 Normal, pypgx *1/*2
    /// Intermediate) and the comparison's conflict: the CPIC card asks for
    /// attention and shows it, and CYP2C19, normal in PharmCAT's call, gets
    /// a finding that names the disagreement and pypgx's call.
    #[test]
    fn a_gene_the_two_callers_disagree_on_is_flagged_on_the_cpic_result() {
        let warning = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer). PharmCAT's guidance for clopidogrel is not confirmed by pypgx: confirm CYP2C19 with a clinical test before acting on it.";
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"undocumented_checked":true,"warnings":["{warning}"],
            "genes":[{{"gene":"CYP2C19","diplotype":"*1/*1","status":"normal","phenotype":"Normal Metabolizer"}},
                     {{"gene":"CYP2C9","diplotype":"*1/*1","status":"normal","phenotype":"Normal Metabolizer"}}]}}}},
            "pypgx":{{"state":"ok","data":{{"comparison":{{"conflicts":1,
                "conflict_genes":[{{"gene":"CYP2C19","pharmcat":"*1/*1","pypgx":"*1/*2"}}]}}}}}}}}}}"#
        ))
        .expect("summary");
        let out = card("cpic", &summary).expect("CPIC card");
        assert!(out.attention);
        assert!(
            out.lines.contains(&format!("WARNING: {warning}")),
            "{:?}",
            out.lines
        );
        let mut found = Vec::new();
        findings(&summary, &mut found);
        let titles: Vec<&str> = found.iter().map(|f| f.title.as_str()).collect();
        assert_eq!(titles, ["CYP2C19: PharmCAT and pypgx disagree"]);
        assert!(found[0].text.contains(warning), "{}", found[0].text);
        let evidence = format!("{:?}", found[0].evidence);
        assert!(
            evidence.contains("pypgx (step 32)") && evidence.contains("*1/*2"),
            "{evidence}"
        );
        // Without the warning, a normal call stays without a finding.
        let calm = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"undocumented_checked":true,"warnings":[],
            "genes":[{"gene":"CYP2C19","diplotype":"*1/*1","status":"normal","phenotype":"Normal Metabolizer"}]}}}}"#,
        )
        .expect("summary");
        assert!(!card("cpic", &calm).expect("card").attention);
        let mut none = Vec::new();
        findings(&calm, &mut none);
        assert!(none.is_empty());
    }

    /// Step 32 alone ran again: the comparison is gone and the finding stays.
    /// It says that the comparison is an earlier one, and gives no pypgx
    /// diplotype as evidence.
    #[test]
    fn a_disagreement_of_an_earlier_comparison_stays_a_finding() {
        let warning = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer).";
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"undocumented_checked":true,"warnings":["{warning}"],
            "genes":[{{"gene":"CYP2C19","diplotype":"*1/*1","status":"normal","phenotype":"Normal Metabolizer"}}]}}}},
            "pypgx":{{"state":"ok","data":{{"genes_called":1}}}}}}}}"#
        ))
        .expect("summary");
        let said = format!("{}: {warning}", og_summary::pgx_disagreement::EARLIER);
        let out = card("cpic", &summary).expect("CPIC card");
        assert!(out.attention);
        assert!(
            out.lines.contains(&format!("WARNING: {said}")),
            "{:?}",
            out.lines
        );
        let mut found = Vec::new();
        findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        assert_eq!(
            found[0].title,
            "CYP2C19: PharmCAT and pypgx disagreed in an earlier comparison"
        );
        assert!(found[0].text.ends_with(&said), "{}", found[0].text);
        let evidence = format!("{:?}", found[0].evidence);
        assert!(!evidence.contains("*1/*2"), "{evidence}");
    }

    #[test]
    fn an_ambiguous_gene_promises_no_drug_guidance() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"undocumented_checked":true,"ambiguous":1,"warnings":[],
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

    /// The live CPIC card shows step 27's whole phenoconversion warning,
    /// with what the converted phenotype is not for.
    #[test]
    fn a_phenoconversion_warning_keeps_its_own_inhibitor_qualification() {
        let warning = "CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by paroxetine), activity score adjusted to 0. Not for paroxetine itself: CPIC's SSRI guideline allows for paroxetine's own CYP2D6 inhibition, so read its guidance with the genotype phenotype.";
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"undocumented_checked":true,"warnings":["{warning}"],
            "genes":[{{"gene":"CYP2D6","diplotype":"*1/*2","status":"normal",
            "phenotype":"Normal Metabolizer"}}]}}}}}}}}"#
        ))
        .expect("summary");
        let out = card("cpic", &summary).expect("CPIC card");
        assert!(
            out.lines.contains(&format!("WARNING: {warning}")),
            "{:?}",
            out.lines
        );
    }

    #[test]
    fn unchecked_cpic_calls_have_no_drug_reference() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"warnings":[],"genes":[
            {"gene":"CYP2D6","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"}
            ]}}}}"#,
        )
        .expect("summary");
        let out = card("cpic", &summary).expect("CPIC card");
        assert!(!out.extra.contains_key("drug_reference"));
    }

    #[test]
    fn reference_names_are_limited_to_an_unambiguous_reported_call() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"undocumented_checked":true,"warnings":[],"genes":[
            {"gene":"CYP2D6","diplotype":"*1/*3","phenotype":"Intermediate Metabolizer","status":"non-normal"},
            {"gene":"CYP2C19","diplotype":"*1/*1","phenotype":"Normal","status":"incomplete"},
            {"gene":"CYP2C9","diplotype":"*1/*3","phenotype":"Uncertain","status":"ambiguous"},
            {"gene":"HLA-B","diplotype":"*57:01/*01:01","phenotype":"*57:01 positive","status":"non-normal"},
            {"gene":"TPMT","diplotype":".","phenotype":"Low","status":"non-normal"},
            {"gene":"DPYD","diplotype":"*1/*2","phenotype":"Low","status":"non-normal"},{"gene":"DPYD","status":"unclassified"}
            ]}}}}"#,
        )
        .expect("summary");
        let out = card("cpic", &summary).expect("CPIC card");
        let names = out.extra.get("drug_reference").expect("drug names");
        assert!(array(names, "CYP2D6").unwrap().contains(&s("codeine")));
        for gene in ["CYP2C19", "CYP2C9", "DPYD", "TPMT", "HLA-B"] {
            assert!(get(names, gene).is_none());
        }
    }

    #[test]
    fn incomplete_cpic_calls_set_attention_and_are_counted_and_named() {
        let summary = Summary::parse(
            r#"{"sections":{"cpic":{"state":"ok","data":{"undocumented_checked":true,"incomplete":1,"warnings":[],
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
    #[test]
    fn the_origin_of_the_pharmcat_report_stands_on_its_card_and_findings() {
        let note = "Origin not recorded: why it matters.";
        for (status, origin, says) in [
            (format!(r#","origin":"{note}""#), true),
            (String::new(), false),
        ]
        .into_iter()
        .flat_map(|(origin, says)| {
            ["non-normal", "ambiguous", "incomplete", "unclear"].map(|s| (s, origin.clone(), says))
        }) {
            let summary = Summary::parse(&format!(
                r#"{{"sections":{{"pharmcat":{{"state":"ok","data":{{"version":"3.4.0"{origin}}}}},
                "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"genes":[{{"gene":"CYP2C19","diplotype":"*1/*2",
                "status":"{status}","phenotype":"Intermediate Metabolizer"}}]}}}}}}}}"#
            ))
            .expect("summary");
            let card = card("pharmcat", &summary).expect("PharmCAT card");
            assert_eq!(card.lines.contains(&plain(note)), says);
            assert_eq!(card.attention, says);
            let mut found = Vec::new();
            findings(&summary, &mut found);
            assert_eq!(
                found[0].evidence.contains(&strings(["Made from", note])),
                says,
                "{status}"
            );
        }
    }

    /// PharmCAT 3.4.0 names no VKORC1 phenotype; step 27 derives the -1639
    /// genotype and marks it (the 3.4.0 fixture carries C/T at rs9923231). The
    /// card row and the finding show the genotype with its derivation.
    #[test]
    fn a_derived_vkorc1_genotype_keeps_its_derivation_on_the_live_page() {
        let derived = "-1639 GA [derived from the called rs9923231 genotype; \
                       PharmCAT 3.3 and later assign VKORC1 no phenotype]";
        let summary = Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"undocumented_checked":true,"non_normal":1,"warnings":[],
            "genes":[{{"gene":"VKORC1","diplotype":"rs9923231 reference (C)/rs9923231 variant (T)",
            "status":"non-normal","phenotype":"{derived}"}}]}}}}}}}}"#
        ))
        .expect("summary");
        let out = card("cpic", &summary).expect("CPIC card");
        let table = out.table.expect("CPIC rows");
        let rows = array(&table, "rows").expect("CPIC rows");
        assert_eq!(
            rows,
            &[strings([
                "VKORC1",
                "rs9923231 reference (C)/rs9923231 variant (T)",
                &format!("\"{derived}\""),
                "non-normal",
            ])]
        );
        let mut found = Vec::new();
        findings(&summary, &mut found);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].title, format!("VKORC1: {derived}"));
        assert!(found[0].text.contains(derived), "{}", found[0].text);
    }

    #[test]
    fn unverified_pgx_summary_withholds_pharmcat_html_link_and_holds_calls() {
        let summary = Summary::parse(
            r#"{"sections":{
                "pharmcat":{"state":"ok","data":{"version":"3.4.0","html_report":true}},
                "cpic":{"state":"ok","data":{"warnings":[],"genes":[
                    {"gene":"CYP3A4","diplotype":"*1/*22","status":"non-normal","phenotype":"Intermediate Metabolizer"}
                ]}}
            }}"#,
        )
        .expect("summary");
        let pc = card("pharmcat", &summary).expect("PharmCAT card");
        assert!(
            pc.links.is_empty(),
            "unverified pharmcat link must be withheld"
        );
        assert!(
            pc.facts
                .contains(&strings(["Its own HTML report", "withheld"])),
            "{:?}",
            pc.facts
        );
        let mut found = Vec::new();
        findings(&summary, &mut found);
        assert!(found.is_empty(), "unverified CYP3A4 must be held");
    }

    /// A CPIC summary whose genes step 27 marked with this call source.
    fn sourced(source: &str) -> Summary {
        Summary::parse(&format!(
            r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"undocumented_checked":true,"non_normal":1,"warnings":[],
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
