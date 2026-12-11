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
            // A drug-safety allele found or unresolved, or HLA-A or HLA-B
            // kept from PharmCAT, is worth a look whatever CPIC says.
            out.attention = !hla_withheld(d).is_empty()
                || hla_drug_alleles(d)
                    .any(|a| matches!(string(a, "state"), "present" | "uncertain"));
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

/// The HLA genes step 36 passes to PharmCAT as outside calls.
const PHARMCAT_HLA: [&str; 2] = ["HLA-A", "HLA-B"];

/// An HLA gene step 36 did not pass to PharmCAT: why, and the research
/// calls it weighed (`None` without its table).
struct Withheld<'a> {
    gene: &'a str,
    reason: &'a str,
    calls: Option<&'a str>,
}

/// HLA-A and HLA-B step 36 did not pass to PharmCAT: its own decision when
/// the summary carries its table, which also withholds a gene OptiType was
/// needed for and did not confirm; else T1K's rules alone.
fn hla_withheld(d: &Value) -> Vec<Withheld<'_>> {
    if let Value::Array(step36) = val(d, "step36") {
        return step36
            .iter()
            .filter(|r| PHARMCAT_HLA.contains(&string(r, "gene")) && !truthy(val(r, "passed")))
            .map(|r| Withheld {
                gene: string(r, "gene"),
                reason: Some(string(r, "reason"))
                    .filter(|r| !r.is_empty())
                    .unwrap_or("step 36 gave no reason"),
                calls: Some(string(r, "evidence")).filter(|e| !e.is_empty() && *e != "-"),
            })
            .collect();
    }
    rows(val(d, "loci"))
        .iter()
        .filter(|l| {
            PHARMCAT_HLA.contains(&string(l, "gene")) && truthy(val(l, "withheld_from_pharmcat"))
        })
        .map(|l| Withheld {
            gene: string(l, "gene"),
            reason: withheld_reason(l),
            calls: None,
        })
        .collect()
}

/// The rows of bin/hla_alleles.tsv that name a drug reaction.
fn hla_drug_alleles(d: &Value) -> impl Iterator<Item = &Value> {
    rows(val(val(d, "derived"), "alleles"))
        .iter()
        .filter(|a| string(a, "kind") == "drug")
}

/// `HLA-B` for `B*57:01`.
fn hla_gene(allele: &str) -> String {
    format!("HLA-{}", allele.split('*').next().unwrap_or_default())
}

/// Why step 36 kept a locus from PharmCAT, as the report says it.
fn withheld_reason(locus: &Value) -> &'static str {
    if truthy(val(locus, "conflicting_t1k_rows")) {
        "T1K reported conflicting rows"
    } else if truthy(val(locus, "low_confidence")) {
        "T1K quality 0 or below"
    } else {
        "tied candidates or an expression suffix"
    }
}

/// HLA drug-safety alleles the CPIC findings do not cover: a drug allele
/// T1K found when no CPIC finding names its gene, an allele T1K could not
/// resolve, and HLA-A or HLA-B kept from PharmCAT. Absence from research
/// typing is never read as a negative.
fn hla_findings(summary: &Summary, found: &mut Vec<Finding>) {
    let d = data(summary, "hla");
    // CPIC's non-normal or ambiguous HLA rows: a T1K allele is CPIC's to
    // report only when the row names that allele positive (an ambiguous row:
    // names it at all). Another allele of the gene, for another drug, is not.
    let cpic_rows: Vec<&Value> = rows(val(data(summary, "cpic"), "genes"))
        .iter()
        .filter(|g| matches!(string(g, "status"), "non-normal" | "ambiguous"))
        .collect();
    let covered = |allele: &str| {
        let gene = hla_gene(allele);
        let star = allele.find('*').map_or(allele, |i| &allele[i..]);
        cpic_rows.iter().any(|g| {
            string(g, "gene") == gene && {
                let phenotype = string(g, "phenotype");
                let named = |text: &str| {
                    text.split(|c: char| c.is_whitespace() || ";/,()".contains(c))
                        .any(|t| t == star)
                };
                phenotype
                    .split(';')
                    .any(|part| named(part) && part.contains("positive"))
                    || (string(g, "status") == "ambiguous"
                        && (named(phenotype) || named(string(g, "diplotype"))))
            }
        })
    };
    // Step 08's OptiType check of a class I gene that disagrees with T1K.
    let optitype_disagrees = |gene: &str| {
        rows(val(val(d, "optitype"), "genes"))
            .iter()
            .find(|r| string(r, "gene") == gene && string(r, "agree") == "no")
    };
    let withheld = hla_withheld(d);
    for locus in &withheld {
        add_row(found, "hla", Level::Review, || {
            let gene = locus.gene;
            let alleles: Vec<String> = hla_drug_alleles(d)
                .filter(|a| hla_gene(string(a, "allele")) == gene)
                .map(|a| {
                    let state = string(a, "state");
                    if matches!(state, "present" | "uncertain") {
                        format!(
                            "{} ({}; T1K: {state})",
                            string(a, "allele"),
                            string(a, "association")
                        )
                    } else {
                        format!("{} ({})", string(a, "allele"), string(a, "association"))
                    }
                })
                .collect();
            let mut bears = if alleles.is_empty() {
                String::new()
            } else {
                format!(
                    " Alleles of this gene that bear on drugs: {}.",
                    alleles.join("; ")
                )
            };
            if let Some(calls) = locus.calls {
                bears.push_str(&format!(" The research calls step 36 weighed: {calls}."));
            }
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "hla",
                    &["pgx", "hla", "withheld", gene],
                    format!("{gene}: not passed to PharmCAT"),
                    format!(
                        "Step 36 did not pass the HLA typing of {gene} to PharmCAT ({}), so the CPIC report gives no drug guidance for {gene}.{bears} Before one of these drugs, ask for a clinical HLA test.",
                        locus.reason
                    ),
                )
                .gene(&s(gene)),
            ))
        });
    }
    for a in hla_drug_alleles(d) {
        let allele = string(a, "allele");
        let gene = hla_gene(allele);
        let state = string(a, "state");
        let association = string(a, "association");
        let is_withheld = withheld.iter().any(|l| l.gene == gene);
        let finding = match (state, optitype_disagrees(&gene)) {
            // Step 36 kept the gene from PharmCAT: the withheld finding
            // names this allele.
            ("present", _) if is_withheld => continue,
            ("present", Some(ot)) => Finding::new(
                Level::Review,
                "hla",
                &["pgx", "hla", allele],
                format!("HLA-{allele}: T1K and OptiType disagree"),
                format!(
                    "HLA typing (T1K) found {allele}, linked to {association}, but OptiType typed {gene} differently (T1K {}, OptiType {}), so the call is unresolved and was not passed to PharmCAT. Before one of these drugs, ask for a clinical HLA test, and tell whoever prescribes.",
                    string(ot, "t1k"),
                    string(ot, "optitype")
                ),
            ),
            ("present", None) if !covered(allele) => Finding::new(
                Level::Medicine,
                "hla",
                &["pgx", "hla", allele],
                format!("HLA-{allele}: {association}"),
                format!(
                    "HLA typing (T1K) found {allele}, linked to {association}. The CPIC report has no result for {gene} that covers it. This is research typing: before one of these drugs, ask for a clinical HLA test, and tell whoever prescribes."
                ),
            ),
            ("uncertain", _) if !is_withheld => Finding::new(
                Level::Review,
                "hla",
                &["pgx", "hla", allele],
                format!("HLA-{allele}: not resolved"),
                format!(
                    "HLA typing could not tell whether you carry {allele}, linked to {association}. Before one of these drugs, ask for a clinical HLA test."
                ),
            ),
            _ => continue,
        };
        found.push(
            finding
                .gene(&s(&gene))
                .detail(format!("HLA-{allele} {}", state))
                .evidence_fields(
                    a,
                    &[
                        ("Allele", "allele"),
                        ("State", "state"),
                        ("Study", "citation"),
                    ],
                ),
        );
    }
}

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
            Ok(Some(Finding::new(Level::Medicine, "cpic", &["pgx", &text_or_null(gene)], title,
                format!("{name} {diplotype} reads as \"{phenotype}\" in CPIC's words. The drugs it bears on are in the CPIC report; tell whoever prescribes."))
                .gene(gene).detail(format!("{name} {diplotype}"))
                .evidence_fields(g, &[("Diplotype", "diplotype"), ("Phenotype", "phenotype"), ("Status", "status")])))
        });
    }
    hla_findings(summary, found);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A summary with HLA-B typed as `b` (state of each drug allele in
    /// `states`, withheld when `withheld`) and CPIC's HLA-B row `cpic`.
    fn hla_summary(states: &[(&str, &str)], withheld: bool, cpic: &str) -> Summary {
        hla_summary_with(states, withheld, cpic, "null")
    }

    /// [`hla_summary`] with step 08's OptiType block `optitype` (JSON).
    fn hla_summary_with(
        states: &[(&str, &str)],
        withheld: bool,
        cpic: &str,
        optitype: &str,
    ) -> Summary {
        let alleles: Vec<String> = states
            .iter()
            .map(|(a, st)| {
                format!(
                    r#"{{"allele":"{a}","kind":"drug","association":"a drug reaction","pmids":"1","citation":"Study 2000, J","state":"{st}","reason":""}}"#
                )
            })
            .chain(std::iter::once(
                r#"{"allele":"B*27","kind":"disease","association":"a condition","pmids":"1","citation":"Study 2000, J","state":"present","reason":""}"#.to_owned(),
            ))
            .collect();
        Summary::parse(&format!(
            r#"{{"sections":{{"hla":{{"state":"ok","data":{{"loci":[
            {{"gene":"HLA-A","alleles":["A*01:01","A*02:01"],"quality":["10","10"],"low_confidence":false,"withheld_from_pharmcat":false,"candidates":[1,1]}},
            {{"gene":"HLA-B","alleles":["B*57:01,B*57:03","B*27:05"],"quality":["10","10"],"low_confidence":false,"withheld_from_pharmcat":{withheld},"candidates":[2,1]}}],
            "optitype":{optitype},
            "derived":{{"coeliac":{{"status":"not_determined","reason":"HLA-DQA1 not typed"}},"alleles":[{}]}}}}}},
            "cpic":{{"state":"ok","data":{{"warnings":[],"genes":[{cpic}]}}}}}}}}"#,
            alleles.join(",")
        ))
        .expect("summary")
    }

    fn hla_rows(summary: &Summary) -> Vec<(Level, String)> {
        let mut found = Vec::new();
        findings(summary, &mut found);
        found
            .into_iter()
            .filter(|f| f.card == "hla")
            .map(|f| (f.level, f.title))
            .collect()
    }

    #[test]
    fn a_drug_allele_found_without_a_cpic_result_is_a_medicine_finding() {
        let sm = hla_summary(&[("B*57:01", "present"), ("B*58:01", "absent")], false, "");
        assert!(card("hla", &sm).expect("HLA card").attention);
        assert_eq!(
            hla_rows(&sm),
            [(Level::Medicine, "HLA-B*57:01: a drug reaction".to_owned())]
        );
    }

    #[test]
    fn a_drug_allele_cpic_already_reports_is_not_repeated() {
        let cpic = r#"{"gene":"HLA-B","diplotype":"*57:01/*27:05","phenotype":"*57:01 positive","status":"non-normal"}"#;
        let sm = hla_summary(&[("B*57:01", "present")], false, cpic);
        assert!(card("hla", &sm).expect("HLA card").attention);
        assert!(hla_rows(&sm).is_empty(), "{:?}", hla_rows(&sm));
    }

    #[test]
    fn a_cpic_result_for_another_allele_of_the_gene_does_not_hide_one() {
        // CPIC's HLA-B row names B*15:02 (carbamazepine) only: T1K's
        // B*57:01 (abacavir) is a different drug's allele.
        let cpic = r#"{"gene":"HLA-B","diplotype":"*15:02/*27:05","phenotype":"*15:02 positive","status":"non-normal"}"#;
        let sm = hla_summary(
            &[("B*57:01", "present"), ("B*15:02", "present")],
            false,
            cpic,
        );
        assert_eq!(
            hla_rows(&sm),
            [(Level::Medicine, "HLA-B*57:01: a drug reaction".to_owned())],
            "B*15:02 is CPIC's; B*57:01 is not"
        );
        // A CPIC row that calls the allele negative does not cover it.
        let cpic = r#"{"gene":"HLA-B","diplotype":"*15:02/*27:05","phenotype":"*15:02 positive; *57:01 negative","status":"non-normal"}"#;
        let sm = hla_summary(&[("B*57:01", "present")], false, cpic);
        assert_eq!(
            hla_rows(&sm),
            [(Level::Medicine, "HLA-B*57:01: a drug reaction".to_owned())]
        );
    }

    #[test]
    fn optitype_disagreeing_with_t1k_leaves_the_allele_unresolved() {
        let optitype = r#"{"genes":[{"gene":"HLA-B","t1k":"B*57:01/B*27:05","optitype":"B*57:03/B*27:05","agree":"no","note":"the callers disagree at two fields; step 36 does not pass it to PharmCAT"}],"reason":""}"#;
        let sm = hla_summary_with(&[("B*57:01", "present")], false, "", optitype);
        assert_eq!(
            hla_rows(&sm),
            [(
                Level::Review,
                "HLA-B*57:01: T1K and OptiType disagree".to_owned()
            )]
        );
        let mut found = Vec::new();
        findings(&sm, &mut found);
        let f = found.iter().find(|f| f.card == "hla").expect("finding");
        assert!(
            f.text.contains("B*57:03/B*27:05") && f.text.contains("B*57:01/B*27:05"),
            "both calls are shown: {}",
            f.text
        );
        assert!(f.text.contains("ask for a clinical HLA test"), "{}", f.text);
        // Agreement keeps the Medicine finding.
        let agree = r#"{"genes":[{"gene":"HLA-B","t1k":"B*57:01/B*27:05","optitype":"B*57:01/B*27:05","agree":"yes","note":"-"}],"reason":""}"#;
        let sm = hla_summary_with(&[("B*57:01", "present")], false, "", agree);
        assert_eq!(
            hla_rows(&sm),
            [(Level::Medicine, "HLA-B*57:01: a drug reaction".to_owned())]
        );
    }

    #[test]
    fn a_drug_allele_of_a_withheld_gene_is_not_a_medicine_finding() {
        // Step 36 kept HLA-B from PharmCAT: T1K's call of it is not one
        // to act on, so its allele is named in the review finding.
        let sm = hla_summary(&[("B*57:01", "present")], true, "");
        assert_eq!(
            hla_rows(&sm),
            [(Level::Review, "HLA-B: not passed to PharmCAT".to_owned())]
        );
        let mut found = Vec::new();
        findings(&sm, &mut found);
        let f = found.iter().find(|f| f.card == "hla").expect("finding");
        assert!(
            f.text.contains("B*57:01 (a drug reaction; T1K: present)"),
            "{}",
            f.text
        );
    }

    /// The summary `og summary collect` writes for the T1K typing and step
    /// 36's table in `tests/fixtures/pgx/step36_hla_no_optitype` (og-summary's
    /// tests hold that table to step 36), without the table when `step36`
    /// is false.
    fn collected(name: &str, step36: bool) -> Summary {
        let fixture = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/fixtures/pgx/step36_hla_no_optitype"
        );
        let root = env!("CARGO_MANIFEST_DIR");
        let d = std::env::temp_dir().join(format!("og-live-hla-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        let put = |rel: &str, from: &str| {
            let p = d.join(rel);
            std::fs::create_dir_all(p.parent().unwrap()).unwrap();
            std::fs::copy(from, p).unwrap();
        };
        put(
            "bin/hla_alleles.tsv",
            &format!("{root}/../../../bin/hla_alleles.tsv"),
        );
        put("assets/.keep", &format!("{root}/Cargo.toml"));
        put(
            "S/hla_t1k/S_hla_genotype.tsv",
            &format!("{fixture}/t1k_genotype.tsv"),
        );
        if step36 {
            put(
                "S/pgx_consensus/S_pgx_consensus.tsv",
                &format!("{fixture}/consensus.tsv"),
            );
        }
        let path = |rel: &str| d.join(rel).to_string_lossy().into_owned();
        let input = og_summary::collect::Input {
            sample: "S".into(),
            sample_dir: path("S"),
            declared_sex: None,
            assets: path("assets"),
            group: og_summary::collect::Group::C,
            tables: path("bin"),
        };
        let json = og_summary::collect::collect(&input).unwrap().to_json();
        let _ = std::fs::remove_dir_all(&d);
        Summary::parse(&dumps(&json, &Dump::default()).unwrap()).expect("summary")
    }

    #[test]
    fn a_gene_step_36_withheld_for_want_of_optitype_is_reviewed_with_its_reason() {
        // T1K alone: B*57:01 is found and nothing is withheld.
        let sm = collected("t1k", false);
        assert_eq!(
            hla_rows(&sm),
            [(
                Level::Medicine,
                "HLA-B*57:01: abacavir hypersensitivity; flucloxacillin liver injury".to_owned()
            )]
        );
        // Step 36 needed OptiType and had no result: both genes are kept
        // from PharmCAT, B*57:01 is no medicine finding, and the findings
        // give step 36's reason and the calls it weighed.
        let sm = collected("step36", true);
        assert!(card("hla", &sm).expect("HLA card").attention);
        assert_eq!(
            hla_rows(&sm),
            [
                (Level::Review, "HLA-A: not passed to PharmCAT".to_owned()),
                (Level::Review, "HLA-B: not passed to PharmCAT".to_owned()),
            ]
        );
        let mut found = Vec::new();
        findings(&sm, &mut found);
        let b = found
            .iter()
            .find(|f| f.title == "HLA-B: not passed to PharmCAT")
            .expect("finding");
        for part in [
            "there is no OptiType result",
            "B*57:01 (",
            "T1K: present)",
            "HLA-B*57:01:01 (quality 60); HLA-B*07:02:01 (quality 48)",
            "ask for a clinical HLA test",
        ] {
            assert!(b.text.contains(part), "{part}: {}", b.text);
        }
        assert!(!b.text.contains("tied candidates"), "{}", b.text);
    }

    #[test]
    fn a_gene_step_36_passed_is_not_withheld_by_t1ks_rules() {
        // T1K's rules withhold HLA-B (tied candidates); step 36's own table,
        // which passed it, decides.
        let passed = Summary::parse(
            r#"{"sections":{"hla":{"state":"ok","data":{"loci":[
            {"gene":"HLA-B","alleles":["B*57:01,B*57:03","B*27:05"],"quality":["10","10"],"low_confidence":false,"withheld_from_pharmcat":true,"candidates":[2,1]}],
            "step36":[{"gene":"HLA-B","passed":true,"result":"*57:01/*27:05","reason":"T1K and OptiType (step 08), which agree at two fields","evidence":"-"}],
            "derived":{"coeliac":{"status":"not_determined","reason":"HLA-DQA1 not typed"},"alleles":[
            {"allele":"B*57:01","kind":"drug","association":"a drug reaction","pmids":"1","citation":"Study 2000, J","state":"present","reason":""}]}}}}}"#,
        )
        .expect("summary");
        assert_eq!(
            hla_rows(&passed),
            [(Level::Medicine, "HLA-B*57:01: a drug reaction".to_owned())]
        );
    }

    #[test]
    fn an_unresolved_drug_allele_is_a_review_finding() {
        let sm = hla_summary(&[("B*15:02", "uncertain")], false, "");
        assert!(card("hla", &sm).expect("HLA card").attention);
        assert_eq!(
            hla_rows(&sm),
            [(Level::Review, "HLA-B*15:02: not resolved".to_owned())]
        );
    }

    #[test]
    fn hla_b_kept_from_pharmcat_is_a_review_finding() {
        let sm = hla_summary(&[("B*57:01", "uncertain"), ("B*58:01", "absent")], true, "");
        assert!(card("hla", &sm).expect("HLA card").attention);
        let rows = hla_rows(&sm);
        assert_eq!(
            rows,
            [(Level::Review, "HLA-B: not passed to PharmCAT".to_owned())],
            "one finding for the gene; its unresolved allele is named in it"
        );
        let mut found = Vec::new();
        findings(&sm, &mut found);
        let f = found.iter().find(|f| f.card == "hla").expect("finding");
        assert!(
            f.text.contains("tied candidates or an expression suffix"),
            "{}",
            f.text
        );
        assert!(
            f.text.contains("B*57:01 (a drug reaction; T1K: uncertain)"),
            "{}",
            f.text
        );
        assert!(f.text.contains("ask for a clinical HLA test"), "{}", f.text);
    }

    #[test]
    fn no_drug_allele_and_nothing_withheld_stays_information() {
        let sm = hla_summary(
            &[("B*57:01", "absent"), ("B*58:01", "not_determined")],
            false,
            "",
        );
        assert!(!card("hla", &sm).expect("HLA card").attention);
        assert!(hla_rows(&sm).is_empty());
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
