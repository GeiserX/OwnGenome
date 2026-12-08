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
            let warnings = array(d, "warnings")?;
            out.lines
                .extend(warnings.iter().map(|w| format!("WARNING: {}", text(w))));
            // A warning can stand on a normal or uncalled gene, or on a
            // gene PharmCAT does not call (a drug contraindication).
            out.attention |= !warnings.is_empty();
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

/// Whether a step 27 warning carries the evidence for a Medicine finding:
/// a disease-variant contraindication with every copy changed (both
/// copies of the same allele, or one hemizygous copy), or a CYP2D6
/// phenotype converted by a drug on the medication list. A single
/// heterozygous variant, two variants whose phase is not known, and a
/// warning about the run's own inputs or calls are not: the drug labels
/// name a disorder, which one variant does not show.
fn medicine_warning(w: &str) -> bool {
    if w.starts_with("CYP2D6 genotype phenotype ") && w.contains("; phenoconverted phenotype ") {
        return true;
    }
    // "<drug> -- <GENE> <chrom>:<pos> <ref>><alt>, genotype <gt>, ClinVar ..."
    if !w.contains(" -- ") || w.contains("(phase not known)") {
        return false;
    }
    if w.contains(", both copies changed in this recessive gene") {
        return true;
    }
    let Some(gt) = w
        .split_once(", genotype ")
        .and_then(|(_, rest)| rest.split_once(", ClinVar "))
        .map(|(gt, _)| gt.trim())
    else {
        return false;
    };
    if gt == "hom" {
        return true;
    }
    let gt = gt.strip_prefix(['/', '|']).unwrap_or(gt);
    let copies: Vec<Option<usize>> = gt
        .split(['/', '|'])
        .map(|a| a.trim().parse().ok())
        .collect();
    matches!(copies.first(), Some(Some(alt)) if *alt > 0) && copies.iter().all(|c| *c == copies[0])
}

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    // The report's warnings name no gene field and keep no type, so the
    // wording sorts them: one Medicine finding lists the ones with the
    // evidence for it, one Review finding the rest. The card shows all.
    let warnings = rows(val(data(summary, "cpic"), "warnings"));
    let (medicine, review): (Vec<&Value>, Vec<&Value>) =
        warnings.iter().partition(|w| medicine_warning(&text(w)));
    if !medicine.is_empty() {
        let n = medicine.len();
        let (title, these) = if n == 1 {
            (
                "1 medicine warning in the CPIC report".to_owned(),
                "this warning",
            )
        } else {
            (
                format!("{n} medicine warnings in the CPIC report"),
                "these warnings",
            )
        };
        let finding = medicine.iter().fold(
            Finding::new(Level::Medicine, "cpic", &["pgx", "cpic-warnings"], title,
                format!("The CPIC report gives {these}, whatever the gene results above say. Read them with whoever prescribes; some ask for clinical confirmation first.")),
            |f, w| f.evidence("Warning", w),
        );
        found.push(finding);
    }
    if !review.is_empty() {
        let n = review.len();
        let (title, these) = if n == 1 {
            ("1 CPIC report warning to review".to_owned(), "This warning")
        } else {
            (
                format!("{n} CPIC report warnings to review"),
                "These warnings",
            )
        };
        let finding = review.iter().fold(
            Finding::new(Level::Review, "cpic", &["pgx", "cpic-warnings-review"], title,
                format!("{these} alone do not show a drug risk: a single variant, two variants whose phase is not known, or a check of the run's own calls or inputs. A clinical test or the full report settles them.")),
            |f, w| f.evidence("Warning", w),
        );
        found.push(finding);
    }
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
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every CPIC warning flags the card and stays on it. A Medicine finding
    /// needs a warning with the evidence for it: a recessive gene with both
    /// copies changed, a hemizygous allele, or a CYP2D6 phenotype converted
    /// by a drug on the list. A single heterozygous variant (POLG, whose
    /// valproate label names POLG-related disease), an unphased pair and a
    /// medication-input error are listed for review, never as a medicine.
    #[test]
    fn cpic_warnings_set_attention_and_only_actionable_ones_are_medicine() {
        let biallelic = "valproic acid -- ASL chr7:65000000 C>T, genotype 1/1, ClinVar Pathogenic, both copies changed in this recessive gene.";
        let hemizygous = "valproic acid -- OTC chrX:38400000 G>A, genotype 1, ClinVar Pathogenic.";
        let converted = "CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by paroxetine), activity score 2 x 0 = 0.";
        let carrier = "valproic acid -- POLG chr15:89300000 C>T, genotype 0/1, ClinVar Pathogenic.";
        let unphased = "valproic acid -- CPS1 chr2:210500000 G>A, genotype 0/1, ClinVar Pathogenic, 2 variants in CPS1, a recessive gene (phase not known).";
        let med_error = "could not read the medication list or the inhibitor table (No such file or directory (os error 2)); no phenotype is converted";
        let summary = |warnings: &[&str]| {
            let warnings = warnings
                .iter()
                .map(|w| format!("\"{w}\""))
                .collect::<Vec<_>>()
                .join(",");
            Summary::parse(&format!(
                r#"{{"sections":{{"cpic":{{"state":"ok","data":{{"non_normal":0,"ambiguous":0,
                "not_called":0,"incomplete":0,"warnings":[{warnings}],
                "genes":[{{"gene":"CYP2C19","diplotype":"*1/*1","status":"normal",
                "phenotype":"Normal Metabolizer"}}]}}}}}}}}"#
            ))
            .expect("summary")
        };
        let found_in = |s: &Summary| {
            let mut found = Vec::new();
            findings(s, &mut found);
            found
        };

        // Medically supported warnings: one Medicine finding lists them.
        let with = summary(&[biallelic, hemizygous, converted]);
        let out = card("cpic", &with).expect("CPIC card");
        assert!(out.attention);
        assert!(out.lines.contains(&format!("WARNING: {biallelic}")));
        let found = found_in(&with);
        assert_eq!(found.len(), 1, "one finding lists the warnings");
        let f = &found[0];
        assert_eq!(f.level, Level::Medicine);
        assert_eq!(f.title, "3 medicine warnings in the CPIC report");
        assert_eq!(
            f.evidence,
            [
                strings(["Warning", biallelic]),
                strings(["Warning", hemizygous]),
                strings(["Warning", converted])
            ]
        );

        // Each control alone: the card is flagged and shows it; no Medicine.
        for w in [carrier, unphased, med_error] {
            let s = summary(&[w]);
            let out = card("cpic", &s).expect("CPIC card");
            assert!(out.attention, "{w}");
            assert!(out.lines.contains(&format!("WARNING: {w}")), "{w}");
            let found = found_in(&s);
            assert_eq!(found.len(), 1, "{w}");
            assert_eq!(found[0].level, Level::Review, "{w}");
            assert_eq!(found[0].title, "1 CPIC report warning to review");
            assert_eq!(found[0].evidence, [strings(["Warning", w])]);
        }

        // Both kinds: each goes to its own finding.
        let found = found_in(&summary(&[carrier, biallelic, unphased]));
        let levels: Vec<_> = found.iter().map(|f| (f.level, f.evidence.len())).collect();
        assert_eq!(levels, [(Level::Medicine, 1), (Level::Review, 2)]);

        let without = summary(&[]);
        assert!(!card("cpic", &without).expect("CPIC card").attention);
        assert!(found_in(&without).is_empty());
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
