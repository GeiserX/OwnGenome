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

/// GRCh38's pseudoautosomal regions, the rows of `assets/par_grch38.bed`
/// (0-based start, end): there a man has two copies of chrX and chrY.
const PAR: [(&str, i64, i64); 4] = [
    ("chrX", 10000, 2781479),
    ("chrX", 155701382, 156030895),
    ("chrY", 10000, 2781479),
    ("chrY", 56887902, 57217415),
];

/// Whether the run measured one copy of the chromosome at `chrom:pos`: a
/// position of chrX or chrY outside the pseudoautosomal regions, where
/// step 16's current sex check measured a copy number of 1 for that
/// chromosome (within the karyotype tolerance). An autosome, a
/// pseudoautosomal position, and a missing, stale or other copy number are
/// not one copy.
fn measured_one_copy(summary: &Summary, chrom: &str, pos: i64) -> bool {
    let chrom = format!("chr{}", chrom.strip_prefix("chr").unwrap_or(chrom));
    let key = match chrom.as_str() {
        "chrX" => "cn_chrX",
        "chrY" => "cn_chrY",
        _ => return false,
    };
    let sc = summary.section("sex_check");
    let cn = match val(sc.data, key) {
        Value::Str(t) => t.trim().parse::<f64>().ok(),
        Value::Int(n) => Some(*n as f64),
        Value::Float(x) => Some(*x),
        _ => None,
    };
    matches!(sc.state, og_render::model::State::Ok)
        && cn.is_some_and(|cn| (cn - 1.0).abs() <= og_summary::collect::sections::KARYOTYPE_TOL)
        && !PAR
            .iter()
            .any(|&(c, start, end)| c == chrom && start < pos && pos <= end)
}

/// Whether a step 27 warning carries the evidence for a Medicine finding:
/// a disease-variant contraindication with every copy changed (both
/// copies of the same allele, or one copy where the run measured one copy
/// of that chromosome), or a CYP2D6 phenotype converted by a drug on the
/// medication list. A single heterozygous variant, two variants whose
/// phase is not known, a one-copy genotype the run's copy numbers do not
/// back (an autosome, a pseudoautosomal position, no sex check), and a
/// warning about the run's own inputs or calls are not: the drug labels
/// name a disorder, which one variant does not show.
fn medicine_warning(w: &str, summary: &Summary) -> bool {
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
    let Some((site, gt)) = w.split_once(" -- ").and_then(|(_, rest)| {
        let (site, rest) = rest.split_once(", genotype ")?;
        Some((site, rest.split_once(", ClinVar ")?.0.trim()))
    }) else {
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
    if !matches!(copies.first(), Some(Some(alt)) if *alt > 0) {
        return false;
    }
    match copies.len() {
        // One copy: hemizygous only where the run measured one copy.
        1 => site
            .split_whitespace()
            .nth(1)
            .and_then(|at| at.rsplit_once(':'))
            .and_then(|(chrom, pos)| Some((chrom, pos.parse::<i64>().ok()?)))
            .is_some_and(|(chrom, pos)| measured_one_copy(summary, chrom, pos)),
        _ => copies.iter().all(|c| *c == copies[0]),
    }
}

pub(super) fn findings(summary: &Summary, found: &mut Vec<Finding>) {
    // The report's warnings name no gene field and keep no type, so the
    // wording sorts them: one Medicine finding lists the ones with the
    // evidence for it, one Review finding the rest. The card shows all.
    let warnings = rows(val(data(summary, "cpic"), "warnings"));
    let (medicine, review): (Vec<&Value>, Vec<&Value>) = warnings
        .iter()
        .partition(|w| medicine_warning(&text(w), summary));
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
    /// Step 16's sex check of a man: one chrX, one chrY.
    const MALE: &str = r#""sex_check":{"state":"ok","data":{"inferred_sex":"male",
        "cn_chrX":"1.02","cn_chrY":"0.97","karyotype":null}},"#;

    /// A summary with the `sex_check` section `sex` (JSON with its key and a
    /// trailing comma, or empty) and these CPIC warnings.
    fn summary_with(sex: &str, warnings: &[&str]) -> Summary {
        let warnings = warnings
            .iter()
            .map(|w| format!("\"{w}\""))
            .collect::<Vec<_>>()
            .join(",");
        Summary::parse(&format!(
            r#"{{"sections":{{{sex}"cpic":{{"state":"ok","data":{{"non_normal":0,"ambiguous":0,
            "not_called":0,"incomplete":0,"warnings":[{warnings}],
            "genes":[{{"gene":"CYP2C19","diplotype":"*1/*1","status":"normal",
            "phenotype":"Normal Metabolizer"}}]}}}}}}}}"#
        ))
        .expect("summary")
    }

    fn found_in(s: &Summary) -> Vec<Finding> {
        let mut found = Vec::new();
        findings(s, &mut found);
        found
    }

    /// Red first (review): a one-copy genotype was a Medicine finding on
    /// any chromosome. It now needs a position the run measured as one
    /// copy: chrX or chrY outside the pseudoautosomal regions, with a
    /// current sex check giving that chromosome copy number 1. An autosomal
    /// one-copy call (a malformed or incomplete POLG genotype) and a chrX
    /// call whose copy number is not measured as 1 go to review.
    #[test]
    fn a_one_copy_genotype_is_medicine_only_where_one_copy_was_measured() {
        let level = |sex: &str, w: &str| {
            let found = found_in(&summary_with(sex, &[w]));
            assert_eq!(found.len(), 1, "{sex} {w}");
            found[0].level
        };
        let autosomal = "valproic acid -- POLG chr15:89300000 C>T, genotype 1, ClinVar Pathogenic.";
        let x_linked = "valproic acid -- OTC chrX:38400000 G>A, genotype 1, ClinVar Pathogenic.";
        let par = "valproic acid -- OTC chrX:1000000 G>A, genotype 1, ClinVar Pathogenic.";
        // Autosomal haploid control: never one copy, even in a man.
        assert_eq!(level(MALE, autosomal), Level::Review);
        assert_eq!(
            level(MALE, &autosomal.replace("chr15", "15")),
            Level::Review
        );
        // A valid X-linked hemizygote, with or without the chr prefix.
        assert_eq!(level(MALE, x_linked), Level::Medicine);
        assert_eq!(level(MALE, &x_linked.replace("chrX", "X")), Level::Medicine);
        // Inside PAR1 a man has two copies.
        assert_eq!(level(MALE, par), Level::Review);
        // Uncertain provenance: no sex check, a stale or failed one, two X
        // copies, a copy number between whole numbers, or none written.
        for sex in [
            "",
            &MALE.replace(r#""state":"ok""#, r#""state":"stale""#),
            &MALE.replace(r#""state":"ok""#, r#""state":"failed""#),
            &MALE.replace(r#""cn_chrX":"1.02""#, r#""cn_chrX":"2.01""#),
            &MALE.replace(r#""cn_chrX":"1.02""#, r#""cn_chrX":"1.5""#),
            &MALE.replace(r#""cn_chrX":"1.02","#, ""),
        ] {
            assert_eq!(level(sex, x_linked), Level::Review, "{sex}");
        }
        // Two copies of the allele stay a Medicine finding whatever the sex check says.
        assert_eq!(
            level("", &x_linked.replace("genotype 1,", "genotype 1/1,")),
            Level::Medicine
        );
    }

    #[test]
    fn cpic_warnings_set_attention_and_only_actionable_ones_are_medicine() {
        let biallelic = "valproic acid -- ASL chr7:65000000 C>T, genotype 1/1, ClinVar Pathogenic, both copies changed in this recessive gene.";
        let hemizygous = "valproic acid -- OTC chrX:38400000 G>A, genotype 1, ClinVar Pathogenic.";
        let converted = "CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by paroxetine), activity score 2 x 0 = 0.";
        let carrier = "valproic acid -- POLG chr15:89300000 C>T, genotype 0/1, ClinVar Pathogenic.";
        let unphased = "valproic acid -- CPS1 chr2:210500000 G>A, genotype 0/1, ClinVar Pathogenic, 2 variants in CPS1, a recessive gene (phase not known).";
        let med_error = "could not read the medication list or the inhibitor table (No such file or directory (os error 2)); no phenotype is converted";
        let summary = |warnings: &[&str]| summary_with(MALE, warnings);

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
