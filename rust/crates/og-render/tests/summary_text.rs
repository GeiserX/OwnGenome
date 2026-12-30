//! Report assertions from tests/test_collect_summary.py. Collect real
//! synthetic step folders, then render the same summary into both formats.

#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use og_render::{html, model::Summary, text};
use pycompat::json::{Dump, Value, dumps, loads};
use std::fs;
use std::path::Path;

fn with_reports(sample: &Sample, check: impl FnOnce(&str, &str)) {
    render_value(sample, &sample.collect(), check);
}

fn render_value(sample: &Sample, value: &Value, check: impl FnOnce(&str, &str)) {
    let json = dumps(value, &Dump::default()).expect("serialize the summary");
    let schema_path = Path::new(REPO).join("tests/schema/summary.schema.json");
    sample.put("summary.json", &json);
    let mut out = Vec::new();
    let mut err = Vec::new();
    assert_eq!(
        og_dev::schema::cli(
            &[
                schema_path.display().to_string(),
                sample.path("summary.json").display().to_string()
            ],
            &mut out,
            &mut err,
        ),
        0,
        "{}{}",
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&err),
    );

    render_reports(&json, check);
}

fn render_reports(json: &str, check: impl FnOnce(&str, &str)) {
    let summary = Summary::parse(json).expect("parse the summary");
    let txt = text::report(&summary).expect("write the text report");
    let html = html::report(&summary).expect("write the HTML report");
    check(&txt, &html);
}

fn has(report: &str, fragments: &[&str]) {
    for fragment in fragments {
        assert!(
            report.contains(fragment),
            "missing {fragment:?} in the report"
        );
    }
}

#[test]
fn bash_and_nextflow_show_the_collected_counts_and_rows() {
    let bash = Sample::new("report-bash", "S");
    put_bash(&bash);
    with_reports(&bash, |txt, html| {
        has(
            txt,
            &[
                "Pathogenic/Likely Pathogenic hits: 3",
                "Mean depth: 29.5x",
                "Called without a function phenotype (no drug guidance): 1",
            ],
        );
        has(
            html,
            &[
                "badge-yellow\">3</span>",
                "29.5x",
                "Genes called without a function phenotype (no drug guidance)</span><span class=\"value\">1<",
                "<td>PGS000018</td>",
                "<td>PGS000014</td>",
                "#chr1:20",
            ],
        );
        assert!(!html.contains("badge-green\">3</span>"));
        let rows: Vec<_> = html
            .lines()
            .filter(|line| line.trim_start().starts_with("<tr><td>chr"))
            .collect();
        assert_eq!(rows.len(), 3);
        assert!(rows[0].trim_end().ends_with("<td>3</td><td></td><td>gnomAD AF unknown</td><td></td><td><a class=\"locus\" href=\"http://127.0.0.1:8765/#chr1:20\" target=\"_blank\" rel=\"noopener noreferrer\">chr1:20</a></td></tr>"));
        has(txt, &["PGS000018", "PGS000014"]);
    });

    let nf = Sample::new("report-nextflow", "S");
    put_nextflow(&nf);
    with_reports(&nf, |txt, html| {
        has(txt, &["Autosomal ROH >= 5 Mb: 1", "31.2x"]);
        has(html, &["31.2x", "B*07:02:01", "B*08:01:01"]);
    });
}

#[test]
fn stale_and_failed_inputs_are_visible_in_both_reports() {
    let stale = Sample::new("report-stale", "S");
    put_stale(&stale);
    with_reports(&stale, |txt, html| {
        has(txt, &["[STALE: from an earlier run", "DOES NOT MATCH"]);
        has(html, &["<div class=\"stale\">STALE: from an earlier run"]);
    });

    let failed = Sample::new("report-failed", "S");
    put_failed(&failed);
    with_reports(&failed, |txt, html| {
        has(
            txt,
            &[
                "FAILED: step 10 failed",
                "Telomere content (TelomereHunter) (step 10 failed)",
                "failed (step 32)",
            ],
        );
        let telomere = card(html, "Telomere content (relative)");
        has(telomere, &["badge-red\">Failed<", "step 10 failed"]);
        assert!(!telomere.contains("Not run"));
        let callers = card(html, "CYP2D6 Across Callers");
        has(callers, &["failed (step 32)", "FAILED: step 32 failed"]);
        // The CYP2D6 section places its status badge on its first card.
        has(
            card(html, "pypgx Pharmacogenomics"),
            &["badge-red\">Failed<"],
        );
    });
}

/// Step 05's AnnotSV status reaches the summary: with no classification the
/// class 4-5 count is null and both reports say unavailable; with SVs AnnotSV
/// left without a class both reports say how many. Each summary validates
/// against tests/schema/summary.schema.json (with_reports checks it).
#[test]
fn an_annotsv_status_summary_validates_and_both_reports_read_it() {
    const HEADER: &str = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n";
    for (case, checked, status, want) in [
        (
            "annotsv-unavailable",
            HEADER,
            Some("unavailable\t12\t0\t12"),
            "unavailable (AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more)",
        ),
        (
            "annotsv-empty-no-status",
            "",
            None,
            "unavailable (AnnotSV produced no classification table)",
        ),
        (
            "annotsv-unannotated",
            HEADER,
            Some("classified\t12\t10\t2"),
            "Class 4-5 SVs: 0; AnnotSV left 2 of 12 SVs unannotated, with no class: not in this count",
        ),
    ] {
        let sample = Sample::new(case, "S");
        sample.put("annotsv/S_sv_class4_5_checked.tsv", checked);
        if let Some(row) = status {
            sample.put(
                "annotsv/S_annotsv_status.tsv",
                format!("status\tinput_svs\tannotated_svs\tunannotated_svs\n{row}\n"),
            );
        }
        with_reports(&sample, |txt, html| {
            has(txt, &[want]);
            has(html, &[want]);
        });
    }
}

#[test]
fn both_reports_give_the_couple_the_same_findings_and_risk() {
    let couple = Sample::new("report-couple", "B");
    put_couple(&couple);
    with_reports(&couple, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "Partner: A",
                    "Shared: NAGA (NAGA disease): assessment needs update",
                    "This sample: b-snv. A: a-snv",
                    "genetic counsellor",
                    "Partners who are related can share a variant from a common ancestor",
                    "second cousins or closer, ACMG suggests broader carrier testing (its tier 4)",
                ],
            );
        }
    });
    fs::remove_file(couple.path(COUPLE)).unwrap();
    with_reports(&couple, |txt, html| {
        assert!(!txt.contains("Couple Carrier Screen"));
        assert!(!html.contains("Couple Carrier Screen"));
    });
}

#[test]
fn both_reports_show_the_read_backed_compound_het_phase() {
    for (name, nextflow, counts) in [
        (
            "report-comphet-bash",
            false,
            "1 trans, 1 cis, 1 unknown of 3 pairs",
        ),
        (
            "report-comphet-nextflow",
            true,
            "1 trans, 0 cis, 0 unknown of 1 pairs",
        ),
    ] {
        let sample = Sample::new(name, "S");
        put_comphet(&sample, nextflow);
        with_reports(&sample, |txt, html| {
            has(
                txt,
                &[
                    &format!("  Phase from the reads: {counts}\n"),
                    "G2",
                    "19 of 20",
                ],
            );
            has(
                html,
                &["<td>G2</td><td>chr1:50 A&gt;G + chr1:90 C&gt;T</td><td>19 of 20</td>"],
            );
            if !nextflow {
                has(
                    txt,
                    &[
                        "G2       chr1:50 A>G + chr1:90 C>T  in trans on 19 of 20 reads or read pairs",
                    ],
                );
                has(html, &["1 / 1 / 1"]);
            }
            assert!(!txt.contains("unphased single-sample data"));
        });
        if !nextflow {
            fs::remove_file(sample.path(PAIRS)).unwrap();
            with_reports(&sample, |txt, _| {
                has(txt, &["Candidates only: unphased single-sample data"]);
                assert!(!txt.contains("Phase from the reads"));
            });
        }
    }
}

#[test]
fn both_reports_explain_a_filtered_cyp2d6_call_and_the_step_36_verdict() {
    let d = Sample::new("report-cyp-unusable", "S");
    put_cyp_unusable(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Genes called: 1/3",
                "not usable: Filter CYP2D6_depth_unreliable",
                "fewer than two usable calls",
                "Step 36: indeterminate, not passed to PharmCAT",
                "the CYP2D6 depth check failed",
            ],
        );
        has(
            html,
            &[
                "not usable: Filter CYP2D6_depth_unreliable",
                "fewer than two usable calls",
                "Not passed to PharmCAT: the CYP2D6 depth check failed",
            ],
        );
    });
    fs::remove_file(d.path(CONSENSUS)).unwrap();
    with_reports(&d, |txt, html| {
        assert!(!txt.contains("Step 36: indeterminate"));
        assert!(!html.contains("Not passed to PharmCAT: the CYP2D6 depth check failed"));
    });
}

#[test]
fn the_prs_effect_appears_only_for_an_evaluated_group() {
    let d = Sample::new("report-prs", "S");
    put_prs_evaluation(&d, "EUR", PRS_EUR_EFFECT);
    with_reports(&d, |txt, html| {
        has(txt, &[&format!("effect {PRS_EUR_EFFECT}")]);
        has(
            html,
            &[
                "<th>Effect in your group</th>",
                &format!("<td>{PRS_EUR_EFFECT}</td>"),
            ],
        );
    });
    put_prs_evaluation(&d, "EAS", "");
    // The list is a selection: a group missing from it may still have a
    // published estimate, so the cell must not say none was published.
    let missing = "no OR or HR selected for EAS in this report's list; listed for EUR, AFR, AMR";
    with_reports(&d, |txt, html| {
        has(txt, &[missing]);
        has(
            html,
            &[&format!("<td>{}</td>", missing.replace('\'', "&#x27;"))],
        );
        for report in [txt, html] {
            assert!(!report.contains("HR 1.53"));
            assert!(!report.contains("no published OR or HR"));
        }
    });
    put_prs_without_evaluations(&d);
    with_reports(&d, |txt, html| {
        has(txt, &["percentile 81 (EUR)"]);
        assert!(!txt.contains("Effect: the odds ratio"));
        assert!(!html.contains("Effect in your group"));
        for report in [txt, html] {
            assert!(!report.contains("no published OR"));
        }
    });
}

#[test]
fn the_second_y_placement_and_haplocheck_have_their_own_lines() {
    let d = Sample::new("report-lineage", "S");
    put_lineage(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Contamination (haplocheck): YES, two mtDNA haplogroups",
                "R-M269 (42 markers, QC-score 0.97)",
                "Branch: R-FT12345 (level 24, YFull YTree 14.06.0)",
                "61 derived, 2 ancestral, 310 no call",
                "Ancestral inside the terminal branch: FT999",
                "outvoted by the SNPs below it: FT777",
                "A0-T",
            ],
        );
        has(
            html,
            &[
                "YES, two mtDNA haplogroups",
                "Y Placement on the Pinned YFull Tree",
                "<td>R-FT12345</td>",
                "<td>A0-T</td>",
            ],
        );
        has(
            card(html, "Y-Chromosome Haplogroup"),
            &["<span class=\"label\">Haplogroup</span><span class=\"value\">R-M269</span>"],
        );
        // With two lineages in the reads the haplogroup is marked
        // unreliable, with haplocheck's two lineages, and has no links.
        let warned = "H1a (unreliable: two mtDNA lineages in the reads; \
            haplocheck: major lineage H1a1, minor U5a1)";
        has(txt, &[&format!("Haplogroup: {warned}")]);
        let mt = card(html, "Mitochondrial Haplogroup");
        has(mt, &[warned]);
        for report in [txt, mt] {
            assert!(!report.contains("mtdna/"), "{report}");
            assert!(!report.contains("yfull.com/mtree"), "{report}");
        }
    });
    put_unplaced_y(&d);
    with_reports(&d, |txt, _| {
        has(
            txt,
            &[
                "Haplogroup: no placement passed Yleaf's quality checks (3 markers",
                "no supported placement",
            ],
        );
        assert!(!txt.contains("Ancestral inside the terminal branch"));
    });
    fs::remove_file(d.path("mito/S_haplocheck.txt")).unwrap();
    with_reports(&d, |txt, _| {
        has(txt, &["Contamination (haplocheck): not checked"])
    });
}

/// haplocheck NO means no second mtDNA haplogroup was seen, not that the
/// sample is clean: a contributor of the same maternal lineage, or a small
/// fraction, can go undetected.
#[test]
fn a_negative_haplocheck_says_what_it_does_not_rule_out() {
    let d = Sample::new("report-haplocheck-no", "S");
    put_lineage(&d);
    d.put(
        "mito/S_haplocheck.txt",
        "\"Sample\"\t\"Contamination Status\"\t\"Contamination Level\"\t\"Distance\"\n\"S\"\t\"NO\"\t\"0.00\"\t\"0\"\n",
    );
    let caveat = [
        "same maternal lineage",
        "below its detection limit",
        "step 33 (VerifyBamID2 FREEMIX) checks nuclear DNA",
    ];
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Contamination (haplocheck): no mix of distinguishable mtDNA lineages found (a mix within one maternal line can go unseen) (level 0.00)",
            ],
        );
        has(txt, &caveat);
        let card = card(html, "Mitochondrial Haplogroup");
        has(
            card,
            &[
                "no mix of distinguishable mtDNA lineages found (a mix within one maternal line can go unseen) (level 0.00)",
            ],
        );
        has(card, &caveat);
    });
    // A positive verdict gets no caveat about a negative one.
    put_lineage(&d);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("same maternal lineage"));
        }
    });
}

#[test]
fn both_haplogroup_cards_say_they_follow_one_line_only() {
    use og_render::notes::{MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};
    let d = Sample::new("report-lineage-line", "S");
    put_lineage(&d);
    with_reports(&d, |txt, html| {
        has(txt, &[MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE]);
        has(
            card(html, "Mitochondrial Haplogroup"),
            &[MT_HAPLOGROUP_NOTE],
        );
        has(card(html, "Y-Chromosome Haplogroup"), &[Y_HAPLOGROUP_NOTE]);
        for note in [MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE] {
            assert!(note.contains("follows one line only"), "{note}");
            assert!(
                note.contains("does not give your ethnicity or your overall ancestry"),
                "{note}"
            );
        }
    });
}

#[test]
fn both_reports_show_ungraded_repeats_and_a_fresh_motif_count() {
    let d = Sample::new("report-repeats", "S");
    put_ungraded_repeat(&d);
    with_reports(&d, |txt, html| {
        let why = "the reference repeat is 1200 bases, longer than 300: short reads cannot size it";
        has(report_row(txt, "MUC1"), &["not graded", why]);
        has(
            txt,
            &[
                &format!("Not graded (no thresholds in the catalog): 1 (MUC1: {why})"),
                "SAMD12 motif count: pathogenic_motif: motif TGAAA (pathogenic) in 5 of 5 repeat reads",
                og_render::notes::NOT_GRADED_NOTE,
            ],
        );
        has(
            card(html, "Repeat Expansions"),
            &[
                "Not graded (no thresholds in the catalog)",
                "<td>MUC1</td><td>20/25</td><td>not graded</td>",
                "SAMD12 motif count: pathogenic_motif",
            ],
        );
    });
    d.old("expansion_hunter/S_str_motifs.tsv");
    with_reports(&d, |txt, html| {
        assert!(!txt.contains("SAMD12 motif count"));
        assert!(!html.contains("SAMD12 motif count"));
    });
}

#[test]
fn both_reports_render_cpsr_disagreements_and_database_versions() {
    let d = Sample::new("report-cpsr", "S");
    put_cpsr(&d);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            let report = report.replace("&#x27;", "'").replace("&gt;", ">");
            has(
                &report,
                &[
                    "BRCA2 13:32340300 G>A: final Pathogenic (ClinVar), ClinVar Pathogenic, CPSR's own Benign (BA1)",
                    "ClinVar release in CPSR's bundle: 20250309; step 6 used the ClinVar file of 20261001",
                ],
            );
        }
        has(
            txt,
            &[
                "Rows where ClinVar and CPSR's own class disagree on P/LP: 3",
                "low-confidence call (DP 6): check the reads",
                "cDNA read check of the P/LP rows (alt reads clipped at exon edges): 1 flagged",
            ],
        );
    });
    d.gzip("cpsr/S.cpsr.grch38.classification.tsv.gz", "VAR_ID\tSYMBOL\tCLASSIFICATION\n13_32340300_G_A\tBRCA2\tPathogenic\n5_112800000_T_C\tAPC\tBenign\n");
    with_reports(&d, |txt, _| {
        has(txt, &["has no CPSR_CLASSIFICATION column"])
    });
}

/// The CPSR card counts the P/LP rows no one checked, and a table that cannot
/// be read takes no row away.
#[test]
fn cpsr_counts_the_rows_that_were_not_checked_against_the_reads() {
    let d = Sample::new("report-cpsr-unchecked", "S");
    put_cpsr(&d);
    let table = "cpsr/S_cpsr_cdna_check.tsv";
    d.gzip("cpsr/S.cpsr.grch38.classification.tsv.gz", "VAR_ID\tSYMBOL\tCLASSIFICATION\n13_32340300_G_A\tBRCA2\tPathogenic\n17_43094464_G_A\tBRCA1\tPathogenic\n");
    let head = "chrom\tpos\tref\talt\tcdna_check\tcdna_note\n";
    let row = |place: &str, check: &str| format!("{place}\tG\tA\t{check}\t\n");
    let (a, b) = ("13\t32340300", "17\t43094464");
    let said = |n: usize| {
        format!("{n} of 2 P/LP rows were not checked against the reads for spliced cDNA")
    };
    d.put(
        table,
        format!("{head}{}{}", row(a, "clear"), row(b, "clear")),
    );
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &["BRCA2", "0 flagged"]);
            assert!(!report.contains("P/LP rows were not checked"));
        }
    });
    d.put(
        table,
        format!("{head}{}{}", row(a, "clear"), row(b, "not_checked")),
    );
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &[&said(1)]);
        }
    });
    fs::write(d.path(table), [0x1f, 0x8b, 8, 0]).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &[&said(2)]);
        }
    });
    fs::remove_file(d.path(table)).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &[&said(2)]);
        }
    });
}

#[test]
fn cpsr_separates_confirmation_from_numeric_depth_failures() {
    use og_render::sections::{clinvar::D, cpsr};

    let data = loads(
        r#"{"call_floor_dp":10,"low_confidence":2,"plp":[
            {"gene":"DEMOA","variant":"chr1:100 C>T","final":"Pathogenic","dp":35,
             "low_confidence":true,"call_evidence":"Genotyping array call. Confirm with clinical testing"},
            {"gene":"DEMOB","variant":"chr1:200 G>A","final":"Pathogenic","dp":6,
             "low_confidence":true}
        ]}"#,
    )
    .unwrap();
    let databases = loads("{}").unwrap();
    let lines = cpsr::lines(
        &D::new(&data, "cpsr"),
        &D::new(&databases, "databases"),
        &[],
    )
    .unwrap();
    let text = lines.join("\n");
    has(
        &text,
        &[
            "P/LP rows needing clinical confirmation: 1",
            "P/LP rows below the depth floor (DP below 10): 1",
            "DEMOA chr1:100 C>T: final Pathogenic; Genotyping array call. Confirm with clinical testing",
            "DEMOB chr1:200 G>A: final Pathogenic; low-confidence call (DP 6): check the reads",
        ],
    );
}

#[test]
fn cpsr_names_each_final_plp_row_and_a_recessive_carrier() {
    use og_render::sections::{clinvar::D, cpsr};

    let data = loads(
        r#"{"call_floor_dp":10,"low_confidence":0,"plp":[
            {"gene":"MUTYH","variant":"1:45331556 C>T","final":"Pathogenic","genotype":"heterozygous",
             "inheritance":"AR","dp":30,"low_confidence":false},
            {"gene":"BLM","variant":"15:90760000 C>T","final":"Pathogenic","genotype":"heterozygous",
             "inheritance":"AR","dp":30,"low_confidence":false},
            {"gene":"BRCA2","variant":"13:32340300 G>A","final":"Pathogenic","genotype":"heterozygous",
             "inheritance":"AD","dp":30,"low_confidence":false},
            {"gene":"NTHL1","variant":"16:2046000 G>A","final":"Likely_Pathogenic","genotype":"heterozygous",
             "inheritance":"AR","dp":30,"low_confidence":false},
            {"gene":"NTHL1","variant":"16:2047000 C>T","final":"Pathogenic","genotype":"heterozygous",
             "inheritance":"AR","dp":30,"low_confidence":false},
            {"gene":"APC","variant":"5:112800000 T>C","final":"Benign","cpsr":"Pathogenic",
             "genotype":"heterozygous","inheritance":"AD","dp":30,"low_confidence":false}
        ]}"#,
    )
    .unwrap();
    let databases = loads("{}").unwrap();
    let lines = cpsr::lines(
        &D::new(&data, "cpsr"),
        &D::new(&databases, "databases"),
        &[],
    )
    .unwrap();
    let text = lines.join("\n");
    has(
        &text,
        &[
            "Final P/LP rows (gene, variant, genotype, inheritance): 5",
            "MUTYH 1:45331556 C>T (heterozygous; inheritance AR): final Pathogenic; one heterozygous variant in a gene where one changed copy can matter by itself; a variant classification; personal cancer risk depends on the condition",
            "BLM 15:90760000 C>T (heterozygous; inheritance AR): final Pathogenic; one heterozygous variant in a recessive gene, and no second P/LP row in it: compatible with carrier status, not with the recessive condition on its own; a family history of the cancer is still a reason to ask a clinician",
            "BRCA2 13:32340300 G>A (heterozygous; inheritance AD): final Pathogenic; a variant classification; personal cancer risk depends on the condition",
            "NTHL1 16:2046000 G>A (heterozygous; inheritance AR): final Likely_Pathogenic; recessive gene: the genotype and phase need review",
        ],
    );
    // Only CPSR's own class calls APC P/LP; its final class is Benign.
    assert!(!text.contains("APC 5:112800000 T>C ("), "{text}");
    assert_eq!(text.matches("carrier status").count(), 1, "{text}");
}

/// What a CPSR row may say, by gene, position, genotype and mode. CPSR 2.3
/// writes "het", "hom_alt" or "undefined", "AR" for its X-linked genes and
/// "AD" for AD/AR ones.
#[test]
fn a_cpsr_row_reads_as_a_carrier_only_when_one_recessive_autosomal_copy_is_all_it_shows() {
    use og_render::sections::{clinvar::D, cpsr};

    const CARRIER: &str = "compatible with carrier status";
    const REVIEW: &str = "recessive gene: the genotype and phase need review";
    const HELD: &str = "recessive gene: another variant of this class in the gene needs confirmation; review the combined genotype after confirmation";
    const CLASS: &str = "a variant classification; personal cancer risk depends on";
    let row = |gene: &str, variant: &str, genotype: &str, mode: &str| {
        format!(
            r#"{{"gene":"{gene}","variant":"{variant}","final":"Pathogenic","genotype":"{genotype}","inheritance":"{mode}","dp":30,"low_confidence":false}}"#
        )
    };
    let first = |plp: &[String], disputed: &str| {
        let json = format!(
            r#"{{"call_floor_dp":10,"low_confidence":0,"own_class_column":true,"final_plp_own_benign":0,"plp":[{}],"disagreements":[{disputed}]}}"#,
            plp.join(",")
        );
        let data = loads(&json).unwrap();
        let databases = loads("{}").unwrap();
        let lines = cpsr::lines(
            &D::new(&data, "cpsr"),
            &D::new(&databases, "databases"),
            &[],
        )
        .unwrap();
        let at = lines
            .iter()
            .position(|l| l.starts_with("Final P/LP rows (gene"))
            .unwrap();
        lines[at + 1].clone()
    };
    for (gene, variant, genotype, mode, says) in [
        ("NTHL1", "16:2046000 G>A", "het", "AR", CARRIER),
        ("NTHL1", "chr16:2046000 G>A", "het", "AR", CARRIER),
        ("nthl1 ", "16:2046000 G>A", "het", "AR", CARRIER),
        ("MUTYH", "1:45331556 C>T", "hom_alt", "AR", REVIEW),
        ("MUTYH", "1:45331556 C>T", "undefined", "AR", REVIEW),
        ("MUTYH", "1:45331556 C>T", "hemizygous", "AR", REVIEW),
        // The mode must be exactly AR.
        ("ATM", "11:108227849 C>T", "het", "AD", CLASS),
        ("ATM", "11:108227849 C>T", "het", "AD/AR", CLASS),
        ("SPINK1", "5:147828115 T>C", "het", "NA", CLASS),
        // One changed copy can cause a dominant condition, however the
        // symbol is spelled and whichever of two genes it is.
        ("MUTYH", "1:45331556 C>T", "het", "AR", CLASS),
        ("mutyh", "1:45331556 C>T", "het", "AR", CLASS),
        ("MUTYH ", "1:45331556 C>T", "het", "AR", CLASS),
        ("TOE1,MUTYH", "1:45331556 C>T", "het", "AR", CLASS),
        ("NTHL1&TSC2", "16:2046000 G>A", "het", "AR", CLASS),
        ("BRIP1", "17:61716051 G>A", "het", "AR", CLASS),
        // The list does not know the gene.
        ("DEMO1", "1:1000 G>A", "het", "AR", CLASS),
        // One copy has a reported risk of its own.
        ("CASQ2", "1:115710004 A>C", "het", "AR", CLASS),
        ("NBN", "8:89971213 T>C", "het", "AR", CLASS),
        ("MBD4", "3:129433223 G>A", "het", "AR", CLASS),
        ("MC1R", "16:89919709 C>T", "het", "AR", CLASS),
        // X-linked, in a woman and in a man with one X.
        ("GLA", "X:101398034 C>T", "het", "AR", CLASS),
        ("GLA", "chrX:101398034 C>T", "hemizygous", "AR", CLASS),
        ("WAS", "X:48684000 C>T", "hom_alt", "AR", CLASS),
        // No position to read the chromosome from.
        ("GLA", ".", "het", "AR", CLASS),
    ] {
        let line = first(&[row(gene, variant, genotype, mode)], "");
        assert!(
            line.contains(says),
            "{gene} {variant} {genotype} {mode}: {line}"
        );
        assert_eq!(line.contains("carrier"), says == CARRIER, "{line}");
    }

    let nthl1 = row("NTHL1", "16:2046000 G>A", "het", "AR");
    // A second P/LP row whose call needs confirmation.
    let held = r#"{"gene":"NTHL1","variant":"16:2047000 C>T","final":"Pathogenic","genotype":"het","inheritance":"AR","dp":30,"low_confidence":true,"call_evidence":"The call needs confirmation"}"#;
    assert!(first(&[nthl1.clone(), held.to_owned()], "").contains(HELD));
    // A second row that only CPSR's own rules call P/LP.
    let own_only = |gene: &str| {
        format!(
            r#"{{"gene":"{gene}","variant":"16:2047000 C>T","final":"VUS","cpsr":"Likely Pathogenic"}}"#
        )
    };
    assert!(first(std::slice::from_ref(&nthl1), &own_only("NTHL1")).contains(REVIEW));
    assert!(first(std::slice::from_ref(&nthl1), &own_only("GEN1")).contains(CARRIER));
    // ClinVar and CPSR's own class disagree on the row itself: its class is
    // open, so it reads as neither a carrier result nor a settled class.
    const OPEN: &str = "review the classification";
    for (gene, variant, mode) in [
        ("MUTYH", "1:45331556 C>T", "AR"),
        ("BRCA2", "13:32340300 G>A", "AD"),
    ] {
        let own = row(gene, variant, "het", mode);
        let line = first(std::slice::from_ref(&own), &own);
        assert!(line.contains(OPEN), "{line}");
        assert!(!line.contains("carrier"), "{line}");
        assert!(!line.contains(CLASS), "{line}");
        // A call that is not certain either is confirmed first.
        let held = own.replace(r#""low_confidence":false"#, r#""low_confidence":true"#);
        let line = first(std::slice::from_ref(&held), &held);
        assert!(
            line.ends_with("the call needs confirmation (below)"),
            "{line}"
        );
    }
    // An uncertain or filtered-out second variant never reaches these rows,
    // so the carrier line says what it looked at.
    assert!(first(&[nthl1], "").contains("and no second P/LP row in it"));
}

#[test]
fn export_and_mosaic_sections_validate_with_the_same_summary_schema() {
    let sample = Sample::new("report-export-mosaic", "S");
    put_export(&sample);
    put_mosaic(&sample);
    with_reports(&sample, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &["no-call in the gVCF", "a share of the cells lost the Y"],
            );
        }
    });
}

#[test]
fn both_reports_explain_construct_reads_and_always_report_calls() {
    let d = Sample::new("report-construct", "S");
    put_construct(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Known deep intronic sites (always reported)",
                "one copy, other copy not called ref (1/.)  Pathogenic",
                "reads: known lab-construct site (APP Swedish K670N/M671L): clear",
                "cDNA scan of every exon: 1 loci with reads across two or more exon junctions (read 3 exon regions on 1 contigs; 1 loci listed)",
                "chr21:25880551-25891785: 3 junctions, 24 reads",
                og_render::notes::CDNA_SCAN_NOTE,
            ],
        );
        assert!(!txt.contains("chr7:117548628 GTTT>G  het"));
        assert_eq!(html.matches("<td>NM_").count(), 3);
        has(
            html,
            &[
                "<td>one copy, other copy not called ref (1/.)</td>",
                "<td>chr21:25880551-25891785</td><td>3</td><td>24</td>",
                "Hits at a known lab-construct site (check the reads)</span><span class=\"value\"><span class=\"badge badge-yellow\">1<",
            ],
        );
        for (gene, call) in [
            ("USH2A", "ref, GQ 50 (gVCF block)"),
            ("CFTR", "het, GQ 40, DP 30"),
            (
                "GLA",
                "no call: no record in the VCF or the gVCF covers the site",
            ),
        ] {
            assert!(
                txt.lines()
                    .any(|line| line.contains(gene) && line.contains(call))
            );
            let row = format!("<td>{gene}</td>");
            let call_cell = format!("<td>{call}</td>");
            assert!(
                html.split("<tr>").any(|cells| {
                    let cells = cells.split("</tr>").next().unwrap();
                    cells.contains(&row) && cells.contains(&call_cell)
                }),
                "missing {call:?} in the {gene} row"
            );
        }
        for report in [txt, html] {
            has(
                report,
                &[
                    "one copy, other copy not called ref (1/.)",
                    "chr21:25880551-25891785",
                ],
            );
        }
        let site = "known lab-construct site (APP Swedish K670N/M671L): clear at the exon-edge clipping test, which does not rule out construct DNA (0 of 12 alt reads and 0 of 10 ref reads clipped at an exon edge)";
        has(txt, &[&format!("reads: {site}")]);
        has(html, &[&format!("<td>{site}</td>")]);
        // A real carrier is the likelier cause: the mark asks for a look at
        // the reads, not for doubt about the call.
        for report in [txt, html] {
            has(
                report,
                &[
                    "Lab constructs carry these alleles, but so do real carriers",
                    "The mark means check the reads, not doubt the call.",
                ],
            );
        }
    });
    d.put(
        CONSTRUCT_SCAN,
        "# cdna_scan: not run: no BAM\nchrom\tstart\tend\tjunctions\treads\tjunction_list\n",
    );
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &["cDNA scan of every exon: not run: no BAM"]);
            assert!(!report.contains("chr21:25880551-25891785"));
            assert!(!report.contains("Loci with spliced reads"));
        }
    });
    fs::remove_file(d.path(ALWAYS_REPORT)).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("Known deep intronic sites (always reported)"));
        }
    });
    // Every alt and every ref read clipped: the ref reads push the check to
    // clear, and the clipping test cannot tell this from construct DNA, so
    // the reports say only what the test establishes.
    d.put("clinvar/S_clinvar_cdna_check.tsv", "chrom\tpos\tref\talt\talt_reads\talt_clipped\tref_reads\tref_clipped\tcdna_check\tcdna_note\tconstruct_site\nchr21\t25897626\tTC\tGA\t9\t9\t6\t6\tclear\t\tAPP Swedish K670N/M671L\n");
    with_reports(&d, |txt, html| {
        let site = "known lab-construct site (APP Swedish K670N/M671L): clear at the exon-edge clipping test, which does not rule out construct DNA (9 of 9 alt reads and 6 of 6 ref reads clipped at an exon edge)";
        has(txt, &[&format!("reads: {site}")]);
        has(html, &[&format!("<td>{site}</td>")]);
        for report in [txt, html] {
            assert!(!report.contains("no sign of construct DNA"));
        }
    });
    // A hit that the read check flagged is not in the line that says not to
    // doubt the call. It has a line of its own.
    d.put("clinvar/S_clinvar_cdna_check.tsv", "chrom\tpos\tref\talt\talt_reads\talt_clipped\tref_reads\tref_clipped\tcdna_check\tcdna_note\tconstruct_site\nchr21\t25897626\tTC\tGA\t9\t9\t6\t0\tflagged\tcheck the reads\tAPP Swedish K670N/M671L\nchr7\t117548628\tGTTT\tG\t9\t0\t6\t0\tclear\t\tCFTR test site\n");
    with_reports(&d, |txt, html| {
        for (hit, caveat) in [
            ("CFTR chr7:117548628 GTTT>G", og_caveat::CONSTRUCT_CAVEAT),
            (
                "APP chr21:25897626 TC>GA",
                og_caveat::CONSTRUCT_FLAGGED_CAVEAT,
            ),
        ] {
            let line = format!("Known lab-construct site: {hit}. {caveat}");
            has(txt, &[&format!("  {line}\n")]);
            let line = line.replace('>', "&gt;").replace('\'', "&#x27;");
            has(html, &[&format!("<p class=\"note\">{line}</p>")]);
        }
    });
    // A damaged table (a gzip head that breaks off): the hits stay, and both
    // reports say that the table cannot be read. No table is another case.
    let damaged = "cDNA read check: the read-check table cannot be read. A hit without a flag was not checked. Run step 06 again.";
    let table = d.path("clinvar/S_clinvar_cdna_check.tsv");
    fs::write(&table, [0x1f, 0x8b, 8, 0]).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    damaged,
                    "25897626",
                    "not checked: the read-check table cannot be read",
                ],
            );
        }
    });
    fs::remove_file(&table).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "25897626",
                    "cDNA read check: no read-check table: the check failed, or an older step 06 made the hits. No hit was checked. Run step 06 again.",
                ],
            );
            assert!(!report.contains("the read-check table cannot be read"));
        }
    });
}

/// With secondary findings off, a hit in a closed gene is not in the hits, so
/// the lines of the construct sites cannot name it.
#[test]
fn an_opted_out_report_says_nothing_of_a_construct_hit_in_a_closed_gene() {
    let d = Sample::new("report-construct-closed", "S");
    put_closed_construct(&d);
    let told = ["LDLR", "11100000", og_caveat::CONSTRUCT_FLAGGED_CAVEAT];
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &told);
        }
    });
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    with_reports(&d, |txt, html| {
        for (name, report) in [("text", txt), ("HTML", html)] {
            has(report, &["GENEA"]);
            for closed in told {
                assert!(!report.contains(closed), "{closed} in the {name} report");
            }
        }
    });
}

#[test]
fn both_reports_put_the_smn_marker_beside_the_copy_numbers() {
    let d = Sample::new("report-parascopy", "S");
    put_parascopy(&d);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "SMN1 copies",
                    "2 (quality 33, filter PASS)",
                    "present, 5 of 40 reads carry it",
                    "SMN2 copies",
                    "does not prove 2+0",
                    "HBA1 and HBA2 together",
                ],
            );
        }
    });
    fs::remove_file(d.path(MARKER)).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &["silent-carrier marker", "not assessed"]);
            assert!(!report.contains("present, 5 of 40 reads carry it"));
        }
    });
}

#[test]
fn the_clinical_cards_explain_which_calls_did_not_count_as_rare() {
    let d = Sample::new("report-mane", "S");
    put_clinical_mane(&d, false);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "0 ClinVar P/LP, 2 rare HIGH-impact predictions for review (listed apart: 2 weak call(s), 1 of unknown frequency)",
                "No population frequency (may be very rare; not counted as rare): 1",
                "Weak genotype calls (check the reads): 1",
                "Frequency unknown (prioritized, not counted as rare): 1",
                "weak call (GQ 12 < 30): check the reads",
            ],
        );
        has(
            html,
            &[
                "No population frequency (may be very rare; not counted as rare)",
                "Weak genotype calls",
                "weak call (GQ 12 &lt; 30): check the reads",
            ],
        );
        for report in [txt, html] {
            has(
                report,
                &["may be very rare or private, or an artefact), not counted as rare"],
            );
            assert!(!report.contains("(not rare)"));
        }
    });
}

#[test]
fn the_hla_reports_distinguish_disagreement_from_no_comparison() {
    let bash = Sample::new("report-hla-qc", "S");
    put_hla_qc(&bash, false);
    with_reports(&bash, |txt, html| {
        has(
            txt,
            &[
                "OptiType check (HLA_QC=true, two fields):",
                "HLA-A    agree: T1K *01:01/*26:01, OptiType *26:01/*01:01",
                "HLA-B    disagree: T1K *57:01/*08:01, OptiType *58:01/*08:01 (the callers disagree at two fields; step 36 does not pass it to PharmCAT)",
                "HLA-C    not compared: T1K *07:01/*07:02, OptiType *07:01/*07:02 (T1K gives an allele quality 0 or below)",
                "KIR genes (T1K, KIR=true):",
                "KIR2DL1  KIR2DL1*00302 (quality 60) / KIR2DL1*0010101 (quality 35)",
                "KIR3DL1  KIR3DL1*0150201 (quality 50)",
                "No allele called (absent, or too few reads): KIR2DS1",
                og_render::notes::KIR_NOTE,
            ],
        );
        has(
            card(html, "HLA Typing"),
            &[
                "HLA-A: T1K vs OptiType",
                "agree: T1K *01:01/*26:01, OptiType *26:01/*01:01",
                "HLA-B: T1K vs OptiType",
                "disagree: T1K *57:01/*08:01, OptiType *58:01/*08:01",
                "not compared: T1K *07:01/*07:02",
                "T1K gives an allele quality 0 or below",
                "KIR2DL1*00302 (quality 60) / KIR2DL1*0010101 (quality 35)",
                "No allele called (absent, or too few reads): KIR2DS1",
                og_render::notes::KIR_NOTE,
            ],
        );
    });

    let nf = Sample::new("report-hla-qc-nf", "S");
    put_hla_qc(&nf, true);
    with_reports(&nf, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "not compared: OptiType not run: no read pairs at HLA-A, HLA-B or HLA-C in this BAM",
                    "KIR not typed: T1K found too few reads at the KIR genes",
                ],
            );
        }
    });
}

#[test]
fn a_pypgx_only_call_is_reported_with_its_quality_and_depth_evidence() {
    let d = Sample::new("report-pgx-evidence", "S");
    put_pgx_evidence(&d, "ok");
    with_reports(&d, |txt, html| {
        let block = txt
            .split_once("## PGx copy number")
            .unwrap()
            .1
            .split("##")
            .next()
            .unwrap();
        has(block, &["GSTM1    WholeDel2 (pypgx, read depth)"]);
        assert!(!block.contains("UGT2B17"));
        has(html, &["PGx Copy Number", "WholeDel2 (pypgx, read depth)"]);
        assert!(!html.contains("CNVpytor deletion chr4:68500001-68650000"));
        let depth = "CYP2D6 depth check: ok;";
        let shares = "share of the depth at MAPQ >= 1 / >= 20: Cyrius's region with REP6 0.91 / 0.84, gene body without REP6 0.99 / 0.97";
        let alt = "Not assessable on this reference: GSTT1 (GRCh38 has it only on the ALT contig chr22_KI270879v1_alt";
        let weak = "Low-confidence: CYP2C19 *1/*2 rests on chr10:94781859 G>A GQ 12 AD 26,3: check the reads";
        let text_depth = txt
            .lines()
            .find(|line| line.trim_start().starts_with(depth))
            .unwrap();
        has(text_depth, &[shares]);
        let html_depth = html.lines().find(|line| line.contains(depth)).unwrap();
        has(html_depth, &[&og_render::escape::e(shares)]);
        let probable = "*2/*41, Normal Metabolizer; not passed to PharmCAT";
        has(
            txt,
            &[
                depth,
                alt,
                weak,
                &format!("Probable (one caller: pypgx): {probable}"),
            ],
        );
        has(
            html,
            &[
                &og_render::escape::e(depth),
                &og_render::escape::e(alt),
                &og_render::escape::e(weak),
                "Probable (one caller: pypgx)",
                probable,
            ],
        );
    });
    put_pgx_evidence(&d, "unreliable");
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("Probable (one caller: pypgx)"));
        }
    });
}

#[test]
fn the_paraphase_report_distinguishes_disagreement_agreement_and_one_caller() {
    let d = Sample::new("report-paraphase", "S");
    put_paraphase(&d, 1);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "\n  HBA2: 1 (called); genotype -a/aa (3 alpha-globin genes); 4.2 kb deletion (-a4.2): HBA2 lost\n",
                "\n  SMN1 by both tools: Paraphase 2, Parascopy 1 (quality 33, filter PASS): they DISAGREE: check both before using either\n",
                "\n  Variants on phased haplotypes: 1\n",
            ],
        );
        has(
            card(html, "Paralog Genes (Paraphase)"),
            &[
                "<td>HBA2</td><td>1</td>",
                "they DISAGREE",
                "PacBio HiFi reads only",
                "HBA2 lost",
                "Variants on phased haplotypes",
            ],
        );
    });
    put_paraphase(&d, 2);
    with_reports(&d, |txt, html| {
        let reading = "Parascopy 2 (quality 33, filter PASS): the two agree";
        has(
            txt,
            &[&format!("\n  SMN1 by both tools: Paraphase 2, {reading}\n")],
        );
        has(card(html, "Paralog Genes (Paraphase)"), &[reading]);
    });
    fs::remove_file(d.path(SMN)).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("SMN1 by both tools"));
        }
    });
    let missing = Sample::new("report-paraphase-missing", "S");
    with_reports(&missing, |txt, _| {
        has(txt, &["\n  - Paralog genes (Paraphase, PacBio HiFi)\n"]);
    });
}

fn card<'a>(html: &'a str, title: &str) -> &'a str {
    html.split_once(&format!("<h2>{title}</h2>"))
        .unwrap_or_else(|| panic!("missing {title} card"))
        .1
        .split_once("\n  </div>")
        .unwrap_or_else(|| panic!("unclosed {title} card"))
        .0
}

fn report_row<'a>(text: &'a str, locus: &str) -> &'a str {
    let mut rows = text
        .lines()
        .filter(|line| line.trim_start().starts_with(&format!("{locus} ")));
    let row = rows.next().unwrap_or_else(|| panic!("missing {locus} row"));
    assert!(rows.next().is_none(), "more than one {locus} row");
    row
}

#[test]
fn stranger_reports_distinguish_fresh_outdated_and_stale_results() {
    let d = Sample::new("report-stranger-status", "S");
    put_stranger(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &["LOCUS_B  20/75  full_mutation", "can be wrong at some loci"],
        );
        has(
            card(html, "Repeat Expansions"),
            &[
                "<td>LOCUS_B</td><td>20/75</td><td>full_mutation</td>",
                "can be wrong at some loci",
            ],
        );
    });

    d.date(STRANGER, STARTED - 120);
    with_reports(&d, |txt, html| {
        let html = card(html, "Repeat Expansions");
        has(txt, &["Stranger grades are omitted.", "Rerun step 9b."]);
        has(html, &["rerun step 9b"]);
        assert!(!txt.contains("did not run"));
        assert!(!html.contains("not run"));
    });

    d.put(
        RUN,
        format!("meta\tstarted_epoch\t{STARTED}\nstep\t09\tskipped\n"),
    );
    with_reports(&d, |_, html| {
        let html = card(html, "Repeat Expansions");
        has(html, &["Stale"]);
        assert!(!html.contains("Complete"));
    });
}

#[test]
fn repeat_reports_show_the_sizing_limits_and_extra_tract_readings() {
    let d = Sample::new("report-repeat-sizing", "S");
    put_repeat_sizing(&d);
    with_reports(&d, |txt, html| {
        let html = card(html, "Repeat Expansions");
        has(
            txt,
            &[
                "In an intermediate range (bin/str_intermediate_ranges.tsv): HTT, DMPK",
                "RFC1 motif count: benign_motif: motif AAAAG (benign) in 22 of 24 repeat reads (92%): the flag is not supported",
                ">=80/>=130",
            ],
        );
        has(
            html,
            &[
                "size not determined (flanking reads only)",
                "In an intermediate range",
                "HTT, DMPK",
                "RFC1 motif count: benign_motif",
                "<td>&gt;=80/&gt;=130</td>",
            ],
        );
        assert_eq!(html.matches("<tr><td>").count(), 10);
        let flanking = report_row(txt, "LOCUS_FL");
        assert_ne!(flanking.split_whitespace().nth(2), Some("normal"));
        has(
            flanking,
            &["not sized  this is not a normal result; size not determined (flanking reads only)"],
        );
        let spanning = report_row(txt, "LOCUS_SP");
        assert_eq!(spanning.split_whitespace().nth(2), Some("normal"));
        assert!(!spanning.contains("size not determined"));
        has(
            report_row(txt, "HTT"),
            &[
                "27-35: intermediate for the usual CAA-interrupted sequence (not disease-causing; can expand into the HD range in children, mostly when passed on by the father)",
                "https://www.ncbi.nlm.nih.gov/books/NBK1305/",
            ],
        );
    });

    let d = Sample::new("report-extra-repeats-exa", "S");
    put_extra_repeats(&d, extra_repeats_exa());
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "CFTR intron 9 (legacy IVS8) TG and poly-T tract: TG11/TG12 5T/7T",
                "    5T: 1 copy",
                "UGT1A1 promoter TA repeat: TA6/TA7",
                "SLC6A4 5-HTTLPR promoter length polymorphism: not tested",
            ],
        );
        has(
            card(html, "Repeat Expansions"),
            &["TG11/TG12 5T/7T", "5T: 1 copy", "TA6/TA7", "5-HTTLPR"],
        );
    });

    let d = Sample::new("report-extra-repeats-exb", "S");
    put_extra_repeats(&d, extra_repeats_exb());
    with_reports(&d, |txt, _| assert!(!txt.contains("5T:")));
}

#[test]
fn empty_repeat_vcf_lists_unsized_extra_tracts_and_missing_key_loci() {
    let d = Sample::new("report-empty-repeats", "S");
    put_extra_repeats(&d, ExtraRepeats::default());
    with_reports(&d, |txt, _| {
        for locus in EH_LOCI {
            has(txt, &[&format!("{locus:<8} not in output")]);
        }
        has(
            txt,
            &["CFTR intron 9 (legacy IVS8) TG and poly-T tract: not sized"],
        );
    });
}

#[test]
fn clinvar_reports_show_call_quality_and_allele_frequency() {
    let d = Sample::new("report-clinvar-quality", "S");
    put_clinvar_quality(&d);
    with_reports(&d, |txt, html| {
        let held = "Calls needing confirmation, omitted from the confident count";
        let numeric = "Low-confidence calls (GQ below 30 or DP below 10), not counted";
        let badge = |label, count| {
            format!(
                "{label}</span><span class=\"value\"><span class=\"badge badge-yellow\">{count}</span>"
            )
        };
        assert_eq!(
            [
                txt.contains("Calls needing confirmation, listed separately: 2"),
                html.contains(&badge(held, 2)),
            ],
            [false, false],
            "the confirmation count must exclude the numeric-only failure"
        );
        has(html, &[&badge(held, 1), &badge(numeric, 1)]);
        has(
            txt,
            &[
                "frequency: gnomAD AF 0.03; common: unlikely to be a high-penetrance finding",
                "frequency: gnomAD AF unknown",
                "call: low-confidence call (GQ 12, DP 6): check the reads",
                "Calls needing confirmation, listed separately: 1",
                "Low-confidence calls (GQ below 30 or DP below 10), listed but not counted above: 1",
                "No genotype quality or read depth. Confirm with clinical testing",
            ],
        );
        has(
            html,
            &[
                "<td>gnomAD AF 0.03; common: unlikely to be a high-penetrance finding</td>",
                "<th>gnomAD frequency</th>",
                "<td>low-confidence call (GQ 12, DP 6): check the reads</td>",
            ],
        );
        for report in [txt, html] {
            has(
                report,
                &["some recessive and founder alleles are that common"],
            );
        }
    });
    fs::remove_dir_all(d.path("vep")).unwrap();
    with_reports(&d, |txt, _| {
        has(
            txt,
            &["gnomAD AF: unknown for every hit (no VEP output (step 13) in this folder)"],
        )
    });
}

#[test]
fn mito_reports_show_polyc_and_annotation_status() {
    let d = Sample::new("report-mito-annotation", "S");
    put_mito_calls(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Heteroplasmic (AF 0.05 to 0.95, outside the D-loop length-variable tracts): 1",
                "Calls in the D-loop length-variable tracts (m.303-315, m.514-524, m.568-573, m.16184-16193; length variants and substitutions, common and artefact-prone): 2",
                "chrM:16189 T>C  AF 0.3  (substitution, not a length change; not counted as heteroplasmy)",
                "ClinVar and gnomAD: not annotated (no annotation table",
                "MITO_VARIANTS",
            ],
        );
        assert!(
            !txt.contains("Length heteroplasmy in the D-loop length-variable tracts (m."),
            "{txt}"
        );
        has(
            html,
            &[
                "Calls in the D-loop length-variable tracts (length variants and substitutions)",
                "substitution, not a length change",
            ],
        );
    });
    put_mito_databases(&d);
    annotate_mito(&d, true);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "ClinVar pathogenic or likely pathogenic: 1",
                "chrM:3243 A>G  AF 0.3  ClinVar Pathogenic (reviewed_by_expert_panel; MELAS)  gnomAD AF hom 0.00002, het 0.0003",
                "2026-10-05",
            ],
        );
        assert!(!txt.contains("fileDate 2026-10-05"));
        has(html, &["<td>MELAS</td>"]);
    });
    annotate_mito(&d, false);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "ClinVar not annotated: no ",
                "gnomAD not annotated: no ",
                "ClinVar pathogenic or likely pathogenic: not assessed (no ClinVar file)",
            ],
        );
        // No ClinVar file, no lookup: never a count of 0.
        assert!(
            !txt.contains("ClinVar pathogenic or likely pathogenic: 0"),
            "{txt}"
        );
        has(html, &["not assessed (no ClinVar file)"]);
    });
    d.date(MITO_ANNOTATION, STARTED - 120);
    with_reports(&d, |txt, _| {
        has(txt, &["older than the chrM calls: rerun step 20"])
    });
}

/// An annotation table whose NuMT filter marked nothing says so in both
/// reports, beside the annotation; a table without the line says nothing.
#[test]
fn mito_reports_warn_when_the_numt_filter_marked_nothing() {
    let d = Sample::new("report-mito-numt", "S");
    put_mito_calls(&d);
    put_mito_databases(&d);
    annotate_mito(&d, true);
    let warning = "NuMT filter: NuMT filter used a default depth";
    with_reports(&d, |txt, html| {
        assert!(!txt.contains(warning) && !html.contains(warning));
    });
    let path = d.path(MITO_ANNOTATION);
    let table = fs::read_to_string(&path).unwrap();
    fs::write(
        &path,
        format!("{}\n{table}", og_summary::mito::NUMT_DEFAULT),
    )
    .unwrap();
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                warning,
                "low-level heteroplasmy here can come from nuclear copies of mtDNA",
            ],
        );
        has(html, &[warning]);
    });
}

#[test]
fn mito_review_reports_unresolved_plp_separately_from_attributed_counts() {
    let d = Sample::new("report-mito-unresolved-allele-filter", "S");
    d.gzip(
        MITO_CALLS,
        &format!(
            "{VCF}chrM\t3243\t.\tA\tC,G\t.\tPASS\tAS_FilterStatus=base_qual|.\tGT:AF\t1/2:0.10,0.30\n"
        ),
    );
    d.old(MITO_CALLS);
    d.put(
        "mito/S_haplocheck.txt",
        "Sample\tContamination Status\tContamination Level\nS\tNO\t0.00\n",
    );
    put_mito_databases(&d);
    annotate_mito(&d, true);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "ClinVar pathogenic or likely pathogenic: 0",
                "ClinVar P/LP observations with unresolved allele filters: 1",
                "Listed mtDNA disease variants (a short list of common point variants, assets/mito_confirmed.tsv; not a full screen): 0",
            ],
        );
        let annotated = txt
            .lines()
            .find(|line| line.contains("chrM:3243 A>G"))
            .unwrap();
        has(annotated, &["unresolved allele filter"]);
        has(
            html,
            &[
                "ClinVar P/LP observations with unresolved allele filters",
                "<td>unresolved allele filter</td>",
            ],
        );
    });
}

/// No confirmed variant in a blood or saliva genome: the level of
/// m.3243A>G in blood falls with age and can drop below detection, so the
/// zero count must say it does not rule a mitochondrial disease out.
#[test]
fn mito_zero_confirmed_count_says_the_sampled_tissue_can_miss_heteroplasmy() {
    let d = Sample::new("report-mito-zero-confirmed-tissue", "S");
    d.gzip(
        MITO_CALLS,
        &format!("{VCF}chrM\t750\t.\tA\tG\t.\tPASS\t.\tGT:AF\t0/1:0.10\n"),
    );
    d.old(MITO_CALLS);
    d.put(
        "mito/S_haplocheck.txt",
        "Sample\tContamination Status\tContamination Level\nS\tNO\t0.00\n",
    );
    put_mito_databases(&d);
    annotate_mito(&d, true);
    with_reports(&d, |txt, html| {
        let caveat = [
            "Heteroplasmy levels are those of the sampled tissue",
            "falls with age and can drop below detection",
            "a low level or no call in blood or saliva does not rule out a mitochondrial disease",
        ];
        has(
            txt,
            &[
                "Listed mtDNA disease variants (a short list of common point variants, assets/mito_confirmed.tsv; not a full screen): 0",
            ],
        );
        has(txt, &caveat);
        has(txt, &["The level of m.3243A>G in blood"]);
        has(html, &caveat);
    });
}

#[test]
fn parascopy_catalog_reports_call_readings_and_unresolved_regions() {
    let d = Sample::new("report-parascopy-catalog", "S");
    put_parascopy_catalog(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "HBA1 and HBA2 together (alpha-globin genes, from depth): 4",
                "  GBA1, GBAP1 (agCN): 4 (2 region(s), quality 38 or more, filter PASS). Reading: agCN of GBA1",
                "  AMY1A, AMY1B, AMY1C (agCN): not assessed: no read over",
            ],
        );
        let c4 = report_row(txt, "C4A,");
        // One region passes and one is LowQual: the locus keeps its reading.
        has(
            c4,
            &[
                "C4A, C4B (agCN): chr6",
                "Reading: agCN of C4A and C4B together",
            ],
        );
        has(
            card(html, "SMN1/SMN2 Copy Number (Parascopy)"),
            &[
                "<td>GBA1, GBAP1</td>",
                "<th>Copies together (agCN)</th>",
                "Gaucher",
            ],
        );
    });
}

#[test]
fn paralog_reports_explain_missing_failed_and_paraphase_only_steps() {
    let d = Sample::new("report-paralog-availability", "S");
    d.gzip(
        "vcf/S.vcf.gz",
        &format!("{VCF}chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
    );
    with_reports(&d, |txt, html| {
        let line = "Paralog copy number: not checked (neither step 35 nor step 35b ran)";
        has(txt, &[&format!("## Paralog Copy Number\n---\n  {line}\n")]);
        has(card(html, "Paralog Copy Number"), &["Not checked", line]);
    });
    d.put(
        RUN,
        format!("meta\tstarted_epoch\t{STARTED}\nstep\t35\tfailed (exit 1)\n"),
    );
    with_reports(&d, |txt, _| {
        has(
            txt,
            &["Paralog copy number: not checked (step 35 failed, step 35b not run)"],
        )
    });
    fs::remove_file(d.path(RUN)).unwrap();

    d.put(PARAPHASE_CN, format!("{PARAPHASE_HEADER}{HBA1}{HBA2}"));
    with_reports(&d, |txt, html| {
        has(txt, &["HBA2: 2 (called)"]);
        assert!(!txt.contains("not checked"));
        assert!(!html.contains("Not checked"));
    });
    d.put(
        PARAPHASE_CN,
        format!("{PARAPHASE_HEADER}smn1\tSMN1\t2\tcalled\t.\t4\t90\t31\n"),
    );
    with_reports(&d, |txt, _| {
        assert!(!txt.contains("Paralog copy number: not checked"))
    });
}

#[test]
fn paralog_reports_explain_hba_marker_and_copy_number_readings() {
    let d = Sample::new("report-paralog-readings", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}{SMN_EXON_7}"));
    let after_cn = "  SMN1 copies: 2 (quality 33, filter PASS)\n  SMN1 g.27134T>G silent-carrier marker (rs143838139): ";
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "## SMN1/SMN2 Copy Number (Parascopy, short reads)",
                "  SMN2 copies: 2 (quality 30, filter PASS)\n",
                "  SMN1 and SMN2 together (agCN) at exon 7: 4 (quality 60, filter PASS)\n",
                "  Reading: two SMN1 copies: reduced carrier risk by copy number, not a non-carrier result; small variants inside SMN1 and both copies on one chromosome (2+0, a silent carrier) are not assessed\n",
                &format!("{after_cn}not assessed\n"),
                "step 35 wrote no S_smn1_marker.tsv",
                "SMN1 marker caveat: Found on SMN1 by a test specific to SMN1, the marker raises",
                "HBA1/HBA2 copy number (alpha-thalassaemia deletions): neither step 35's read-depth count",
            ],
        );
        assert!(!txt.contains("HBA1 and HBA2 together"));
        assert!(!txt.contains("not checked"));
        assert!(!html.contains("Not checked"));
        has(
            card(html, "SMN1/SMN2 Copy Number (Parascopy)"),
            &[
                ">SMN1 copies<",
                "2 (quality 33, filter PASS)",
                ">SMN2 copies<",
                "reduced carrier risk by copy number, not a non-carrier result",
                "small variants inside SMN1",
                "CYP21A2 and the gene-dosage loci have no Parascopy model",
                "step 35 counts them from read depth against flanking sequence",
            ],
        );
    });
    // put_parascopy writes a marker table of an older step 35, whose message
    // gave a higher risk of 2+0 from the pooled reads. The report reads it
    // again from its counts: the counts stay, the direction is conditional.
    put_parascopy(&d);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(
                !report.contains("this marker goes with a higher chance"),
                "{report}"
            );
            has(
                report,
                &[
                    "5 of 40 reads carry G at the SMN1 and SMN2 copies of the site together",
                    "these pooled reads do not resolve whether SMN1 carries the marker",
                    "a G on SMN2 alone gives this reading",
                    "An SMN1-specific test can",
                ],
            );
        }
        let caveat = og_render::sections::smn1::SMN1_MARKER_CAVEAT;
        has(
            txt,
            &[
                &format!("{after_cn}present, 5 of 40 reads carry it, about 0.5 copies\n"),
                "  SMN1 marker reading: SMN1 g.27134T>G (rs143838139): present",
                &format!("\n  SMN1 marker caveat: {caveat}\n"),
                "  HBA1 and HBA2 together (alpha-globin genes, from depth): 4 (four alpha-globin genes in total: no net loss; a deletion balanced by a triplication on the other chromosome, and point variants such as Hb Constant Spring, are not excluded; estimate 4.02)\n",
            ],
        );
        has(
            card(html, "SMN1/SMN2 Copy Number (Parascopy)"),
            &[
                ">SMN1 g.27134T&gt;G silent-carrier marker (rs143838139)<",
                "present, 5 of 40 reads carry it",
                &og_render::escape::e(caveat),
                "does not prove 2+0",
                ">HBA1 and HBA2 together (alpha-globin genes, from depth)<",
                "estimate 4.02",
            ],
        );
    });
    d.put(MARKER, "metric\tvalue\nstatus\tmaybe\n");
    with_reports(&d, |txt, _| {
        has(
            txt,
            &[
                &format!("{after_cn}not assessed\n"),
                "S_smn1_marker.tsv has no status row",
            ],
        )
    });
    d.put(HBA, HBA_DEPTH_3);
    with_reports(&d, |txt, _| {
        has(
            txt,
            &[
                "from depth): 3 (three alpha-globin genes in total, one fewer than four (phase not read:",
                "also total three, and that carrier can pass on the double deletion); estimate 3.01)",
            ],
        )
    });
    d.put(HBA, HBA_LOW);
    with_reports(&d, |txt, _| {
        has(txt, &["from depth): not assessed: flank depth under 8x"])
    });
    // A table an older step 35 wrote names a genotype a depth total cannot
    // give: the report reads it as the total.
    let legacy = |n: &str, message: &str| {
        format!(
            "metric\tvalue\nstatus\tcalled\nalpha_globin_genes\t{n}\nestimate\t{n}.02\nmessage\t{message}\n"
        )
    };
    d.put(
        HBA,
        legacy("4", "four alpha-globin genes (aa/aa): no deletion seen"),
    );
    with_reports(&d, |txt, html| {
        let four = og_render::sections::hba::FOUR_GENES;
        has(txt, &[&format!("from depth): 4 ({four}; estimate 4.02)\n")]);
        has(html, &[&og_render::escape::e(four)]);
        assert!(!txt.contains("aa/aa") && !txt.contains("no deletion seen"));
        assert!(!html.contains("aa/aa") && !html.contains("no deletion seen"));
    });
    d.put(
        HBA,
        legacy(
            "3",
            "three alpha-globin genes: one gene lost on one chromosome (-a/aa, as -a3.7 or -a4.2), a silent carrier; unconfirmed: this short-read count has been checked on one real genome only (HG002, four genes), so a count under four needs a clinical test before it means anything",
        ),
    );
    with_reports(&d, |txt, _| {
        let three = og_render::sections::hba::THREE_GENES;
        has(
            txt,
            &[&format!(
                "from depth): 3 ({three}; unconfirmed: this short-read count"
            )],
        );
        assert!(!txt.contains("-a/aa"));
    });
    d.put(SMN, format!("{SMN_HEADER}{SMN_CARRIER}"));
    with_reports(&d, |txt, _| {
        has(
            txt,
            &["  Reading: one SMN1 copy: the pattern of an SMA carrier\n"],
        )
    });
}

#[test]
fn an_older_summary_with_a_non_carrier_smn1_reading_is_read_again() {
    // A summary written by an older step 35 says "not a carrier by copy
    // number" for two SMN1 copies. Rendering it alone, with no new collect,
    // must not print that: the report reads the stored SMN1 count again, or
    // drops the old words when no count is stored.
    fn put(summary: &mut Value, path: &[&str], to: Value) {
        let mut v = summary;
        for k in path {
            let Value::Object(o) = v else { panic!("{k}") };
            v = o.get_mut(*k).expect(k);
        }
        *v = to;
    }
    let d = Sample::new("report-legacy-smn-reading", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}{SMN_EXON_7}"));
    let legacy = "two SMN1 copies: not a carrier by copy number; a 2+0 carrier (both copies on one chromosome) cannot be ruled out";
    let mut summary = d.collect();
    let data = ["sections", "parascopy", "data"];
    put(
        &mut summary,
        &[&data[..], &["reading"]].concat(),
        Value::Str(legacy.to_owned()),
    );
    render_value(&d, &summary, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("not a carrier by copy number"), "{report}");
            has(
                report,
                &["two SMN1 copies: reduced carrier risk by copy number, not a non-carrier result"],
            );
        }
    });
    put(
        &mut summary,
        &[&data[..], &["smn1", "cn"]].concat(),
        Value::Null,
    );
    render_value(&d, &summary, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("not a carrier by copy number"), "{report}");
            has(
                report,
                &["not assessed: an older step 35 wrote this reading as a non-carrier result"],
            );
        }
    });
}

#[test]
fn an_older_paraphase_table_or_summary_reads_as_step_35_does() {
    // Step 35b wrote "not a carrier by copy number" for two SMN1 copies. An
    // old table that is collected today, and an old summary that is only
    // rendered, must not say it beside step 35's "not a non-carrier result".
    let old = "not a carrier by copy number; a 2+0 carrier (both SMN1 copies on one chromosome) or an intragenic SMN1 variant is not ruled out; Paraphase counted one SMN1 haplotype twice";
    let check = |txt: &str, html: &str| {
        for report in [txt, html] {
            assert!(!report.contains("not a carrier by copy number"), "{report}");
            has(
                report,
                &[
                    "reduced carrier risk by copy number, not a non-carrier result; a 2+0 carrier (both SMN1 copies on one chromosome) or an intragenic SMN1 variant is not ruled out; Paraphase counted one SMN1 haplotype twice",
                    "two SMN1 copies: reduced carrier risk by copy number, not a non-carrier result",
                ],
            );
        }
    };
    let d = Sample::new("report-legacy-paraphase-detail", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}{SMN_EXON_7}"));
    d.put(
        PARAPHASE_CN,
        format!("{PARAPHASE_HEADER}smn1\tSMN1\t2\tcalled\t{old}\t4\t90\t31\n{HBA1}"),
    );
    with_reports(&d, |txt, html| check(txt, html));
    let mut summary = d.collect();
    let mut v = &mut summary;
    for k in ["sections", "paralogs", "data", "genes"] {
        let Value::Object(o) = v else { panic!("{k}") };
        v = o.get_mut(k).expect(k);
    }
    let Value::Array(genes) = v else {
        panic!("the genes")
    };
    let Some(Value::Object(smn1)) = genes.iter_mut().find(
        |g| matches!(g, Value::Object(o) if o.get("gene") == Some(&Value::Str("SMN1".into()))),
    ) else {
        panic!("the SMN1 row")
    };
    smn1.insert("detail".into(), Value::Str(old.into()));
    render_value(&d, &summary, check);
}

#[test]
fn a_marker_message_agrees_with_its_state() {
    // The reason step 35 wrote for a check that failed stays.
    let d = Sample::new("report-marker-message-state", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}{SMN_EXON_7}"));
    d.put(MARKER, "metric\tvalue\nmarker\tSMN1 g.27134T>G\nrsid\trs143838139\nstatus\tnot assessed\nalt_reads\t.\ndepth\t.\nfraction\t.\ncopies\t.\nsmn1_pscn\t.\nagcn\t.\nmessage\tSMN1 g.27134T>G (rs143838139): not assessed, the check failed; see the log of step 35. This marker does not prove 2+0, and its absence does not rule 2+0 out.\n");
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(report, &["the check failed; see the log of step 35"]);
        }
    });
    // A stored reading whose counts cannot belong to its status is not
    // assessed in its message too, whatever the message said.
    let fresh = d.collect();
    for (status, alt, depth) in [
        ("present", Value::Null, Value::Null),
        ("present", Value::Str("0".into()), Value::Str("40".into())),
        ("uncertain", Value::Str(".".into()), Value::Str(".".into())),
        ("not seen", Value::Str("10".into()), Value::Str("40".into())),
    ] {
        let mut summary = fresh.clone();
        let mut v = &mut summary;
        for k in ["sections", "parascopy", "data", "smn1_marker"] {
            let Value::Object(o) = v else { panic!("{k}") };
            v = o.get_mut(k).expect(k);
        }
        let Value::Object(o) = v else {
            panic!("the marker")
        };
        o.insert("status".into(), Value::Str(status.into()));
        o.insert("alt_reads".into(), alt);
        o.insert("depth".into(), depth);
        o.insert(
            "message".into(),
            Value::Str("a stored reading. SMN1 has 3 copies here".into()),
        );
        render_value(&d, &summary, |txt, html| {
            for report in [txt, html] {
                has(
                    report,
                    &["not assessed, the stored reading has no usable read counts"],
                );
                assert!(!report.contains("a stored reading. SMN1"), "{status}");
            }
        });
    }
}

#[test]
fn an_older_marker_reading_without_usable_counts_is_not_assessed() {
    // Reworded from its stored counts, an older summary's marker reading
    // with no counts printed ". of . reads", and one with zeros "0 of 0
    // reads". Both the state and the reading say not assessed.
    let d = Sample::new("report-legacy-marker-counts", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}{SMN_EXON_7}"));
    put_parascopy(&d);
    let fresh = d.collect();
    let with = |alt: Value, depth: Value| {
        let mut summary = fresh.clone();
        let mut v = &mut summary;
        for k in ["sections", "parascopy", "data", "smn1_marker"] {
            let Value::Object(o) = v else { panic!("{k}") };
            v = o.get_mut(k).expect(k);
        }
        let Value::Object(o) = v else {
            panic!("the marker")
        };
        o.insert("alt_reads".into(), alt);
        o.insert("depth".into(), depth);
        o.insert(
            "message".into(),
            Value::Str("with two SMN1 copies this marker goes with a higher chance of 2+0".into()),
        );
        summary
    };
    let text = |v: &str| Value::Str(v.to_owned());
    for summary in [
        with(Value::Null, Value::Null),
        with(text("."), text(".")),
        with(text("0"), text("0")),
    ] {
        render_value(&d, &summary, |txt, html| {
            for report in [txt, html] {
                has(
                    report,
                    &["not assessed, the stored reading has no usable read counts"],
                );
                for old in [". of . reads", "0 of 0 reads", "goes with a higher chance"] {
                    assert!(!report.contains(old), "{old}: {report}");
                }
            }
            has(
                txt,
                &["silent-carrier marker (rs143838139): not assessed\n"],
            );
        });
    }
    // Control: with its counts, the same old message is worded from them.
    render_value(&d, &with(text("5"), text("40")), |txt, _| {
        has(
            txt,
            &["present, 5 of 40 reads carry it", "5 of 40 reads carry G"],
        );
    });
}

#[test]
fn copy_number_reports_distinguish_dosage_interval_and_missing_tables() {
    let only = Sample::new("report-dosage-only", "S");
    put_dosage_only(&only);
    with_reports(&only, |txt, html| {
        has(
            txt,
            &["HP (haptoglobin) copies (from depth): 3 (estimate 3.04)"],
        );
        has(html, &[">HP (haptoglobin) copies (from depth)<"]);
    });

    let d = Sample::new("report-cn-tables", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_EXON_7}"));
    with_reports(&d, |txt, _| {
        has(
            txt,
            &[
                "  CYP21A2 (RCCX module, from depth and six PSV sites): not assessed (step 35's <id>_cyp21a2_psv.tsv is not in this run's output)\n",
                "  Gene-dosage loci (HP, LCE3B/LCE3C, CCL3L1): not assessed (step 35's <id>_cn_dosage.tsv",
                "  Copy-number intervals (ClinGen recurrent regions, carrier deletions, AZF; from depth): not assessed (step 35's <id>_cn_intervals.tsv",
            ],
        );
        assert!(!txt.contains("is not assessed"));
        assert!(!txt.contains("CYP21A2 has no Parascopy model"));
    });
    put_cn_tables(&d);
    with_reports(&d, |txt, full| {
        let html = card(full, "SMN1/SMN2 Copy Number (Parascopy)");
        has(
            txt,
            &[
                "  CYP21A2 (RCCX module, from depth and six PSV sites): 1 CYP21A2 copies, module total 3 of 4, finding deletion. Reading: one RCCX module fewer",
                "  HP (haptoglobin) copies (from depth): 3 (estimate 3.04). Reading: three copies of the duplicated HP exons: Hp2-1\n",
                "  LCE3B/LCE3C copies (from depth): 1 (estimate 0.98). Reading: LCE3B and LCE3C deleted",
                "  CCL3L1/CCL3L3 copies (from depth): not assessed (check_failed)\n",
                "  Copy-number intervals (ClinGen recurrent regions, carrier deletions, AZF; from depth): 3 rows (2 called, 1 not assessed); 1 with a deletion or a duplication\n",
                "    1 with a change that concerns your own health: see Clinical, Structural variants, Recurrent copy-number regions (step 35, from depth)\n",
            ],
        );
        assert!(!txt.contains("CFTRdele2,3"));
        // The person's own recurrent CNV is a Clinical finding with its
        // reading, never only a carrier line under "pass on to a child".
        let row = "  Deletion: 22q11.2 recurrent (DGS/VCFS) region (proximal, A-D) (includes TBX1) (22q11.2_LCR_A-LCR_D, chr22:18924718-21111383), 1 of 2 copies\n    Reading: a change of this region can affect your own health";
        let at = txt.find(row).expect("the row and its reading");
        let carrier = txt.find(": What could I pass on to a child?").unwrap();
        let clinical = txt
            .find(": Is there anything to take to a doctor?")
            .unwrap();
        assert!(clinical < at && at < carrier, "{txt}");
        assert_eq!(txt.matches("22q11.2_LCR_A-LCR_D, chr22").count(), 1);
        has(
            &txt[at..],
            &[
                "confirm with a clinical test (chromosomal microarray or MLPA) and see a clinical geneticist",
            ],
        );
        let clinical_card = card(full, "Recurrent copy-number regions (step 35, from depth)");
        has(
            clinical_card,
            &[
                "<td>22q11.2_LCR_A-LCR_D</td><td>chr22:18924718-21111383</td><td>1 of 2</td><td>deletion</td><td>a change of this region can affect your own health",
            ],
        );
        has(
            html,
            &[
                ">CYP21A2 (RCCX module, from depth and six PSV sites)<",
                "1 CYP21A2 copies, module total 3 of 4, finding deletion",
                ">HP (haptoglobin) copies (from depth)<",
                ">CCL3L1/CCL3L3 copies (from depth)<",
                "3 rows (2 called, 1 not assessed); 1 with a deletion or a duplication",
                "1 with a change that concerns your own health: see Clinical",
            ],
        );
        assert!(!html.contains("<td>22q11.2_LCR_A-LCR_D</td>"));
    });
    // A carrier deletion allele stays a carrier line, with no Clinical block.
    d.put(INTERVALS, format!("{IV_COLS}CFTR_dele2_3\tCFTRdele2,3\tchr7\t117479000\t117481000\tcalled\t1\t2\tdeletion\t1.01\t.\n"));
    with_reports(&d, |txt, html| {
        let at = txt
            .find("    Deletion: CFTRdele2,3 (CFTR_dele2_3, chr7:117479001-117481000), 1 of 2 copies\n")
            .expect("the carrier line");
        assert!(at > txt.find(": What could I pass on to a child?").unwrap());
        assert!(!txt.contains("Recurrent copy-number regions"));
        assert!(!txt.contains("concerns your own health"));
        has(
            card(html, "SMN1/SMN2 Copy Number (Parascopy)"),
            &["<td>CFTR_dele2_3</td>"],
        );
        assert!(!html.contains("Recurrent copy-number regions"));
    });
    d.put(
        CYP21A2,
        "metric\tvalue\nstatus\tnot assessed\ncyp21a2_copies\t.\nreason\tpsv_low_depth\n",
    );
    d.put(INTERVALS, format!("{IV_COLS}{INTERVAL_UNCHANGED}"));
    with_reports(&d, |txt, _| {
        has(
            txt,
            &[
                "  CYP21A2 (RCCX module, from depth and six PSV sites): not assessed (psv_low_depth)\n",
                "from depth): 1 rows (1 called); no region-wide copy-number change detected at the screened targets of the 1 called rows (pooled depth: a change that covers only part of a region, such as a terminal 1p36 deletion of 2 to 2.5 Mb, can be missed)\n",
            ],
        )
    });
    d.put(INTERVALS, format!("{IV_COLS}CFTR_dele2_3\tCFTRdele2,3\tchr7\t117479000\t117481000\tnot assessed\t.\t2\t.\t.\tcheck_failed\n\
        AZFc\tAZFc\tchrY\t24000000\t26000000\tnot assessed\t.\t1\t.\t.\tcheck_failed\n"));
    with_reports(&d, |txt, html| {
        has(
            txt,
            &["from depth): 2 rows (2 not assessed); none called\n"],
        );
        has(
            card(html, "SMN1/SMN2 Copy Number (Parascopy)"),
            &["2 rows (2 not assessed); none called"],
        );
        assert!(!txt.contains("no deletion or duplication"));
        assert!(
            !txt.contains("no region-wide"),
            "no called row, no negative"
        );
    });
    // A row of ClinGen's curated regions carries its score in the change's
    // direction: a 15q11.2 BP1-BP2 gain is one ClinGen scores as unlikely to
    // matter, unlike a 22q11.2 A-D loss.
    d.put(INTERVALS, format!("{IV_COLS}15q11.2_BP1-BP2	15q11.2 recurrent region (BP1-BP2) (includes NIPA1)	chr15	22782170	23040134	called	3	2	duplication	2.96	.
\
        22q11.2_DGS_proximal_A-D	22q11.2 recurrent (DGS) region (proximal, A-D) (includes TBX1)	chr22	18924718	21111383	called	1	2	deletion	1.03	.
"));
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "chr15:22782171-23040134), 3 of 2 copies; ClinGen ISCA-37448: triplosensitivity score 40, dosage sensitivity unlikely (evaluated 2021-04-12)\n",
                "chr22:18924719-21111383), 1 of 2 copies; ClinGen ISCA-37446: haploinsufficiency score 3, sufficient evidence (evaluated 2025-07-19)\n",
                "ClinGen's scores (its region curation list of 2026-12-07) are for its curated regions. Read depth gives a copy estimate over the catalog's interval, not the breakpoints",
            ],
        );
        has(
            card(html, "Recurrent copy-number regions (step 35, from depth)"),
            &[
                "<td>duplication; ClinGen ISCA-37448: triplosensitivity score 40, dosage sensitivity unlikely (evaluated 2021-04-12)</td>",
                "Read depth gives a copy estimate over the catalog&#x27;s interval, not the breakpoints",
            ],
        );
    });
    // Half the DAZ copies is the partial AZFc pattern, not a complete
    // AZFc deletion; none is the complete one.
    d.put(INTERVALS, format!("{IV_COLS}AZFc_DAZ\tAZFc (DAZ1 to DAZ4 added up, gr/gr and b2/b3 leave two)\tchrY\t23129353\t24907040\tcalled\t2\t4\tdeletion\t2.04\t.\n"));
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "chrY:23129354-24907040), 2 of 4 copies; a reduced DAZ count: possibly a partial AZFc deletion (gr/gr or b2/b3), which read depth cannot tell apart; such a partial deletion is a modest risk factor whose effect differs between populations and Y lineages, not a cause of infertility by itself",
            ],
        );
        assert!(!txt.contains("complete AZFc deletion"), "{txt}");
        has(
            card(html, "Recurrent copy-number regions (step 35, from depth)"),
            &[
                "<td>deletion; a reduced DAZ count: possibly a partial AZFc deletion (gr/gr or b2/b3)",
            ],
        );
    });
    d.put(INTERVALS, format!("{IV_COLS}AZFc_DAZ\tAZFc (DAZ1 to DAZ4 added up, gr/gr and b2/b3 leave two)\tchrY\t23129353\t24907040\tcalled\t0\t4\tdeletion\t0.03\t.\n"));
    with_reports(&d, |txt, _| {
        has(
            txt,
            &[
                "), 0 of 4 copies; no DAZ copy: the pattern of a complete AZFc deletion, a known cause of azoospermia or severe oligozoospermia; read depth does not give the breakpoints; unconfirmed\n",
            ],
        );
    });
}

#[test]
fn combined_alleles_are_reported_beside_their_clinvar_stars() {
    let d = Sample::new("report-combined-alleles", "S");
    d.put(CLINVAR, combined_hits("0/1"));
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                &format!(
                    "(part of a combined allele: chr22:30000038 GCCAT>CATGGG{COMBINED_UNPHASED})"
                ),
                &format!(
                    "(combined allele of chr22:30000037 AGC>A + chr22:30000042 T>TGGG{COMBINED_UNPHASED})"
                ),
                "unphased: may be one allele with chr22:30000305 C>T (check ClinVar for a combined record), or on the other copy of the gene (both copies hit); phasing from reads or parents settles it",
            ],
        );
        has(
            html,
            &[
                "<th>Stars</th><th>Combined allele</th>",
                &format!(
                    "<td>part of a combined allele: chr22:30000038 GCCAT&gt;CATGGG{COMBINED_UNPHASED}</td>"
                ),
            ],
        );
        let snv = html
            .lines()
            .find(|line| {
                line.trim_start().starts_with("<tr><td>chr22") && line.contains("<td>30000210</td>")
            })
            .unwrap();
        assert_eq!(snv.split("</td><td>").nth(9), Some(""), "{snv}");
        has(
            snv,
            &[
                "No genotype quality or read depth. Confirm with clinical testing",
                "<a class=\"locus\" href=\"http://127.0.0.1:8765/#chr22:30000210\"",
            ],
        );
    });
}

#[test]
fn hla_reports_show_each_alleles_quality_without_unrun_opt_ins() {
    let d = Sample::new("report-hla-allele-quality", "S");
    put_hla_allele_quality(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "A*01:01:01 (quality 60); T1K reports one allele: homozygous or a missing second copy, not passed to PharmCAT\n",
                "B*57:01:01 (quality 0) / B*08:01:01 (quality 40); low confidence",
                "C*07:02:01 (quality 30); low confidence (T1K quality 0 or below)\n",
            ],
        );
        assert_eq!(
            txt.matches("low confidence (T1K quality 0 or below), not passed to PharmCAT")
                .count(),
            1
        );
        has(
            html,
            &[
                "B*57:01:01 (quality 0)",
                "HLA typing from short-read WGS is approximate",
            ],
        );
        assert_eq!(html.matches("not passed to PharmCAT</span>").count(), 2);
        for report in [txt, html] {
            assert!(!report.contains("OptiType"));
            assert!(!report.contains("KIR"));
        }
    });
}

#[test]
fn roh_and_telomere_reports_explain_masking_and_the_read_floor() {
    let d = Sample::new("report-roh-and-telomere", "S");
    put_masked_roh(&d);
    put_telomere(&d, 40);
    let warning = "too few telomeric reads for a stable estimate";
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Left out in centromere and heterochromatin bands: 46.5 Mb",
                "No population allele frequencies were used",
                "Segments on chrX/chrY, not counted: 1",
                "Intratelomeric reads: 40",
                warning,
            ],
        );
        has(html, &["No population allele", "too few telomeric reads"]);
    });
    put_telomere(&d, 4000);
    with_reports(&d, |txt, html| {
        has(txt, &["Intratelomeric reads: 4,000"]);
        for report in [txt, html] {
            assert!(!report.contains("too few telomeric reads"));
        }
    });
}

/// No read in TelomereHunter's GC normalization bins: the content is
/// undefined, so neither report may print it as 0 per million.
#[test]
fn telomere_report_says_not_assessed_without_gc_normalization_reads() {
    let d = Sample::new("report-telomere-zero-gc", "S");
    put_telomere(&d, 4000);
    let tsv = fs::read_to_string(d.path(TELOMERE)).unwrap();
    d.put(TELOMERE, tsv.replace("\t150000000\t1.5\n", "\t0\t0\n"));
    let why =
        "not assessed (no reads in the 48-52% GC normalization bins, so the ratio is undefined)";
    with_reports(&d, |txt, html| {
        has(txt, &[&format!("Telomere content: {why}")]);
        has(html, &[why]);
        for report in [txt, html] {
            assert!(!report.contains("0 intratelomeric reads per million"));
        }
    });
}

#[test]
fn roh_af_panel_report_and_chart_name_the_frequency_source() {
    let d = Sample::new("report-roh-panel-af", "S");
    put_masked_roh(&d);
    let roh = fs::read_to_string(d.path(ROH)).unwrap();
    for (af, expected) in [
        (
            "global (panel roh_af_gnomad_v4.1.tsv.gz); no step 26 group at 0.8 or more",
            "Allele frequencies came from the global panel: no step 26 ancestry group reached 0.8.",
        ),
        (
            "global (panel roh_af_gnomad_v4.1.tsv.gz); no step 26 ancestry table",
            "Allele frequencies came from the global panel: there was no step 26 ancestry table \
             (no ancestry was run, or PRS failed).",
        ),
        // A global header with no reason, as before the reason was written.
        (
            "global (panel roh_af_gnomad_v4.1.tsv.gz)",
            "Allele frequencies came from the global panel.",
        ),
        (
            "nfe (panel roh_af_gnomad_v4.1.tsv.gz); step 26 gives EUR 0.9",
            "Allele frequencies came from the panel's nfe group.",
        ),
    ] {
        d.put(ROH, format!("# AF used: {af}\n{roh}"));
        let summary = d.collect();
        render_value(&d, &summary, |txt, html| {
            has(txt, &[expected]);
            has(html, &[&expected.replace('\'', "&#x27;")]);
            assert!(!txt.contains("No population allele frequencies were used"));
        });
        let json = dumps(&summary, &Dump::default()).unwrap();
        let summary = Summary::parse(&json).unwrap();
        let charts = og_render::charts::build(&summary).unwrap();
        let genome = charts.iter().find(|chart| chart.id == "genome").unwrap();
        assert!(genome.caveat.contains(expected));
        assert!(
            !genome
                .caveat
                .contains("No population allele frequencies were used")
        );
        assert_eq!(
            summary.section("roh").get("af_used").unwrap(),
            Some(&Value::Str(af.into()))
        );
    }
}

#[test]
fn roh_af_flat_report_is_byte_identical_to_the_legacy_report() {
    let d = Sample::new("report-roh-flat-af", "S");
    put_masked_roh(&d);
    let mut legacy = d.collect();
    let roh = fs::read_to_string(d.path(ROH)).unwrap();
    let af = "0.4 at every site (--AF-dflt 0.4)";
    d.put(ROH, format!("# AF used: {af}\n{roh}"));
    let mut flat = d.collect();
    for result in [&mut legacy, &mut flat] {
        object(result).insert(
            "generated_utc".into(),
            Value::Str("2026-01-01 00:00 UTC".into()),
        );
    }
    let json = dumps(&flat, &Dump::default()).unwrap();
    let summary = Summary::parse(&json).unwrap();
    assert_eq!(
        summary.section("roh").get("af_used").unwrap(),
        Some(&Value::Str(af.into()))
    );
    render_value(&d, &legacy, |legacy_txt, legacy_html| {
        render_value(&d, &flat, |txt, html| {
            assert_eq!((txt, html), (legacy_txt, legacy_html))
        });
    });
}

#[test]
fn roh_reports_distinguish_an_upd_hint_from_a_relationship_band() {
    let d = Sample::new("report-roh-upd", "S");
    put_roh_with_sites(&d, UPD_RUNS);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &["chr15 carries 81.5 Mb", "15q11-q13 (SNRPN, UBE3A)"],
            );
            assert!(!report.contains("Prader-Willi"));
            assert!(!report.contains("Angelman"));
        }
    });
    put_roh_with_sites(&d, UPD_DISTAL);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "15q11-q13 (SNRPN, UBE3A)",
                    "F_ROH is the share of the autosomes",
                ],
            );
            for absent in ["The band is the row", "Prader-Willi", "Angelman"] {
                assert!(!report.contains(absent));
            }
        }
    });
    put_roh_with_sites(&d, UPD_OVER_HALF);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &["chr2 carries 25.1 Mb, more than 50% of the length"],
            );
            assert!(!report.contains("Mb, 50%"));
        }
    });
    put_roh_spread(&d);
    let f_roh = format!("F_ROH: {:.4}", 12.0 * SPREAD_LENGTH as f64 / ROH_DENOM);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    &f_roh,
                    "first cousins once removed (F 1/32)",
                    "The band is the row",
                ],
            );
            assert!(!report.contains("may come from one parent"));
        }
    });
}

#[test]
fn roh_reports_without_an_upd_hint_state_what_the_check_does_not_assess() {
    let d = Sample::new("report-roh-upd-scope", "S");
    put_roh_spread(&d);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("may come from one parent"));
            assert!(!report.contains("It does not assess shorter or terminal runs"));
            has(
                report,
                &[
                    "add up to at least 20 Mb and to over half the length of all such runs",
                    "A run at the end of a chromosome counts like any other.",
                ],
            );
        }
    });
}

#[test]
fn annotsv_reports_list_rule_downgrades_separately() {
    let d = Sample::new("report-annotsv-rules", "S");
    put_annotsv_checked(&d, false);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "step 22's consensus did not run",
                "support: not known (no step 22 consensus)",
            ],
        );
        for report in [txt, html] {
            assert!(!report.contains("Set aside by step 05's rules"));
        }
    });
    put_annotsv_checked(&d, true);
    with_reports(&d, |txt, html| {
        let note = og_render::notes::ANNOTSV_NOTE;
        assert!(note.contains("Step 05's rules"));
        has(txt, &[note]);
        has(
            html,
            &[
                "<h3>Set aside by step 05's rules (not reclassified)</h3>",
                "<td>DEL 20:20000000-20450000</td><td>4</td><td>not called</td><td>G9</td><td>ig_tr_locus</td>",
                "inside the IGFIX locus",
            ],
        );
    });
    fs::remove_file(d.path(ANNOTSV_CHECKED)).unwrap();
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("Class 4 and 5 (AnnotSV)"));
        }
    });
}

fn object(value: &mut Value) -> &mut indexmap::IndexMap<String, Value> {
    let Value::Object(fields) = value else {
        panic!("expected a summary object")
    };
    fields
}

#[test]
fn construct_hits_past_the_first_fifty_still_get_a_report_line() {
    let d = Sample::new("report-construct-past-limit", "S");
    put_construct(&d);
    let mut summary = d.collect();
    let sections = object(object(&mut summary).get_mut("sections").unwrap());
    let clinvar = object(sections.get_mut("clinvar").unwrap());
    let data = object(clinvar.get_mut("data").unwrap());
    let Value::Array(hits) = data.get_mut("hits").unwrap() else {
        panic!("missing ClinVar hits")
    };
    let cftr = hits.iter().find(|hit| matches!(hit, Value::Object(fields) if fields["gene"] == Value::Str("CFTR".into()))).unwrap().clone();
    let app = hits.iter().find(|hit| matches!(hit, Value::Object(fields) if fields["gene"] == Value::Str("APP".into()))).unwrap().clone();
    *hits = (100..160)
        .map(|pos| {
            let mut hit = cftr.clone();
            object(&mut hit).insert("pos".into(), Value::Int(pos));
            hit
        })
        .chain([app])
        .collect();
    render_value(&d, &summary, |txt, html| {
        let past = "APP chr21:25897626 TC>GA het: known lab-construct site (APP Swedish K670N/M671L): clear at the exon-edge clipping test, which does not rule out construct DNA (0 of 12 alt reads and 0 of 10 ref reads clipped at an exon edge)";
        has(
            txt,
            &[
                "Hits at a known lab-construct site past the first 50:",
                past,
            ],
        );
        has(
            html,
            &[&og_render::escape::e(&format!("past the first 50: {past}"))],
        );
    });
}

#[test]
fn repeat_count_with_no_confidence_interval_does_not_size_an_in_repeat_call() {
    let locus =
        loads(r#"{"repeat_count":"20/300","allele_sizing":"sized/in_repeat","ci":"."}"#).unwrap();
    assert_eq!(
        og_render::sections::str::count(&locus).unwrap(),
        "20/not sized"
    );
}

#[test]
fn prs_effect_is_withheld_when_a_score_does_not_apply_to_the_declared_sex() {
    use og_render::sections::prs::effect;
    let mut score = loads(r#"{"effect":"HR 1.53 (EUR, PPM000591)","evaluated_in":["EUR"],"percentile":"81.2","group":"EUR","sex_check":"not applicable to the declared sex"}"#).unwrap();
    assert!(effect(&score).unwrap().0.is_empty());
    let fields = object(&mut score);
    fields.insert("sex_check".into(), Value::Str(String::new()));
    assert_eq!(effect(&score).unwrap().0, PRS_EUR_EFFECT);
}

#[test]
fn both_reports_name_cnvpytor_filters_and_counts() {
    let d = Sample::new("report-cnvpytor", "S");
    put_cnv_calls(&d);
    render_value(&d, &d.collect_with_sex(Some("female")), |txt, html| {
        has(
            txt,
            &[
                "Significant (e-val < 0.01): 5",
                "Significant after filters: 1 (left out: 1 q0 0.5 or more",
                "on chrY of a declared female",
            ],
        );
        has(html, &["CNVpytor significant after filters"]);
    });
    with_reports(&d, |txt, _| {
        has(txt, &["no declared sex, so chrY calls are kept"])
    });
}

#[test]
fn both_reports_name_only_plausible_karyotypes() {
    let d = Sample::new("report-karyotypes", "S");
    for (x, y, name) in KARYOTYPES {
        put_karyotype(&d, x, y);
        with_reports(&d, |txt, html| {
            if let Some(name) = name {
                has(
                    txt,
                    &[
                        &format!(
                            "Sex chromosomes: read depth consistent with {name}, not a confirmed karyotype (indexcov"
                        ),
                        &format!(
                            "Sex chromosomes: read depth consistent with {name}, not a confirmed karyotype (somalier"
                        ),
                    ],
                );
            }
            for report in [txt, html] {
                if let Some(name) = name {
                    has(report, &["Sex chromosomes", name]);
                } else {
                    assert!(!report.contains("Sex chromosomes"), "{x}, {y}");
                }
            }
        });
    }
}

/// One X by somalier's depth but chrY read at 3 of its sites: nothing is
/// named, and both reports say why, with the measured ratios.
#[test]
fn both_reports_name_no_karyotype_from_sparse_chry_and_say_why() {
    let d = Sample::new("report-karyotype-sparse-y", "S");
    put_somalier_ratios_y(&d, "35", "3", 0.50, 0.08);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("45,X"), "{report}");
            has(
                report,
                &[
                    "no pattern named from somalier",
                    "3 of its chrY sites had reads (7 or more each), and 11 are needed",
                ],
            );
        }
        has(txt, &["(chrX 0.50, chrY 0.08; one copy reads 0.5)"]);
    });
}

#[test]
fn construct_site_notes_show_read_counts_when_measured() {
    use og_render::sections::{cdna::cdna_text, clinvar::D};
    let mut hit = loads(r#"{"cdna":{"check":"not_checked","note":"fewer than 2 reads carry the alt allele","construct":"LRRK2 G2019S","alt_reads":1,"alt_clipped":0,"ref_reads":6,"ref_clipped":0}}"#).unwrap();
    assert!(
        cdna_text(&D::new(&hit, "hit"))
            .unwrap()
            .ends_with("(0 of 1 alt reads and 0 of 6 ref reads clipped at an exon edge)")
    );
    let mut no_bam = hit.clone();
    let cdna = object(object(&mut no_bam).get_mut("cdna").unwrap());
    cdna.insert("note".into(), Value::Str("no BAM".into()));
    cdna.insert("alt_reads".into(), Value::Null);
    assert_eq!(
        cdna_text(&D::new(&no_bam, "hit")).unwrap(),
        "known lab-construct site (LRRK2 G2019S): not checked: no BAM"
    );
    let cdna = object(object(&mut hit).get_mut("cdna").unwrap());
    cdna.insert("construct".into(), Value::Str(String::new()));
    assert_eq!(
        cdna_text(&D::new(&hit, "hit")).unwrap(),
        "not checked: fewer than 2 reads carry the alt allele"
    );
}

fn put_prs_without_evaluations(d: &Sample) {
    d.put(
        PRS,
        "Condition\tPGS_ID\tScore_SUM\tVariants_Matched\tVariants_Total\tMatched_Pct\tPercentile\tAncestry_Group\tChrX\tAmbiguous\tApplies_To\tSex_Check\tInput\nCoronary artery disease\tPGS000018\t0.5\t1\t2\t50\t81.2\tEUR\t0\t0\tall\tapplies\tgvcf\n",
    );
}

const ANNOTSV_CHECKED: &str = "annotsv/S_sv_class4_5_checked.tsv";

#[test]
fn annotsv_note_does_not_dismiss_a_single_caller_call() {
    // Recurrent CNVs between segmental duplications are often called by the
    // depth caller alone, so one caller is no reason to call a class 4 or 5
    // SV unlikely to be pathogenic.
    let d = Sample::new("report-annotsv-single-caller", "S");
    put_annotsv_checked(&d, false);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &["so a single-caller class 4 or 5 call still needs a clinical test"],
        );
        has(
            html,
            &["so a single-caller class 4 or 5 call still needs a clinical test"],
        );
        for report in [txt, html] {
            assert!(!report.contains("made by one caller"));
        }
    });
}

fn put_annotsv_checked(d: &Sample, moved: bool) {
    // The checked table uses the columns written by og sv postfilter.
    let header = "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tExon_edge_detail\tPopulation_AF\tPopulation_source\tCommon\tAnnotSV_class\tRule\tRule_detail\n";
    let last = if moved {
        "SV3\t20\t20000000\t20450000\tDEL\t3\tmanta\tG9\tno\t\t\t\tno\t4\tig_tr_locus\tinside the IGFIX locus\n"
    } else {
        "SV3\t20\t20000000\t20450000\tDEL\t4\tmanta\tG9\tno\t\t\t\tno\t4\t\t\n"
    };
    d.put(ANNOTSV_CHECKED, format!("{header}SV1\t20\t1000200\t1009800\tDEL\t4\tmanta\tFIXG1\tyes\texon edges\t0.05\tgnomAD-SV_v4.1_DEL_fixture\tyes\t4\t\t\n\
        SV2\t20\t10100999\t10102999\tDEL\t5\tmanta\tG1;G2;G3;G4;G5\tno\t\t\t\tno\t5\t\t\n{last}"));
}

#[test]
fn acmg_secondary_findings_are_visible_in_both_reports() {
    let d = Sample::new("report-acmg-secondary-findings", "S");
    put_acmg_secondary_findings(&d);
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "1 ClinVar P/LP, 1 rare HIGH-impact predictions for review",
                "    BRCA2",
                "    TTN",
            ],
        );
        let html = card(html, "Secondary-Findings Genes (ACMG SF v3.3)");
        has(html, &["<td>TTN</td>"]);
        assert!(!html.contains("<td>GENEX</td>"));
    });
}

#[test]
fn blood_group_rows_use_the_same_schema_as_the_reports() {
    let d = Sample::new("report-blood-groups", "S");
    put_blood_groups(&d);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &["ABO", "A1/O.01", "RhD", "RHD deleted/RHD deleted", "Kell"],
            );
        }
    });
}

#[test]
fn corrupt_vcf_leaves_clinvar_readable_in_both_reports() {
    let d = Sample::new("report-corrupt-vcf", "S");
    put_bash(&d);
    let name = "vcf/S.vcf.gz";
    for (_, bytes) in damaged_vcfs(&d, name) {
        d.put(name, bytes);
        with_reports(&d, |txt, html| {
            has(txt, &["Pathogenic/Likely Pathogenic hits: 3"]);
            has(html, &["badge-yellow\">3</span>"]);
            has(card(html, "Variant Calling"), &["badge-gray\">Unreadable<"]);
        });
    }
}

#[test]
fn both_reports_name_each_academic_score_left_out() {
    let sample = Sample::new("report-prs-academic", "S");
    put_prs_evaluation(&sample, "EUR", PRS_EUR_EFFECT);
    with_reports(&sample, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "Type 2 diabetes (T2D) (PGS000014) skipped: academic-only licence",
                    "Atrial fibrillation (PGS000016) skipped: academic-only licence",
                    "Inflammatory bowel disease (PGS000017) skipped: academic-only licence",
                    "Body mass index (BMI) (PGS000027) skipped: academic-only licence",
                    "(setup.sh --prs-academic, then PRS_ACADEMIC=true, or --pgs_academic true in Nextflow, to include)",
                ],
            );
        }
    });
}

#[test]
fn rendering_an_opted_out_report_requires_a_filtered_summary_and_marks_the_output() {
    let d = Sample::new("report-filtered", "S");
    put_acmg_secondary_findings(&d);
    put_cpic_verified(
        &d,
        "Gene\tDiplotype\tPhenotype\tStatus\nRYR1\tfixture\tMalignant Hyperthermia Susceptibility\tnon-normal\n",
        None,
    );
    let summary_path = d.path("summary.json").display().to_string();
    let report_path = d.path("S_report.html").display().to_string();
    let write_summary = || {
        let value = d.collect();
        d.put("summary.json", dumps(&value, &Dump::default()).unwrap());
    };
    let args = [
        "--summary".into(),
        summary_path,
        "--sample-dir".into(),
        d.path("").display().to_string(),
        "-o".into(),
        report_path,
    ];
    write_summary();
    d.put(".owngenome-secondary-findings", "false\n");
    let mut err = Vec::new();
    // The sample opted out after the summary was collected: collect again.
    assert_eq!(
        og_render::render::cli(&args, &mut std::io::sink(), &mut err),
        3
    );
    assert!(String::from_utf8(err).unwrap().contains(
        "was collected with secondary findings shown, but the sample now withholds them"
    ));
    assert!(!d.path("S_report.html").exists());
    write_summary();

    let mut err = Vec::new();
    assert_eq!(
        og_render::render::cli(&args, &mut std::io::sink(), &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    let report = std::fs::read_to_string(d.path("S_report.html")).unwrap();
    assert!(report.contains(og_summary::secondary_findings::REPORT_MARKER));
    assert!(report.contains("Malignant Hyperthermia Susceptibility"));
    for hidden in [
        "Secondary-Findings Genes (ACMG SF v3.3)",
        "<td>TTN</td>",
        "<td>MYH7</td>",
    ] {
        assert!(!report.contains(hidden), "{hidden}");
    }
}

#[test]
fn the_fcgr3_total_does_not_claim_the_fcgr3b_association() {
    let d = Sample::new("report-fcgr3", "S");
    d.put(
        "paralogs/S_fcgr3_copy_number.tsv",
        format!("{SMN_HEADER}chr1\t161540266\t161555737\tFCGR3A\tPASS\t3\t40\t.\t.\t.\t*\n"),
    );
    with_reports(&d, |txt, _| {
        let line = txt
            .lines()
            .find(|l| l.contains("FCGR3A, FCGR3B (agCN)"))
            .unwrap_or_else(|| panic!("no FCGR3 line:\n{txt}"));
        assert!(
            line.contains("both genes vary in copy number, and this total cannot say which one gained or lost a copy"),
            "{line}"
        );
        assert!(line.contains("which this total cannot show"), "{line}");
        assert!(
            !line.contains("FCGR3B copy number varies, and low FCGR3B"),
            "{line}"
        );
    });
}

/// Collect with the marker set to `collected_under`, change the folder with
/// `then`, and render the saved summary for its sample folder.
fn render_saved_after(collected_under: &str, then: impl FnOnce(&Sample)) -> (u8, String) {
    let d = Sample::new("report-setting-differs", "S");
    put_acmg_secondary_findings(&d);
    d.put(
        ".owngenome-secondary-findings",
        format!("{collected_under}\n"),
    );
    let value = d.collect();
    d.put("summary.json", dumps(&value, &Dump::default()).unwrap());
    then(&d);
    let args: Vec<String> = vec![
        "--summary".into(),
        d.path("summary.json").display().to_string(),
        "--sample-dir".into(),
        d.path("").display().to_string(),
        "-o".into(),
        d.path("S_report.txt").display().to_string(),
    ];
    let mut err = Vec::new();
    let rc = og_render::render::cli(&args, &mut std::io::sink(), &mut err);
    (rc, String::from_utf8(err).unwrap())
}

fn assert_withheld_now_shown((rc, err): (u8, String)) {
    assert_eq!(rc, 3, "{err}");
    assert!(
        err.contains(
            "was collected with secondary findings withheld, but the sample now shows them"
        ),
        "{err}"
    );
}

const SF_MARKER: &str = ".owngenome-secondary-findings";

#[test]
fn a_filtered_summary_still_matches_an_unchanged_opt_out() {
    let (rc, err) = render_saved_after("false", |_| {});
    assert_eq!(rc, 0, "{err}");
}

#[test]
fn a_filtered_summary_is_refused_once_the_marker_is_removed() {
    assert_withheld_now_shown(render_saved_after("false", |d| {
        fs::remove_file(d.path(SF_MARKER)).unwrap();
    }));
}

#[test]
fn a_filtered_summary_is_refused_once_the_marker_says_true() {
    assert_withheld_now_shown(render_saved_after("false", |d| {
        d.put(SF_MARKER, "true\n");
    }));
}

#[test]
fn a_filtered_summary_is_refused_when_the_marker_links_to_a_path_missing_here() {
    // An absolute host path, which the report container does not have.
    assert_withheld_now_shown(render_saved_after("false", |d| {
        fs::remove_file(d.path(SF_MARKER)).unwrap();
        std::os::unix::fs::symlink("/og-test-host-only/secondary-findings", d.path(SF_MARKER))
            .unwrap();
    }));
}

#[test]
fn a_filtered_summary_is_refused_when_an_escaped_outdir_only_looks_like_the_opt_out() {
    assert_withheld_now_shown(render_saved_after("false", |d| {
        fs::remove_file(d.path(SF_MARKER)).unwrap();
        d.put(
            "logs/run_status.tsv",
            "meta\tcommand\tcd /d && /x/scripts/run-all.sh S male --outdir /data/output\\ --cpsr_secondary_findings=false\n",
        );
    }));
}

#[test]
fn a_shown_summary_is_refused_once_the_sample_opts_out() {
    let (rc, err) = render_saved_after("true", |d| d.put(SF_MARKER, "false\n"));
    assert_eq!(rc, 3, "{err}");
    assert!(
        err.contains(
            "was collected with secondary findings shown, but the sample now withholds them"
        ),
        "{err}"
    );
}

/// The CPSR card names each P/LP row, so a gene the sample withholds must be
/// in no report and in no search index, also when the summary was saved
/// before the opt-out. A primary CPSR gene (BRCA1) stays in both.
#[test]
fn a_withheld_cpsr_gene_is_in_no_report_and_no_search_index_after_the_opt_out() {
    let d = Sample::new("report-cpsr-opt-out", "S");
    d.gzip(
        "cpsr/S.cpsr.grch38.classification.tsv.gz",
        "SYMBOL\tCLASSIFICATION\tVAR_ID\tGENOTYPE\tCPG_MOI\n\
         MYH7\tPathogenic\t14_23400000_G_A\thet\tAD\n\
         BRCA1\tPathogenic\t17_43045700_A_C\thet\tAD\n",
    );
    let index = |value: &Value| {
        let dir = d.path("").display().to_string();
        og_render::index::build(value, Some(&dir), &[], &mut std::io::sink()).unwrap()
    };
    let save = || {
        let value = d.collect();
        d.put("summary.json", dumps(&value, &Dump::default()).unwrap());
        value
    };
    let render = || {
        let report = d.path("S_report.txt");
        let _ = fs::remove_file(&report);
        let args = [
            "--summary".into(),
            d.path("summary.json").display().to_string(),
            "--sample-dir".into(),
            d.path("").display().to_string(),
            "-o".into(),
            report.display().to_string(),
        ];
        let mut err = Vec::new();
        let rc = og_render::render::cli(&args, &mut std::io::sink(), &mut err);
        let err = String::from_utf8(err).unwrap();
        (rc, err, fs::read_to_string(report).ok())
    };

    d.put(SF_MARKER, "true\n");
    let shown = save();
    let (rc, err, report) = render();
    assert_eq!(rc, 0, "{err}");
    has(
        &report.unwrap(),
        &["MYH7 14:23400000 G>A (het;", "BRCA1 17:43045700 A>C (het;"],
    );
    let terms = |index: &Value| match index {
        Value::Object(parts) => dumps(&parts["terms"], &Dump::default()).unwrap(),
        _ => panic!("{index:?}"),
    };
    assert!(terms(&index(&shown)).contains("MYH7"));

    // The saved summary still holds the row: no report, and no name on stderr.
    d.put(SF_MARKER, "false\n");
    let (rc, err, report) = render();
    assert_eq!((rc, report), (3, None), "{err}");
    assert!(!err.contains("MYH7"), "{err}");
    let index_file = d.path("search_index.json");
    let args = [
        "build".into(),
        "--summary".into(),
        d.path("summary.json").display().to_string(),
        "--sample-dir".into(),
        d.path("").display().to_string(),
        "-o".into(),
        index_file.display().to_string(),
    ];
    let mut err = Vec::new();
    let rc = og_render::index::cli(&args, &mut std::io::sink(), &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_ne!(rc, 0);
    assert!(err.contains("Generate a filtered summary first."), "{err}");
    assert!(!err.contains("MYH7") && !index_file.exists(), "{err}");

    let withheld = save();
    let (rc, err, report) = render();
    assert_eq!(rc, 0, "{err}");
    let report = report.unwrap();
    has(
        &report,
        &[
            "Final P/LP rows (gene, variant, genotype, inheritance): 1",
            "BRCA1 17:43045700 A>C (het;",
        ],
    );
    assert!(!report.contains("MYH7"), "{report}");
    let index = index(&withheld);
    let terms = terms(&index);
    assert!(
        terms.contains("BRCA1") && !terms.contains("MYH7"),
        "{terms}"
    );
    // The gene's own answer is the fixed one of every closed gene.
    assert_eq!(
        og_render::index::query(&index, "MYH7").why,
        [og_lookup::why::CLOSED]
    );
}

/// Collect with the marker set to `collected_under`, save the summary at
/// `rel` under the sample folder, change the folder with `then`, and render
/// that summary with the flags `flags` gives for the sample folder.
fn render_at(
    collected_under: &str,
    rel: &str,
    then: impl FnOnce(&Sample),
    flags: impl FnOnce(&Sample) -> Vec<String>,
) -> (u8, String) {
    let d = Sample::new("report-setting-flags", "S");
    put_acmg_secondary_findings(&d);
    d.put(SF_MARKER, format!("{collected_under}\n"));
    let value = d.collect();
    d.put(rel, dumps(&value, &Dump::default()).unwrap());
    then(&d);
    let mut args: Vec<String> = vec!["--summary".into(), d.path(rel).display().to_string()];
    args.extend(flags(&d));
    args.extend(["-o".into(), d.path("S_report.txt").display().to_string()]);
    let mut err = Vec::new();
    let rc = og_render::render::cli(&args, &mut std::io::sink(), &mut err);
    (rc, String::from_utf8(err).unwrap())
}

fn neither(_: &Sample) -> Vec<String> {
    Vec::new()
}

fn sample_dir(d: &Sample) -> Vec<String> {
    vec!["--sample-dir".into(), d.path("").display().to_string()]
}

fn detached(_: &Sample) -> Vec<String> {
    vec!["--detached".into()]
}

fn assert_needs_a_flag((rc, err): (u8, String)) {
    assert_eq!(rc, 2, "{err}");
    assert!(
        err.contains(
            "og report render --summary needs one of: --sample-dir DIR (the summary belongs to the \
             sample in DIR; og checks it still matches that sample's secondary-findings setting) or \
             --detached (a saved export or fixture, rendered as it is with no sample check)"
        ),
        "{err}"
    );
}

#[test]
fn a_summary_with_neither_sample_dir_nor_detached_exits_2() {
    // An unchanged, valid summary in its own folder: og does not guess.
    assert_needs_a_flag(render_at("false", "summary.json", |_| {}, neither));
}

#[test]
fn a_summary_in_its_folder_after_the_marker_is_removed_needs_its_sample_dir() {
    let removed = |d: &Sample| fs::remove_file(d.path(SF_MARKER)).unwrap();
    assert_needs_a_flag(render_at("false", "summary.json", removed, neither));
    assert_withheld_now_shown(render_at("false", "summary.json", removed, sample_dir));
}

#[test]
fn a_staged_summary_is_checked_against_its_sample_dir_not_its_staging_folder() {
    // SAMPLE/logs/.report.*/summary.json, collected shown, then an opt-out.
    let staged = "logs/.report.abc12345/summary.json";
    let opt_out = |d: &Sample| d.put(SF_MARKER, "false\n");
    assert_needs_a_flag(render_at("true", staged, opt_out, neither));
    let (rc, err) = render_at("true", staged, opt_out, sample_dir);
    assert_eq!(rc, 3, "{err}");
    assert!(
        err.contains(
            "was collected with secondary findings shown, but the sample now withholds them"
        ),
        "{err}"
    );
}

#[test]
fn a_detached_export_in_a_folder_named_for_its_sample_renders_with_either_right_flag() {
    // S/summary.json holds no marker; the sample in the parent still opts out.
    let export = "S/summary.json";
    let (rc, err) = render_at("false", export, |_| {}, detached);
    assert_eq!(rc, 0, "{err}");
    let (rc, err) = render_at("false", export, |_| {}, sample_dir);
    assert_eq!(rc, 0, "{err}");
}

/// Collect shown, opt out, and render with a `--sample-dir` that is not the
/// sample's folder: exit 2, and no report.
fn assert_bad_sample_dir_refused(flags: fn(&Sample) -> Vec<String>) {
    let d = Sample::new("report-bad-sample-dir", "S");
    put_acmg_secondary_findings(&d);
    let value = d.collect();
    d.put("summary.json", dumps(&value, &Dump::default()).unwrap());
    d.put(SF_MARKER, "false\n");
    let mut args: Vec<String> = vec![
        "--summary".into(),
        d.path("summary.json").display().to_string(),
    ];
    args.extend(flags(&d));
    args.extend(["-o".into(), d.path("S_report.txt").display().to_string()]);
    let mut err = Vec::new();
    let rc = og_render::render::cli(&args, &mut std::io::sink(), &mut err);
    let err = String::from_utf8(err).unwrap();
    assert_eq!(rc, 2, "{err}");
    assert!(err.contains("is not a readable folder"), "{err}");
    assert!(!d.path("S_report.txt").exists(), "a report was written");
}

#[test]
fn a_mistyped_sample_dir_exits_2_and_writes_no_report() {
    assert_bad_sample_dir_refused(|d| {
        vec![
            "--sample-dir".into(),
            d.path("no-such-sample").display().to_string(),
        ]
    });
}

#[test]
fn an_empty_sample_dir_exits_2_and_writes_no_report() {
    assert_bad_sample_dir_refused(|_| vec!["--sample-dir=".into()]);
}

/// Step 23's summary table of the MANE fixture with every call check
/// replaced by `checks`; `None` leaves out the CALL_CHECK column.
fn clinical_checks(d: &Sample, checks: Option<[&str; 3]>) {
    let rows = [
        (
            "chr13\t200\tA\tAT\t0/1\tHIGH\tBRCA2",
            "frameshift_variant\t0.0001",
            "rare",
        ),
        (
            "chr14\t500\tCTTT\tC\t0/1\tHIGH\tDSP",
            "frameshift_variant\t.",
            "unknown",
        ),
        (
            "chr11\t400\tG\tA\t1/1\tHIGH\tMYBPC3",
            "stop_gained\t0.0001",
            "rare",
        ),
    ];
    let mut table =
        "CHROM\tPOS\tREF\tALT\tGT\tIMPACT\tGENE\tConsequence\tMAX_AF\tFREQ_TIER".to_owned();
    if checks.is_some() {
        table.push_str("\tCALL_CHECK");
    }
    table.push('\n');
    for (i, (site, csq, tier)) in rows.iter().enumerate() {
        table.push_str(&format!("{site}\t{csq}\t{tier}"));
        if let Some(c) = checks {
            table.push_str(&format!("\t{}", c[i]));
        }
        table.push('\n');
    }
    d.put("clinical/S_clinical_summary.tsv", &table);
}

#[test]
fn calls_that_could_not_be_checked_are_not_reported_as_zero_weak_calls() {
    let d = Sample::new("report-unverified-calls", "S");
    put_clinical_mane(&d, false);
    // An array or GT-only VCF: no call had a GQ, DP or AD to judge.
    clinical_checks(&d, Some(["unknown", "unknown", "unknown"]));
    with_reports(&d, |txt, html| {
        has(
            txt,
            &["Genotype quality not checked: no GQ, DP or AD, or a partial genotype"],
        );
        assert!(!txt.contains("Weak genotype calls"), "{txt}");
        has(
            html,
            &[
                "Genotype quality not checked",
                "no GQ, DP or AD, or a partial genotype",
            ],
        );
        assert!(!html.contains("Weak genotype calls"));
    });
    // Some calls checked, some not: both counts.
    clinical_checks(&d, Some(["weak", "unknown", "unknown"]));
    with_reports(&d, |txt, html| {
        has(
            txt,
            &[
                "Weak genotype calls (check the reads): 1",
                "Unverified genotype calls (no GQ, DP or AD, or a partial genotype): 2",
            ],
        );
        has(
            html,
            &[
                "Weak genotype calls",
                "Unverified genotype calls (no GQ, DP or AD, or a partial genotype)",
            ],
        );
        assert!(!txt.contains("Genotype quality not checked"));
    });
    // Every call checked: the weak count alone, as before.
    clinical_checks(&d, Some(["weak", "ok", "ok"]));
    with_reports(&d, |txt, html| {
        has(txt, &["Weak genotype calls (check the reads): 1"]);
        for report in [txt, html] {
            assert!(!report.contains("Unverified genotype calls"));
            assert!(!report.contains("Genotype quality not checked"));
        }
    });
    // A table from before the call check: neither line.
    clinical_checks(&d, None);
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            assert!(!report.contains("Weak genotype calls"));
            assert!(!report.contains("Unverified genotype calls"));
            assert!(!report.contains("Genotype quality not checked"));
        }
    });
}

/// The score list has no contrast, interval or outcome for some effects, so
/// the note says they are shown when available, and where the unit is.
#[test]
fn the_prs_effect_note_does_not_promise_its_context() {
    let note = og_render::sections::prs::EFFECT_TEXT;
    assert!(note.contains("Beside it, when available: "), "{note}");
    assert!(
        note.contains("PGS Catalog PPM page says which unit the ratio is in"),
        "{note}"
    );
}

/// Megabases are Mb; MB is megabytes. No report text spells a length MB.
#[test]
fn lengths_are_megabases_not_megabytes() {
    fn walk(dir: &std::path::Path, bad: &mut Vec<String>) {
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(&p, bad);
            } else if p.extension().is_some_and(|x| x == "rs") {
                let text = std::fs::read_to_string(&p).unwrap();
                for (i, line) in text.lines().enumerate() {
                    let megabytes = |w: &str| {
                        w.strip_suffix("MB")
                            .is_some_and(|n| n.chars().all(|c| c.is_ascii_digit()))
                    };
                    let mut words = line.split(|c: char| !c.is_ascii_alphanumeric() && c != '_');
                    if words.any(megabytes) {
                        bad.push(format!("{}:{}: {line}", p.display(), i + 1));
                    }
                }
            }
        }
    }
    let mut bad = Vec::new();
    walk(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src"),
        &mut bad,
    );
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

const COUPLE_HEADER_12: &str = "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model\n";

/// Step 39's row (og-couple's couple_report test writes this case) for two
/// FXN calls that are only unresolved: both of B's reports list it as
/// unresolved and count no gene where both carry a change.
#[test]
fn both_reports_list_unresolved_only_fxn_calls_without_counting_them_as_shared() {
    let d = Sample::new("report-couple-fxn-unresolved", "B");
    d.put(
        COUPLE,
        format!(
            "{COUPLE_HEADER_12}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review\tA\t\
             FXN 12 GAA (12–12, under the expanded range) / 60 GAA (50–78, interval crosses 66)\tB\t\
             FXN 12 GAA (12–12, under the expanded range) / 60 GAA (58–62, under the expanded range)\t\
             The FXN call of A and B is unresolved: no allele has the evidence to count as changed, so it is neither counted as a change nor ruled out; a clinical test resolves it.\t.\n"
        ),
    );
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "Genes where both carry a change: 0",
                    "genes with unresolved findings, not counted as a change: 1",
                    "Unresolved, not counted as a change: FXN (Condition-specific review): condition-specific review",
                    "so it is neither counted as a change nor ruled out",
                ],
            );
            assert!(!report.contains("Shared: FXN"), "{report}");
            assert!(!report.contains("not fully assessed"), "{report}");
        }
    });
}

/// Step 39's row for an unresolved FXN call in A beside a B with no FXN
/// estimate: both of B's reports give the gap with the unresolved row, so
/// its empty partner cell does not read as an assessed negative.
#[test]
fn both_reports_give_the_partner_gap_of_an_unresolved_fxn_row() {
    let d = Sample::new("report-couple-fxn-unresolved-gap", "B");
    let gap = "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09). This is not \
               evidence that B carries no FXN change; a change there could make this a shared gene.";
    d.put(
        COUPLE,
        format!(
            "{COUPLE_HEADER_12}FXN\t.\tACMG\tCondition-specific review\tunresolved\tcondition-specific review; the \
             other partner not fully assessed\tA\tFXN 12 GAA (12–12, under the expanded range) / 60 GAA (58–62, \
             under the expanded range)\tB\t.\tThe FXN call of A is unresolved: no allele has the evidence to count \
             as changed, so it is neither counted as a change nor ruled out; a clinical test resolves it. {gap}\t.\n"
        ),
    );
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "genes where only one partner carries a change: 0",
                    "genes with unresolved findings, not counted as a change: 1",
                    "Unresolved, not counted as a change: FXN (Condition-specific review): condition-specific \
                     review; the other partner not fully assessed",
                    gap,
                ],
            );
        }
    });
}

/// Step 39's row for a supported FXN expansion in A beside a B with no FXN
/// estimate: both of B's reports list it with the gap, not only as a count.
#[test]
fn both_reports_list_a_one_partner_fxn_row_whose_partner_was_not_called() {
    let d = Sample::new("report-couple-fxn-gap", "B");
    let gap = "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09). This is not \
               evidence that B carries no FXN change; a change there could make this a shared gene.";
    d.put(
        COUPLE,
        format!(
            "{COUPLE_HEADER_12}FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other \
             partner not fully assessed\tA\ta-expansion\tB\t.\tA has a finding for Friedreich ataxia. {gap}\t.\n\
             GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tx\t.\n"
        ),
    );
    with_reports(&d, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    // The table has no cDNA check columns, so each row is in doubt.
                    "genes where only one partner carries a change: 1 (1 of these rest on a change that was flagged or not checked); genes where one partner carries a \
                     change and the other was not fully assessed: 1 (1 of these rest on a change that was flagged or not checked)",
                    "One partner, the other not fully assessed: FXN (Friedreich ataxia): one partner with a \
                     finding; the other partner not fully assessed. This sample: .. A: a-expansion",
                    gap,
                ],
            );
            assert!(!report.contains("GJB2 (GJB2 disease)"), "{report}");
        }
    });
}

/// A saved summary of B's couple screen with a one-partner FXN row whose
/// other partner was not called, and a plain one-partner GJB2 row. Its
/// `one_partner` counts both rows, as reviewed head e4c31d20 wrote it with
/// the FXN row also under `one_partner_not_assessed`, and as a summary
/// collected now writes it: both reports count the FXN row once, apart, and
/// one gene with one partner only. A summary from before the list (main's)
/// shows its count as it is.
#[test]
fn a_saved_couple_summary_of_any_version_counts_one_partner_only_once() {
    let d = Sample::new("report-couple-saved", "B");
    d.put(
        COUPLE,
        format!(
            "{COUPLE_HEADER_12}FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other \
             partner not fully assessed\tA\ta-expansion\tB\t.\tA has a finding for Friedreich ataxia. FXN was not \
             fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09).\t.\n\
             GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tx\t.\n"
        ),
    );
    let mut saved = d.collect();
    let json = dumps(&saved, &Dump::default()).unwrap();
    assert!(json.contains(r#""one_partner": 2"#), "{json}");
    render_value(&d, &saved, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &[
                    "genes where only one partner carries a change: 1 (1 of these rest on a change that was flagged or not checked); genes where one partner carries a \
                     change and the other was not fully assessed: 1 (1 of these rest on a change that was flagged or not checked)",
                ],
            );
            assert!(
                !report.contains("only one partner carries a change: 2"),
                "{report}"
            );
        }
    });
    // Before the list existed: the same count, no list, shown as it is.
    let couple = object(
        object(object(&mut saved).get_mut("sections").unwrap())
            .get_mut("couple")
            .unwrap(),
    )
    .get_mut("data")
    .unwrap();
    object(couple).shift_remove("one_partner_not_assessed");
    render_value(&d, &saved, |txt, html| {
        for report in [txt, html] {
            has(
                report,
                &["genes where only one partner carries a change: 2"],
            );
            assert!(!report.contains("not fully assessed"), "{report}");
        }
    });
}
