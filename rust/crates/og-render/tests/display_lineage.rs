//! The PRS, Y-chromosome, ROH, mitochondrial and fine-grained ancestry display
//! fixes across the text report, HTML report and chart specs (i411-display-lineage).

use og_render::charts::{self, Tone};
use og_render::model::Summary;
use og_render::{html, text};

fn summary(sections: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{{sections}}}, "not_run": [], "not_assessed": []}}"#
    ))
    .expect("summary")
}

#[test]
fn prs_shows_withheld_percentile_and_academic_skipped_scores() {
    let s = summary(
        r#""prs": {"state": "ok", "source": "prs/TEST_prs_summary.tsv", "data": {
            "adjusted": false,
            "scores": [{
                "condition": "Type 2 diabetes", "pgs_id": "PGS000014",
                "score": "0.42", "matched": "100", "total": "100",
                "chrx": "", "ambiguous": "", "applies_to": "both", "sex_check": "",
                "percentile": "", "group": "", "evaluated_in": null, "effect": "",
                "percentile_note": "percentile withheld: the input lists variants only"
            }],
            "skipped": [
                {"pgs_id": "PGS000018", "condition": "Coronary artery disease", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"},
                {"pgs_id": "PGS000039", "condition": "Stroke", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"},
                {"pgs_id": "PGS000729", "condition": "Type 2 diabetes (multi-ancestry)", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"},
                {"pgs_id": "PGS002280", "condition": "Alzheimer's disease", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"}
            ]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("Percentile withheld: the input lists variants only"),
            "{out}"
        );
        assert!(
            !out.contains("no ancestry reference panel was installed"),
            "{out}"
        );
        for id in ["PGS000018", "PGS000039", "PGS000729", "PGS002280"] {
            assert!(out.contains(id), "missing {id} in {out}");
        }
        assert!(out.contains("academic-only licence"), "{out}");
    }
}

#[test]
fn prs_shows_admixture_caveat_between_two_groups() {
    let s = summary(
        r#""prs": {"state": "ok", "source": "prs/TEST_prs_summary.tsv", "data": {
            "adjusted": true,
            "ancestry": {
                "population": "EUR", "panel": "1000G+HGDP",
                "low_confidence": "True", "mixed": "True", "second_population": "AMR"
            },
            "scores": [{
                "condition": "Type 2 diabetes", "pgs_id": "PGS000014",
                "score": "0.42", "matched": "100", "total": "100",
                "chrx": "", "ambiguous": "", "applies_to": "both", "sex_check": "",
                "percentile": "62", "group": "EUR", "evaluated_in": ["EUR"], "effect": "1.5"
            }]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    let caveat = "the ancestry classifier gave both EUR and AMR a probability of 0.2 or more, which can mean the genetic ancestry lies between them or that no reference group matches it well, and the percentile ranks it among EUR samples only";
    assert!(txt.contains(caveat), "{txt}");
    assert!(page.contains(caveat), "{page}");
}

#[test]
fn prs_names_chrx_rows_the_panel_run_left_out() {
    let s = summary(
        r#""prs": {"state": "ok", "source": "prs/TEST_prs_summary.tsv", "data": {
            "adjusted": true,
            "ancestry": {
                "population": "EUR", "panel": "1000G+HGDP",
                "low_confidence": "False", "mixed": "False", "second_population": ""
            },
            "scores": [{
                "condition": "Prostate cancer", "pgs_id": "PGS000662",
                "score": "0.42", "matched": "261", "total": "269",
                "chrx": "8 left out (not matched in the panel run)", "ambiguous": "",
                "applies_to": "male", "sex_check": "",
                "percentile": "62", "group": "EUR", "evaluated_in": ["EUR"], "effect": "1.5"
            }, {
                "condition": "Synthetic trait", "pgs_id": "PGS999999",
                "score": "0.1", "matched": "98", "total": "100",
                "chrx": "2 scored, 1 left out (not matched in the panel run)", "ambiguous": "",
                "applies_to": "both", "sex_check": "",
                "percentile": "40", "group": "EUR", "evaluated_in": ["EUR"], "effect": "1.1"
            }]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("not matched in the panel run"), "{out}");
        assert!(
            out.contains("the sum and the percentile omit them"),
            "{out}"
        );
        assert!(out.contains("PGS000662 (8 left out)"), "{out}");
        assert!(out.contains("PGS999999 (2 scored, 1 left out)"), "{out}");
        assert!(!out.contains("sex was not given"), "{out}");
    }
}

#[test]
fn prs_says_which_way_a_measurement_score_points() {
    let s = summary(
        r#""prs": {"state": "ok", "source": "prs/TEST_prs_summary.tsv", "data": {
            "adjusted": true,
            "ancestry": {
                "population": "EUR", "panel": "1000G+HGDP",
                "low_confidence": "False", "mixed": "False", "second_population": ""
            },
            "scores": [{
                "condition": "HDL cholesterol", "pgs_id": "PGS000064", "kind": "measurement",
                "score": "0.42", "matched": "100", "total": "100",
                "chrx": "", "ambiguous": "", "applies_to": "both", "sex_check": "",
                "percentile": "62", "group": "EUR", "evaluated_in": null, "effect": ""
            }, {
                "condition": "Coronary artery disease", "pgs_id": "PGS000018",
                "score": "0.1", "matched": "100", "total": "100",
                "chrx": "", "ambiguous": "", "applies_to": "both", "sex_check": "",
                "percentile": "40", "group": "EUR", "evaluated_in": ["EUR"], "effect": "HR 1.53"
            }]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("a higher score means a higher level"), "{out}");
        assert!(out.contains("not a disease risk"), "{out}");
        assert!(out.contains("PGS000064 (HDL cholesterol)"), "{out}");
        assert!(!out.contains("PGS000018 (Coronary"), "{out}");
    }
}

#[test]
fn ystr_shows_ftdna_scale_counts_and_confidence() {
    let s = summary(
        r#""y_str": {"state": "ok", "source": "y_str/TEST_y_str.tsv", "data": {
            "high": 1, "low": 1, "no_call": 1, "not_callable": 1, "no_region": 0,
            "markers": [
                {"order": "1", "panel": "Y-12", "marker": "DYS19", "count": "15", "confidence": "high"},
                {"order": "2", "panel": "Y-12", "marker": "DYS389II", "count": "30", "confidence": "low"},
                {"order": "3", "panel": "Y-12", "marker": "DYS425", "count": "", "confidence": "no call"},
                {"order": "4", "panel": "Y-12", "marker": "DYS385a", "count": "", "confidence": "not callable"}
            ]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("Markers called: 1 high and 1 low confidence of 4; 1 no call, 1 not callable from short reads"),
            "{out}"
        );
        assert!(out.contains("DYS19"), "{out}");
        assert!(out.contains("DYS389II"), "{out}");
    }
    assert!(
        page.contains("<td>DYS19</td><td>15</td><td>high</td>"),
        "{page}"
    );
    assert!(
        page.contains("<td>DYS389II</td><td>30</td><td>low</td>"),
        "{page}"
    );
}

#[test]
fn y_tree_shows_breadth_and_conflict_columns() {
    let s = summary(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "N150-115", "level": "9", "tree": "YFull YTree v14.06.0",
            "path_derived": "18", "path_ancestral": "0", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "informative_callable": "6376", "path_breadth": "0.783",
            "conflict": "N668-51", "conflict_support": "1", "terminal_support": "10",
            "explore": [],
            "path": [{"Level": "9", "Branch": "N150-115", "Derived": "18", "Ancestral": "0", "No_call": "5", "Ancestral_SNPs": "."}]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("0.783"), "missing path_breadth in {out}");
        assert!(
            out.contains("6376"),
            "missing informative_callable in {out}"
        );
        assert!(out.contains("N668-51"), "missing conflict branch in {out}");
        assert!(
            out.contains("support 1"),
            "missing conflict_support in {out}"
        );
        assert!(
            out.contains("terminal support 10"),
            "missing terminal_support in {out}"
        );
    }
}

#[test]
fn roh_shows_partial_scope_over_covered_autosomes_without_claiming_upd() {
    let s = summary(
        r#""roh": {"state": "ok", "source": "vcf/TEST_roh.txt", "data": {
            "segments": 4, "total_mb": 12.5, "largest_mb": 6.2,
            "autosomal_over_5mb": [{"region": "chr1:1000000-7200000", "mb": 6.2}],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 6.2, "f_roh": 0.0249, "relationship": null, "upd_flag": null,
            "scope": {
                "source": "sites",
                "autosomes": ["chr1", "chr2"],
                "unmasked_bp": 248956422,
                "partial": true,
                "note": "Partial or unverified chromosome scope: no relationship band or UPD flag. F_ROH uses only the listed chromosomes, not callable bases."
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("0.0249"), "{out}");
        assert!(out.contains("2 covered autosomes"), "{out}");
        assert!(
            out.contains(
                "Partial or unverified chromosome scope: no relationship band or UPD flag."
            ),
            "{out}"
        );
        assert!(
            !out.contains("one chromosome holds most of the runs"),
            "partial scope must not blame UPD: {out}"
        );
    }
}

/// The collector does not assess the longest run of an interval run
/// (`largest_recent` null): the run is shown, with no reading of ancestry.
#[test]
fn roh_of_an_interval_run_gives_its_longest_run_no_ancestry_reading() {
    let card = |recent: &str| {
        let s = summary(&format!(
            r#""roh": {{"state": "ok", "source": "vcf/TEST_roh.txt", "data": {{
            "segments": 1, "total_mb": 30.0, "largest_mb": 30.0, "largest_recent": {recent},
            "autosomal_over_5mb": [{{"region": "chr2:10000001-40000000", "mb": 30.0}}],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 30.0, "f_roh": null, "relationship": null, "upd_flag": null,
            "scope": {{"source": "sites", "autosomes": ["chr1", "chr2"], "partial": true,
                "note": "Interval-restricted run: no genome-wide estimate."}}
        }}}}"#
        ));
        [
            text::report(&s).expect("text report"),
            html::report(&s).expect("HTML report"),
        ]
    };
    for out in card("null") {
        assert!(out.contains("chr2:10000001-40000000"), "{out}");
        assert!(out.contains("Interval-restricted run"), "{out}");
        assert!(!out.contains("recent shared ancestry"), "{out}");
    }
    for out in card("true") {
        assert!(out.contains("recent shared ancestry"), "{out}");
    }
}

/// An array with sites on every autosome keeps its F_ROH and band, so the
/// array mark stands in the same ROH block as the band, in both reports.
#[test]
fn roh_on_an_array_shows_the_array_mark_beside_its_band() {
    let mark = "partial: genotyping array, only its preselected sites were typed";
    let s = summary(
        r#""roh": {"state": "ok", "title": "Runs of homozygosity", "source": "vcf/TEST_roh.txt",
          "partial": "partial: genotyping array, only its preselected sites were typed", "data": {
            "segments": 2, "total_mb": 3.0, "largest_mb": 1.6, "autosomal_over_5mb": [],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 8.0, "f_roh": 0.0030, "relationship": "a synthetic band", "upd_flag": null}}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for (out, open, next) in [
        (&txt, "## Runs of Homozygosity", "\n## "),
        (&page, "<h2>Runs of Homozygosity</h2>", "<h2>"),
    ] {
        let from = out.find(open).unwrap_or_else(|| panic!("no {open}: {out}")) + open.len();
        let block = &out[from..];
        let block = &block[..block.find(next).unwrap_or(block.len())];
        assert!(block.contains("nearest: a synthetic band"), "{block}");
        assert!(
            block.contains(mark),
            "no array mark in the ROH block: {block}"
        );
    }
}

#[test]
fn roh_long_runs_under_the_lowest_band_still_point_to_related_parents() {
    let s = summary(
        r#""roh": {"state": "ok", "source": "vcf/TEST_roh.txt", "data": {
            "segments": 2, "total_mb": 20.0, "largest_mb": 10.0,
            "autosomal_over_5mb": [
                {"region": "chr2:10000001-20000000", "mb": 10.0},
                {"region": "chr5:10000001-20000000", "mb": 10.0}
            ],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 20.0, "f_roh": 0.0075,
            "relationship": "below the second-cousin range (F < 1/128); does not exclude distantly related parents",
            "upd_flag": null,
            "scope": {
                "source": "sites",
                "autosomes": ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22"],
                "unmasked_bp": 2658001522,
                "partial": false,
                "note": "Sites on all 22 autosomes; marker presence does not establish callable breadth or copy neutrality."
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(!out.contains("no sign of related parents"), "{out}");
        assert!(
            out.contains(
                "Largest autosomal run 10.0 Mb: a run of 10 Mb or more points to recent shared \
                 ancestry between the parents, whatever the band"
            ),
            "{out}"
        );
    }
}

#[test]
fn roh_upd_flag_lists_imprinted_region_without_syndromes_and_shows_note() {
    let s = summary(
        r#""roh": {"state": "ok", "source": "vcf/TEST_roh.txt", "data": {
            "segments": 8, "total_mb": 34.0, "largest_mb": 26.0,
            "autosomal_over_5mb": [{"region": "chr15:20000000-46000000", "mb": 26.0}],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 26.0, "f_roh": 0.0098, "relationship": null,
            "upd_flag": {
                "chrom": "chr15", "mb": 26.0, "share": 1.0,
                "imprinted": [{
                    "region": "15q11-q13", "maternal_upd": "-", "paternal_upd": "-", "pmid": "37532735"
                }],
                "note": "Long chromosome-focused ROH; investigate possible isodisomy. A deletion, acquired loss of heterozygosity or shared ancestry can give this pattern. Copy neutrality and parental origin are not established; check copy-number results and parents' genotypes. Heterodisomy can leave no ROH."
            },
            "scope": {
                "source": "sites",
                "autosomes": ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22"],
                "unmasked_bp": 2658001522,
                "partial": false,
                "note": "Sites on all 22 autosomes; marker presence does not establish callable breadth or copy neutrality."
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("15q11-q13"), "{out}");
        assert!(out.contains("PMID 37532735"), "{out}");
        assert!(
            !out.contains("points to recent shared"),
            "a one-chromosome flag has its own reading: {out}"
        );
        assert!(
            !out.contains("from the mother: -"),
            "must not print placeholder dash syndromes: {out}"
        );
        assert!(
            out.contains("Long chromosome-focused ROH; investigate possible isodisomy."),
            "{out}"
        );
        assert!(
            out.contains("Sites on all 22 autosomes; marker presence does not establish callable breadth or copy neutrality."),
            "{out}"
        );
        // The UPD note does not say a heterodisomy leaves no runs at all: a
        // mixed UPD can leave runs over its isodisomic parts only.
        assert!(!out.contains("leaves no runs at all"), "{out}");
        assert!(
            out.contains(
                "may leave runs only over its isodisomic parts, so no runs does not rule out a UPD"
            ),
            "{out}"
        );
    }
}

#[test]
fn roh_upd_flag_without_an_imprinted_entry_claims_no_overlap_test_or_dosage() {
    // The imprinting table names whole chromosomes, so the report can only say
    // that it lists none; a deletion reads homozygous too.
    let s = summary(
        r#""roh": {"state": "ok", "source": "vcf/TEST_roh.txt", "data": {
            "segments": 8, "total_mb": 34.0, "largest_mb": 26.0,
            "autosomal_over_5mb": [{"region": "chr3:20000000-46000000", "mb": 26.0}],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 26.0, "f_roh": 0.0098, "relationship": null,
            "upd_flag": {"chrom": "chr3", "mb": 26.0, "share": 1.0, "imprinted": []}
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("The summary lists no imprinted region on chr3"),
            "{out}"
        );
        assert!(
            out.contains("would read homozygous (check copy number"),
            "{out}"
        );
        assert!(!out.contains("overlaps the flagged runs"), "{out}");
        assert!(!out.contains("would be homozygous"), "{out}");
    }
}

#[test]
fn mito_shows_origin_edge_and_low_af_flags_in_text_html_and_chart() {
    let s = summary(
        r#""mito": {"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {
            "pass": 30, "heteroplasmic": 3, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 1, "heteroplasmic_low_af": 1,
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [
                {"pos": 150, "ref": "C", "alt": "T", "af": 0.25, "origin_edge": true, "low_af": false},
                {"pos": 3243, "ref": "A", "alt": "G", "af": 0.07, "origin_edge": false, "low_af": true},
                {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}
            ],
            "annotation": {
                "source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1",
                "clinvar_plp": 1,
                "variants": [
                    {"pos": "150", "ref": "C", "alt": "T", "af": "0.25", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": true, "low_af": false},
                    {"pos": "3243", "ref": "A", "alt": "G", "af": "0.07", "clinvar_significance": "Pathogenic", "clinvar_review": "reviewed_by_expert_panel", "clinvar_condition": "MELAS", "gnomad_af_hom": "0", "gnomad_af_het": "0.0001", "polyc": false, "origin_edge": false, "low_af": true},
                    {"pos": "11778", "ref": "G", "alt": "A", "af": "0.42", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": false, "low_af": false}
                ]
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("origin edge"),
            "missing origin edge flag in {out}"
        );
        assert!(out.contains("low AF"), "missing low AF flag in {out}");
    }
    let specs = charts::build(&s).expect("charts");
    let mito = specs.iter().find(|c| c.id == "mito").expect("mito chart");
    let edge = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(150))
        .expect("m.150");
    let low = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(3243))
        .expect("m.3243");
    let clean = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(11778))
        .expect("m.11778");
    assert_eq!(edge.tone, Tone::Muted, "{edge:?}");
    assert!(edge.detail.contains("origin edge"), "{edge:?}");
    assert_eq!(low.tone, Tone::Muted, "{low:?}");
    assert!(low.detail.contains("low AF"), "{low:?}");
    assert_eq!(clean.tone, Tone::Attention, "{clean:?}");
    assert!(
        !clean.detail.contains("origin edge") && !clean.detail.contains("low AF"),
        "{clean:?}"
    );
    assert!(
        mito.svg.contains(Tone::Muted.colour()),
        "SVG must render flagged colour: {}",
        mito.svg
    );
    assert!(
        mito.svg.contains(Tone::Attention.colour()),
        "SVG must keep clean colour: {}",
        mito.svg
    );
}

#[test]
fn mito_flags_calls_at_artifact_prone_sites_in_text_html_and_chart() {
    let s = summary(
        r#""mito": {"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {
            "pass": 30, "heteroplasmic": 1, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 0, "heteroplasmic_low_af": 0,
            "heteroplasmic_artifact_prone": 1,
            "artifact_prone_sites": ["m.301", "m.302", "m.310", "m.316", "m.3107", "m.16182"],
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [
                {"pos": 16182, "ref": "A", "alt": "C", "af": 0.3, "origin_edge": false, "low_af": false, "artifact_prone": true},
                {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}
            ],
            "annotation": {
                "source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1",
                "clinvar_plp": 0,
                "variants": [
                    {"pos": "16182", "ref": "A", "alt": "C", "af": "0.3", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": false, "low_af": false, "artifact_prone": true}
                ]
            }
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains(
                "Flagged at artifact-prone sites, not in the heteroplasmic count (m.301, m.302, m.310, \
                 m.316, m.3107, m.16182"
            ),
            "{out}"
        );
        assert!(out.contains("artifact-prone site"), "{out}");
    }
    assert!(txt.contains("chrM:16182 A>C  AF 0.3"), "{txt}");
    let specs = charts::build(&s).expect("charts");
    let mito = specs.iter().find(|c| c.id == "mito").expect("mito chart");
    let art = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(16182))
        .expect("m.16182");
    assert_eq!(art.tone, Tone::Muted, "{art:?}");
    assert!(art.detail.contains("artifact-prone site"), "{art:?}");
    let clean = mito
        .marks
        .iter()
        .find(|m| m.pos == Some(11778))
        .expect("m.11778");
    assert_eq!(clean.tone, Tone::Attention, "{clean:?}");
}

#[test]
fn ancestry_fine_uses_own_method_headings_not_admixture_or_rfmix() {
    let s = summary(
        r#""ancestry_fine": {"state": "ok", "source": "ancestry_fine/TEST_ancestry_fine.tsv", "data": {
            "continent": [{"code": "WEA", "group": "West Eurasian", "fraction": 0.94, "low": 0.92, "high": 0.96}],
            "region": [{"code": "IBE", "group": "Iberian", "fraction": 0.72, "low": 0.65, "high": 0.79}],
            "painting": [{"code": "WEA", "group": "West Eurasian", "fraction": 0.95}],
            "left_out": [], "not_painted": [], "min_references": 20, "painting_png": null, "legend": []
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("Fine-Grained Ancestry"), "{out}");
        assert!(out.contains("Continental groups"), "{out}");
        assert!(
            out.contains("except West Eurasia and Central and South Asia, which lie on a cline"),
            "{out}"
        );
        assert!(out.contains("Regional groups"), "{out}");
        assert!(!out.to_lowercase().contains("admixture"), "{out}");
        assert!(!out.to_lowercase().contains("rfmix"), "{out}");
    }
}

#[test]
fn y_tree_null_breadth_and_conflict_columns_invent_nothing() {
    let s = summary(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "N150-115", "level": "9", "tree": "YFull YTree v14.06.0",
            "path_derived": "18", "path_ancestral": "0", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "informative_callable": null, "path_breadth": null,
            "conflict": null, "conflict_support": null, "terminal_support": null,
            "explore": [],
            "path": [{"Level": "9", "Branch": "N150-115", "Derived": "18", "Ancestral": "0", "No_call": "5", "Ancestral_SNPs": "."}]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(!out.contains("informative SNPs callable"), "{out}");
        assert!(!out.contains("terminal support"), "{out}");
        assert!(!out.contains("None"), "{out}");
    }
}

#[test]
fn haplocheck_no_reads_as_no_distinguishable_mix_not_as_proof_of_origin() {
    // Haplocheck needs the two lineages to differ at tree positions: a mix of
    // two people of one maternal line comes back NO.
    let s = summary(
        r#""haplogroup": {"state": "ok", "source": "mito/TEST_haplogroup.txt", "data": {
            "haplogroup": "H1", "contamination_status": "NO", "contamination_level": "."
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("no mix of distinguishable mtDNA lineages found (a mix within one maternal line can go unseen)"),
            "{out}"
        );
    }
    assert!(
        !txt.contains("Contamination (haplocheck): no (level"),
        "{txt}"
    );
}

fn ystr_counts_line(extra: &str) -> String {
    let s = summary(&format!(
        r#""y_str": {{"state": "ok", "source": "y_str/TEST_y_str.tsv", "data": {{
            "high": 1, "low": 0, "no_call": 0, "not_callable": 3{extra},
            "markers": [
                {{"order": "1", "panel": "Y-12", "marker": "DYS19", "count": "15", "confidence": "high"}},
                {{"order": "4", "panel": "Y-12", "marker": "DYS385a", "count": "", "confidence": "not callable"}},
                {{"order": "13", "panel": "Y-25", "marker": "DYS439", "count": "", "confidence": "not callable"}},
                {{"order": "33", "panel": "Y-37", "marker": "DYS447", "count": "", "confidence": "not callable"}}
            ]
        }}}}"#
    ));
    text::report(&s).expect("text report")
}

#[test]
fn ystr_counts_markers_missing_from_the_marker_set_apart_from_short_read_limits() {
    // DYS439 and DYS447 have no region in HipSTR's marker set: that is not a
    // limit of short reads.
    let txt = ystr_counts_line(r#", "no_region": 2"#);
    assert!(
        txt.contains("0 no call, 1 not callable from short reads, 2 not in HipSTR's marker set"),
        "{txt}"
    );
    // An older summary has no such count: the line names every reason.
    let txt = ystr_counts_line("");
    assert!(
        txt.contains("3 not callable (multi-copy, longer than the reads, or no region in HipSTR's marker set)"),
        "{txt}"
    );
    assert!(!txt.contains("not callable from short reads"), "{txt}");
    assert!(
        txt.contains("no region in HipSTR's marker set are not called"),
        "{txt}"
    );
}

#[test]
fn mito_lists_a_no_class_clinvar_record_by_its_condition_not_as_benign() {
    let call = |pos: &str, condition: &str| {
        format!(
            r#"{{"pos": "{pos}", "ref": "T", "alt": "C", "af": "0.5", "clinvar_significance": "not_provided", "clinvar_review": "no_classification_provided", "clinvar_condition": "{condition}", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": false, "low_af": false}}"#
        )
    };
    let s = summary(&format!(
        r#""mito": {{"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {{
            "pass": 30, "heteroplasmic": 5, "heteroplasmy_floor": 0.05,
            "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "annotation": {{
                "source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1",
                "clinvar_plp": 0, "variants": [{}, {}, {}, {}, {}, {}]
            }}
        }}}}"#,
        call("14864", "MELAS_syndrome"),
        call("9000", "not_provided"),
        // ClinVar lists a placeholder beside a named condition.
        call("1644", "Leigh_syndrome|not_provided"),
        call("263", "not_provided|not_specified"),
        call("3243", "not_specified|MELAS_syndrome|not_provided|Diabetes").replace(
            r#""clinvar_significance": "not_provided""#,
            r#""clinvar_significance": "Pathogenic""#
        ),
        call("8993", "not_provided|not_specified").replace(
            r#""clinvar_significance": "not_provided""#,
            r#""clinvar_significance": "Pathogenic""#
        )
    ));
    let txt = text::report(&s).expect("text report");
    for want in [
        "Heteroplasmic, or in ClinVar with a class other than benign or with no class but a named condition:",
        "chrM:14864 T>C  AF 0.5  ClinVar no classification provided (condition: MELAS_syndrome)",
        "chrM:9000 T>C  AF 0.5  ClinVar no classification provided  not in gnomAD",
        "chrM:1644 T>C  AF 0.5  ClinVar no classification provided (condition: Leigh_syndrome)",
        "chrM:263 T>C  AF 0.5  ClinVar no classification provided  not in gnomAD",
        "chrM:3243 T>C  AF 0.5  ClinVar Pathogenic (no_classification_provided; MELAS_syndrome|Diabetes)",
        "chrM:8993 T>C  AF 0.5  ClinVar Pathogenic (no_classification_provided)  not in gnomAD",
    ] {
        assert!(txt.contains(want), "{want} not in {txt}");
    }
    let page = html::report(&s).expect("HTML report");
    assert!(
        page.contains("<td>no classification provided</td>"),
        "{page}"
    );
    for cell in ["Leigh_syndrome", "MELAS_syndrome|Diabetes"] {
        assert!(page.contains(&format!("<td>{cell}</td>")), "{cell}: {page}");
    }
    for placeholder in ["not_provided", "not_specified"] {
        assert!(!page.contains(placeholder), "{placeholder}: {page}");
        assert!(!txt.contains(placeholder), "{placeholder}: {txt}");
    }
}

/// Red first: the reports said two Y placements differ only in depth or
/// name, even when Yleaf's branch sits on another lineage of the tree.
#[test]
fn y_tree_says_when_yleaf_is_on_another_lineage() {
    let with = |relation: &str| {
        summary(&r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "R-Y672703", "level": "14", "tree": "YFull YTree v14.06.0",
            "path_derived": "40", "path_ancestral": "1", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "yleaf_relation": "RELATION", "explore": [],
            "path": [{"Level": "14", "Branch": "R-Y672703", "Derived": "4", "Ancestral": "0", "No_call": "0", "Ancestral_SNPs": "."}]
        }}"#.replace("RELATION", relation))
    };
    let s = with("other lineage");
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("the two placements disagree on the lineage, not only in depth or name"),
            "missing lineage check in {out}"
        );
    }
    let s = with("not on this tree");
    let txt = text::report(&s).expect("text report");
    assert!(
        txt.contains("so the two placements were not compared"),
        "{txt}"
    );
    for relation in ["same", "ancestor", "descendant", "."] {
        let txt = text::report(&with(relation)).expect("text report");
        assert!(!txt.contains("Lineage check"), "{relation}: {txt}");
    }
}

const Y_TREE_ONLY: &str = r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
    "haplogroup": "R-FT12345", "level": "24", "tree": "YFull YTree v14.06.0",
    "path_derived": "61", "path_ancestral": "2", "path_no_call": "310",
    "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
    "snps_called": "4210", "min_depth": "10",
    "explore": [],
    "path": [{"Level": "24", "Branch": "R-FT12345", "Derived": "2", "Ancestral": "1", "No_call": "2", "Ancestral_SNPs": "."}]
}}"#;

#[test]
fn a_current_tree_branch_without_yleaf_carries_the_one_line_note() {
    use og_render::notes::Y_HAPLOGROUP_NOTE;
    let s = summary(Y_TREE_ONLY);
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("R-FT12345"), "{out}");
        assert_eq!(out.matches(Y_HAPLOGROUP_NOTE).count(), 1, "{out}");
    }
}

#[test]
fn a_current_tree_branch_beside_yleaf_keeps_the_note_once() {
    use og_render::notes::Y_HAPLOGROUP_NOTE;
    let s = summary(&format!(
        r#""y_haplogroup": {{"state": "ok", "source": "y_haplogroup/TEST_y_haplogroup.txt", "data": {{
            "haplogroup": "R-M269", "valid_markers": "42", "qc_score": "0.97", "explore": []
        }}}}, {Y_TREE_ONLY}"#
    ));
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(out.contains("R-M269") && out.contains("R-FT12345"), "{out}");
        assert_eq!(out.matches(Y_HAPLOGROUP_NOTE).count(), 1, "{out}");
    }
}

/// Yleaf ran and found too few markers ("insufficient markers", its NA),
/// and the current tree placed the sample: the placement is the only Y
/// haplogroup shown, so its block carries the one-line note, once in each
/// report. Control: Yleaf's no-call alone shows no haplogroup and no note.
#[test]
fn a_current_tree_branch_beside_a_yleaf_no_call_carries_the_note() {
    use og_render::notes::Y_HAPLOGROUP_NOTE;
    let no_call = r#""y_haplogroup": {"state": "ok", "source": "y_haplogroup/TEST_y_haplogroup.txt", "data": {
            "haplogroup": "insufficient markers", "valid_markers": "3", "qc_score": "0.2", "explore": []
        }}"#;
    let s = summary(&format!("{no_call}, {Y_TREE_ONLY}"));
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    for out in [&txt, &page] {
        assert!(
            out.contains("insufficient markers") && out.contains("R-FT12345"),
            "{out}"
        );
        assert_eq!(out.matches(Y_HAPLOGROUP_NOTE).count(), 1, "{out}");
        // Yleaf's block comes first; the note sits after the placement's
        // title that follows it, not in Yleaf's block.
        let yleaf = out.find("Y-Chromosome Haplogroup").expect("Yleaf's block");
        let placement = yleaf
            + out[yleaf..]
                .find("Y Placement on the Pinned YFull Tree")
                .expect("the placement block");
        assert!(out.find(Y_HAPLOGROUP_NOTE).unwrap() > placement, "{out}");
    }
    // Controls: Yleaf's no-call alone, and beside a tree walk that placed
    // the sample on no branch, show no Y haplogroup and no note.
    let unplaced = Y_TREE_ONLY.replacen("R-FT12345", "no branch has a derived call", 1);
    for s in [summary(no_call), summary(&format!("{no_call}, {unplaced}"))] {
        for out in [text::report(&s).unwrap(), html::report(&s).unwrap()] {
            assert!(out.contains("insufficient markers"), "{out}");
            assert!(!out.contains(Y_HAPLOGROUP_NOTE), "{out}");
        }
    }
}
