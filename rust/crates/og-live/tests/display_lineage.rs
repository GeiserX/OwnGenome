//! Live-report card checks for i411-display-lineage: PRS withheld + academic
//! skipped, Y-tree breadth + conflict, Y-STR confidence counts, ROH scope +
//! UPD wording without syndromes, and mito origin-edge + low-AF flags.

use og_live::results;
use pycompat::json::{Dump, Value, dumps, loads};

fn card_json(sections: &str, card_id: &str) -> String {
    let raw = format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{{sections}}}, "not_run": [], "not_assessed": []}}"#
    );
    let val = loads(&raw).expect("parse summary");
    let built = results::build("TEST", &val, None).expect("build results");
    let Value::Object(root) = built else {
        panic!("expected object");
    };
    let Value::Array(chapters) = root.get("chapters").expect("chapters") else {
        panic!("expected chapters array");
    };
    for ch in chapters {
        if let Value::Object(co) = ch
            && let Some(Value::Array(cards)) = co.get("sections")
        {
            for c in cards {
                if let Value::Object(card) = c
                    && matches!(card.get("id"), Some(Value::Str(id)) if id == card_id)
                {
                    return dumps(c, &Dump::default()).expect("dump card");
                }
            }
        }
    }
    panic!("card {card_id} not found");
}

#[test]
fn live_prs_card_shows_withheld_percentile_and_academic_skipped() {
    let card = card_json(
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
                {"pgs_id": "PGS000018", "condition": "Coronary artery disease", "reason": "academic-only licence (opt in with PRS_ACADEMIC=true / --prs-academic)"}
            ]
        }}"#,
        "prs",
    );
    assert!(
        card.contains("Percentile withheld: the input lists variants only"),
        "{card}"
    );
    assert!(card.contains("PGS000018"), "{card}");
    assert!(card.contains("academic-only licence"), "{card}");
}

#[test]
fn live_prs_card_says_which_way_a_measurement_score_points() {
    let card = card_json(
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
        "prs",
    );
    assert!(
        card.contains("a higher score means a higher level"),
        "{card}"
    );
    assert!(card.contains("PGS000064 (HDL cholesterol)"), "{card}");
}

#[test]
fn live_prs_card_names_chrx_rows_the_panel_run_left_out() {
    let card = card_json(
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
        "prs",
    );
    assert!(card.contains("not matched in the panel run"), "{card}");
    assert!(card.contains("PGS000662 (8 left out)"), "{card}");
    assert!(card.contains("PGS999999 (2 scored, 1 left out)"), "{card}");
    assert!(!card.contains("sex was not given"), "{card}");
}

#[test]
fn live_y_chromosome_card_shows_breadth_conflict_and_ystr_confidence() {
    let card = card_json(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "N150-115", "level": "9", "tree": "YFull YTree v14.06.0",
            "path_derived": "18", "path_ancestral": "0", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "informative_callable": "6376", "path_breadth": "0.783",
            "conflict": "N668-51", "conflict_support": "1", "terminal_support": "10",
            "explore": [],
            "path": [{"Level": "9", "Branch": "N150-115", "Derived": "18", "Ancestral": "0", "No_call": "5"}]
        }},
        "y_str": {"state": "ok", "source": "y_str/TEST_y_str.tsv", "data": {
            "high": 1, "low": 1, "no_call": 1, "not_callable": 1,
            "markers": [
                {"order": "1", "panel": "Y-12", "marker": "DYS19", "count": "15", "confidence": "high"},
                {"order": "2", "panel": "Y-12", "marker": "DYS389II", "count": "30", "confidence": "low"},
                {"order": "3", "panel": "Y-12", "marker": "DYS425", "count": "", "confidence": "no call"},
                {"order": "4", "panel": "Y-12", "marker": "DYS385a", "count": "", "confidence": "not callable"}
            ]
        }}"#,
        "y-chromosome",
    );
    assert!(card.contains("0.783"), "missing path_breadth in {card}");
    assert!(card.contains("N668-51"), "missing conflict in {card}");
    assert!(
        card.contains("1 high and 1 low confidence"),
        "missing Y-STR confidence counts in {card}"
    );
    assert!(
        card.contains("The Y haplogroup follows one line only, the direct paternal line"),
        "missing the one-line note in {card}"
    );
}

#[test]
fn live_mt_haplogroup_card_says_it_follows_one_line_only() {
    let card = card_json(
        r#""haplogroup": {"state": "ok", "source": "mito/TEST_haplogroup.txt", "data": {
            "haplogroup": "H1", "contamination_status": "NO", "contamination_level": "0.00",
            "explore": []
        }}"#,
        "mt-haplogroup",
    );
    assert!(
        card.contains(
            "The mitochondrial haplogroup follows one line only, the direct maternal line"
        ),
        "missing the one-line note in {card}"
    );
    assert!(
        card.contains("It does not give your ethnicity or your overall ancestry."),
        "{card}"
    );
}

/// A step that failed, or whose result cannot be read, shows no haplogroup:
/// the note stays out even when the summary still holds an old value.
#[test]
fn live_failed_haplogroup_sections_carry_no_one_line_note() {
    let note = "haplogroup follows one line only";
    for (state, shown) in [("failed", false), ("unreadable", false), ("stale", true)] {
        for (key, hg, card) in [
            ("haplogroup", "H1a", "mt-haplogroup"),
            ("y_haplogroup", "R-M269", "y-chromosome"),
        ] {
            let json = card_json(
                &format!(
                    r#""{key}": {{"state": "{state}", "source": "x.txt", "data": {{
                        "haplogroup": "{hg}", "explore": []}}}}"#
                ),
                card,
            );
            assert_eq!(json.contains(note), shown, "{key} {state}: {json}");
        }
    }
}

/// A no-call names no haplogroup, so the live cards leave the one-line note
/// out; a placement on the current tree beside Yleaf's no-call brings it back.
#[test]
fn live_haplogroup_no_calls_carry_no_one_line_note() {
    let note = "haplogroup follows one line only";
    let mt = card_json(
        r#""haplogroup": {"state": "ok", "source": "mito/TEST_haplogroup.txt", "data": {
            "haplogroup": ".", "explore": []}}"#,
        "mt-haplogroup",
    );
    assert!(mt.contains("Haplogroup") && !mt.contains(note), "{mt}");
    let yleaf = r#""y_haplogroup": {"state": "ok", "source": "y_haplogroup/TEST_y_haplogroup.txt", "data": {
            "haplogroup": "insufficient markers", "valid_markers": "0", "qc_score": ".", "explore": []}}"#;
    let y = card_json(yleaf, "y-chromosome");
    assert!(
        y.contains("insufficient markers") && !y.contains(note),
        "{y}"
    );
    let placed = format!(
        r#"{yleaf}, "y_tree": {{"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {{
            "haplogroup": "R-FT12345", "tree": "YFull YTree v14.06.0", "explore": [], "path": []}}}}"#
    );
    let y = card_json(&placed, "y-chromosome");
    assert!(y.contains("R-FT12345") && y.contains(note), "{y}");
}

/// The live ROH card of an array run keeps the band and carries the array
/// mark, as both reports do.
#[test]
fn live_roh_card_of_an_array_shows_the_array_mark_beside_its_band() {
    let roh = card_json(
        r#""roh": {"state": "ok", "title": "Runs of homozygosity", "source": "vcf/TEST_roh.txt",
          "partial": "partial: genotyping array, only its preselected sites were typed", "data": {
            "segments": 2, "total_mb": 3.0, "largest_mb": 1.6, "autosomal_over_5mb": [],
            "masked_mb": 0.0, "sex_chromosome_segments": 0,
            "long_mb": 8.0, "f_roh": 0.0030, "relationship": "a synthetic band", "upd_flag": null}}"#,
        "roh",
    );
    assert!(roh.contains("nearest: a synthetic band"), "{roh}");
    assert!(
        roh.contains("partial: genotyping array, only its preselected sites were typed"),
        "{roh}"
    );
}

#[test]
fn live_roh_and_mito_cards_show_scope_upd_and_flags() {
    let roh = card_json(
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
        "roh",
    );
    assert!(roh.contains("2 covered autosomes"), "{roh}");
    assert!(
        !roh.contains("one chromosome holds most of the runs"),
        "{roh}"
    );

    let mito = card_json(
        r#""mito": {"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {
            "pass": 30, "heteroplasmic": 2, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 1, "heteroplasmic_low_af": 1,
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [
                {"pos": 150, "ref": "C", "alt": "T", "af": 0.25, "origin_edge": true, "low_af": false},
                {"pos": 3243, "ref": "A", "alt": "G", "af": 0.07, "origin_edge": false, "low_af": true}
            ],
            "annotation": {
                "source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1",
                "clinvar_plp": 1,
                "variants": [
                    {"pos": "150", "ref": "C", "alt": "T", "af": "0.25", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": true, "low_af": false},
                    {"pos": "3243", "ref": "A", "alt": "G", "af": "0.07", "clinvar_significance": "Pathogenic", "clinvar_review": "reviewed_by_expert_panel", "clinvar_condition": "MELAS", "gnomad_af_hom": "0", "gnomad_af_het": "0.0001", "polyc": false, "origin_edge": false, "low_af": true}
                ]
            }
        }}"#,
        "mito",
    );
    assert!(mito.contains("origin edge"), "{mito}");
    assert!(mito.contains("low AF"), "{mito}");
}

fn mito_without_annotation(sites: &str) -> String {
    card_json(
        &format!(
            r#""mito": {{"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {{
            "pass": 30, "heteroplasmic": 3, "heteroplasmy_floor": 0.05,
            "heteroplasmic_origin_edge": 1, "heteroplasmic_low_af": 1,
            "origin_edge_regions": ["m.1-500", "m.16000-16569"],
            "low_af_ceiling": 0.1,
            "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
            "heteroplasmic_sites": [{sites}]
        }}}}"#
        ),
        "mito",
    )
}

#[test]
fn live_mito_table_names_the_flagged_sites() {
    let mito = mito_without_annotation(
        r#"{"pos": 150, "ref": "C", "alt": "T", "af": 0.25, "origin_edge": true, "low_af": false},
           {"pos": 3243, "ref": "A", "alt": "G", "af": 0.07, "origin_edge": false, "low_af": true},
           {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}"#,
    );
    assert!(mito.contains(r#""Flags""#), "{mito}");
    assert!(
        mito.contains(r#"["chrM:150 C>T", "25.0%", "origin edge"]"#),
        "{mito}"
    );
    assert!(
        mito.contains(r#"["chrM:3243 A>G", "7.0%", "low AF (<10%)"]"#),
        "{mito}"
    );
    assert!(
        mito.contains(r#"["chrM:11778 G>A", "42.0%", ""]"#),
        "{mito}"
    );
}

#[test]
fn live_mito_table_flags_a_call_at_an_artifact_prone_site() {
    let mito = mito_without_annotation(
        r#"{"pos": 16182, "ref": "A", "alt": "C", "af": 0.3, "origin_edge": false, "low_af": false, "artifact_prone": true},
           {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}"#,
    );
    assert!(
        mito.contains(r#"["chrM:16182 A>C", "30.0%", "artifact-prone site"]"#),
        "{mito}"
    );
    assert!(
        mito.contains(r#"["chrM:11778 G>A", "42.0%", ""]"#),
        "{mito}"
    );
}

#[test]
fn live_mito_table_has_no_flags_column_when_nothing_is_flagged() {
    let mito = mito_without_annotation(
        r#"{"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}"#,
    );
    assert!(!mito.contains(r#""Flags""#), "{mito}");
    assert!(mito.contains(r#"["chrM:11778 G>A", "42.0%"]"#), "{mito}");
}

#[test]
fn live_mito_table_labels_indels_and_multi_allelic_sites_as_vcf_alleles() {
    // Raw VCF alleles are not HGVS: "m.8270CACCCCCTCT>C" would be a false
    // HGVS string for a deletion, so the table prints the VCF allele.
    let mito = mito_without_annotation(
        r#"{"pos": 8270, "ref": "CACCCCCTCT", "alt": "C", "af": 0.3, "origin_edge": false, "low_af": false},
           {"pos": 302, "ref": "A", "alt": "AC,ACC", "af": 0.4, "origin_edge": false, "low_af": false},
           {"pos": 11778, "ref": "G", "alt": "A", "af": 0.42, "origin_edge": false, "low_af": false}"#,
    );
    assert!(
        mito.contains(r#"["chrM:8270 CACCCCCTCT>C", "30.0%"]"#),
        "{mito}"
    );
    assert!(mito.contains(r#"["chrM:302 A>AC,ACC", "40.0%"]"#), "{mito}");
    assert!(mito.contains(r#"["chrM:11778 G>A", "42.0%"]"#), "{mito}");
    assert!(!mito.contains("m.8270"), "{mito}");
}

#[test]
fn live_ancestry_fine_card_names_the_group_left_out() {
    // Oceania has too few unrelated reference people: its ancestry is spread
    // over the modelled groups, and the card must say so as the reports do.
    let card = card_json(
        r#""ancestry_fine": {"state": "ok", "source": "ancestry_fine/TEST_ancestry_fine.tsv", "data": {
            "continent": [
                {"code": "EUR", "group": "Europe (continental group)", "fraction": 0.97, "se": null, "low": null, "high": null},
                {"code": "CSA", "group": "Central and South Asia (continental group)", "fraction": 0.03, "se": null, "low": null, "high": null}
            ],
            "region": [],
            "painting": [],
            "left_out": [
                {"code": "OCE", "group": "Oceania (continental group)", "fraction": null, "se": null, "low": null, "high": null}
            ],
            "not_painted": [],
            "min_references": 10
        }}"#,
        "ancestry-fine",
    );
    assert!(
        card.contains("Left out of the model: Oceania (continental group)."),
        "{card}"
    );
    assert!(!card.contains(". to ."), "{card}");
}

#[test]
fn live_y_card_names_the_ancestral_snps_and_the_ancient_table_its_group_sizes() {
    let card = card_json(
        r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "R-Z1", "level": "3", "tree": "YFull YTree v14.06.0",
            "path_derived": "9", "path_ancestral": "2", "path_no_call": "0",
            "ancestral_in_terminal": "Z1b", "outvoted_ancestral": "M2c",
            "snps_called": "600", "min_depth": "10", "explore": [],
            "path": [
                {"Level": "2", "Branch": "R-M2", "Derived": "4", "Ancestral": "1", "No_call": "0", "Ancestral_SNPs": "M2c"},
                {"Level": "3", "Branch": "R-Z1", "Derived": "5", "Ancestral": "1", "No_call": "0", "Ancestral_SNPs": "Z1b"}
            ]
        }}"#,
        "y-chromosome",
    );
    for want in [
        "Ancestral inside the terminal branch",
        "Z1b",
        "Ancestral on the path, outvoted by the SNPs below it",
        "M2c",
        "Ancestral SNPs",
    ] {
        assert!(card.contains(want), "missing {want} in {card}");
    }

    let card = card_json(
        r#""ancient": {"state": "ok", "source": "ancient/TEST_ancient.tsv", "data": {
            "nearest": [
                {"rank": "1", "group": "Group_A", "dates": "3000-2500 BCE", "country": "Nowhere", "locality": ".", "n": "1", "distance": "0.01"},
                {"rank": "2", "group": "Group_B", "dates": "2000-1500 BCE", "country": "Nowhere", "locality": ".", "n": "24", "distance": "0.02"}
            ],
            "sites_used": 1000, "panel_sites": 2000, "plot_svg": ""
        }}"#,
        "ancient",
    );
    assert!(
        card.contains("People"),
        "missing the People column in {card}"
    );
    assert!(card.contains("\"24\""), "missing a group size in {card}");
}

/// With two mtDNA lineages in the reads the mitochondrial card marks the
/// haplogroup unreliable, names haplocheck's two lineages and drops the
/// explore links; with one lineage it reads as before.
#[test]
fn live_mt_card_marks_the_haplogroup_when_haplocheck_finds_two_lineages() {
    let section = |status: &str| {
        format!(
            r#""haplogroup": {{"state": "ok", "source": "mito/TEST_haplogroup.txt", "data": {{
            "haplogroup": "H1a",
            "explore": [{{"name": "FamilyTreeDNA Discover (free, no upload)", "url": "https://discover.familytreedna.com/mtdna/H1a"}}],
            "contamination_status": "{status}", "contamination_level": "0.12",
            "major_haplogroup": "H1a1", "minor_haplogroup": "U5a1"
        }}}}"#
        )
    };
    let card = card_json(&section("YES"), "mt-haplogroup");
    assert!(
        card.contains(
            "H1a (unreliable: two mtDNA lineages in the reads; haplocheck: major lineage H1a1, minor U5a1)"
        ),
        "{card}"
    );
    assert!(!card.contains("mtdna/H1a"), "{card}");
    let card = card_json(&section("NO"), "mt-haplogroup");
    assert!(!card.contains("unreliable"), "{card}");
    assert!(card.contains("mtdna/H1a"), "{card}");
}

/// Red first: the live Y card showed both placements with no word when
/// Yleaf's branch is on another lineage of the current tree.
#[test]
fn live_y_chromosome_card_says_when_yleaf_is_on_another_lineage() {
    let y = r#""y_tree": {"state": "ok", "source": "y_haplogroup/TEST_y_tree.txt", "data": {
            "haplogroup": "R-Y672703", "level": "14", "tree": "YFull YTree v14.06.0",
            "path_derived": "40", "path_ancestral": "1", "path_no_call": "5",
            "ancestral_in_terminal": ".", "outvoted_ancestral": ".",
            "snps_called": "6108", "min_depth": "10",
            "yleaf_relation": "RELATION", "explore": [],
            "path": [{"Level": "14", "Branch": "R-Y672703", "Derived": "4", "Ancestral": "0", "No_call": "0", "Ancestral_SNPs": "."}]
        }}"#;
    let card = card_json(&y.replace("RELATION", "other lineage"), "y-chromosome");
    assert!(
        card.contains("the two placements disagree on the lineage"),
        "missing lineage check in {card}"
    );
    let card = card_json(&y.replace("RELATION", "descendant"), "y-chromosome");
    assert!(!card.contains("Lineage check"), "{card}");
}
