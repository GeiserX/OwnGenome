//! An HBV, HIV-1 or HTLV-1 row with reads enough for a call carries a note
//! asking for a clinical test (og viral report). Both reports showed only
//! the notes of rows below threshold, so that prompt never reached the
//! reader. They now show it beside the table.

use og_render::model::Summary;
use og_render::{html, text};

const HIV_NOTE: &str = "HIV-1 DNA can come from an infection or from contamination in the lab, such as lab vectors built from HIV: not a diagnosis either way. Ask a doctor for an HIV antigen/antibody test.";

fn summary(found: &str) -> String {
    format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": "2026-11-06 10:00 UTC", "declared_sex": "male"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "coverage": {{"title": "Coverage (mosdepth)", "state": "ok", "step": "16b", "source": "qc/S1.mosdepth.summary.txt",
               "file_date": "2026-11-06 11:00:00", "note": null, "data": {{"mean_depth": 31.25}}}},
  "viral": {{"title": "Viral DNA (step 47)", "state": "ok", "step": "47", "source": "viral/S1_viral.tsv",
             "file_date": "2026-11-06 11:00:00", "note": null,
             "data": {{"hhv6": "no integrated HHV-6", "human_depth": "30.00", "genomes": 24, "found": [{found}]}}}}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    )
}

fn both(found: &str) -> (String, String) {
    let s = Summary::parse(&summary(found)).expect("a summary");
    (
        text::report(&s).expect("the text report"),
        html::report(&s).expect("the HTML report"),
    )
}

#[test]
fn red_first_an_hiv_row_shows_its_clinical_test_prompt_in_both_reports() {
    let row = format!(
        r#"{{"virus": "Human immunodeficiency virus 1", "accession": "NC_001802.1", "call": "viral DNA found",
            "reads": "40", "breadth": "0.5000", "relative_depth": "0.010", "copies_per_cell": "0.0200",
            "human_depth": "30.00", "note": "{HIV_NOTE}"}}"#
    );
    let (txt, page) = both(&row);
    assert!(
        txt.contains(&format!("  Human immunodeficiency virus 1: {HIV_NOTE}")),
        "{txt}"
    );
    assert!(
        page.contains("Ask a doctor for an HIV antigen/antibody test."),
        "the HTML report has no prompt"
    );
}

const FLOOR_NOTE: &str = "The BAM holds no unplaced unmapped read (cut to regions or filtered): these are only the reads it kept, so the counts are a floor.";

#[test]
fn a_retained_ebv_call_shows_its_floor_note_in_text_report() {
    let row = format!(
        r#"{{"virus": "Human gammaherpesvirus 4", "accession": "NC_007605.1", "call": "viral DNA found",
            "reads": "30", "breadth": "0.5000", "relative_depth": "0.010", "copies_per_cell": "0.0200",
            "human_depth": "30.00", "note": "{FLOOR_NOTE}"}}"#
    );
    let (txt, _) = both(&row);
    assert!(
        txt.contains(&format!("  Human gammaherpesvirus 4: {FLOOR_NOTE}")),
        "{txt}"
    );
}

#[test]
fn a_retained_ebv_call_shows_its_floor_note_in_html_report() {
    let row = format!(
        r#"{{"virus": "Human gammaherpesvirus 4", "accession": "NC_007605.1", "call": "viral DNA found",
            "reads": "30", "breadth": "0.5000", "relative_depth": "0.010", "copies_per_cell": "0.0200",
            "human_depth": "30.00", "note": "{FLOOR_NOTE}"}}"#
    );
    let (_, page) = both(&row);
    assert!(
        page.contains(&format!("Human gammaherpesvirus 4: {FLOOR_NOTE}")),
        "the HTML report has no retained-read floor note"
    );
}

#[test]
fn a_retained_hiv_call_shows_confirmation_and_floor_note_once() {
    let note = format!("{HIV_NOTE} {FLOOR_NOTE}");
    let row = format!(
        r#"{{"virus": "Human immunodeficiency virus 1", "accession": "NC_001802.1", "call": "viral DNA found",
            "reads": "30", "breadth": "0.5000", "relative_depth": "0.010", "copies_per_cell": "0.0200",
            "human_depth": "30.00", "note": "{note}"}}"#
    );
    let (txt, page) = both(&row);
    let expected = format!("Human immunodeficiency virus 1: {note}");
    assert_eq!(txt.matches(&expected).count(), 1, "{txt}");
    assert_eq!(page.matches(&expected).count(), 1);
}

#[test]
fn a_herpesvirus_row_note_is_not_shown_as_a_prompt() {
    let row = r#"{"virus": "Human gammaherpesvirus 4", "accession": "NC_007605.1", "call": "viral DNA found",
        "reads": "40", "breadth": "0.5000", "relative_depth": "0.010", "copies_per_cell": "0.0200",
        "human_depth": "30.00", "note": "a herpesvirus note"}"#;
    let (txt, page) = both(row);
    assert!(!txt.contains("a herpesvirus note"), "{txt}");
    assert!(!page.contains("a herpesvirus note"));
}
