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
    assert_eq!(txt.matches(HIV_NOTE).count(), 1, "{txt}");
}

#[test]
fn a_called_herpesvirus_row_gets_no_clinical_test_prompt() {
    let row = r#"{"virus": "Human gammaherpesvirus 4", "accession": "NC_007605.1", "call": "viral DNA found",
        "reads": "40", "breadth": "0.5000", "relative_depth": "0.010", "copies_per_cell": "0.0200",
        "human_depth": "30.00", "note": ""}"#;
    let (txt, page) = both(row);
    assert!(!txt.contains("Ask a doctor"), "{txt}");
    assert!(!page.contains("Ask a doctor"));
    let ebv: Vec<&str> = txt
        .lines()
        .filter(|l| l.trim_start().starts_with("Human gammaherpesvirus 4:"))
        .collect();
    assert_eq!(ebv.len(), 1, "a note line under the EBV row: {ebv:?}");
    assert!(ebv[0].contains("viral DNA found (40 reads"), "{ebv:?}");
}
