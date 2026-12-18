//! A ClinVar P/LP chrM row the collector left out of the count (a 0-star
//! record, or a trait of cultured cells) says so on its line.

use og_render::sections::mito::mito_variant_text;

#[test]
fn a_row_left_out_of_the_clinvar_count_says_why() {
    let v = pycompat::json::loads(
        r#"{"pos": "5000", "ref": "C", "alt": "T", "af": "0.4",
            "clinvar_significance": "Pathogenic", "clinvar_review": "no_assertion_criteria_provided",
            "clinvar_condition": "Tetralogy_of_Fallot", "gnomad_af_hom": "0", "gnomad_af_het": "0",
            "polyc": false, "origin_edge": false, "low_af": false,
            "clinvar_not_counted": "0-star ClinVar record (no assertion criteria): not counted"}"#,
    )
    .unwrap();
    let line = mito_variant_text(&v).unwrap();
    assert!(
        line.ends_with("0-star ClinVar record (no assertion criteria): not counted"),
        "{line}"
    );
}

#[test]
fn a_row_without_a_recognized_status_does_not_claim_missing_criteria() {
    let v = pycompat::json::loads(
        r#"{"pos": "5001", "ref": "C", "alt": "T", "af": "0.4",
            "clinvar_significance": "Likely_pathogenic",
            "clinvar_review": "no_classification_for_the_single_variant",
            "clinvar_condition": "Tetralogy_of_Fallot", "gnomad_af_hom": "0", "gnomad_af_het": "0",
            "polyc": false, "origin_edge": false, "low_af": false,
            "clinvar_not_counted": "no recognized nonzero ClinVar review status: not counted"}"#,
    )
    .unwrap();
    let line = mito_variant_text(&v).unwrap();
    assert!(
        line.ends_with("no recognized nonzero ClinVar review status: not counted")
            && !line.contains("no assertion criteria"),
        "{line}"
    );
}
