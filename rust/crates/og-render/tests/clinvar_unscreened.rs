//! The ClinVar contigs step 06 could not screen (the sample VCF holds no
//! record on them) are named in both reports with their P/LP record counts,
//! so a screen with no hit on them never reads as a negative result there.
//! chrY is left out only for a sample known to be female.

use og_render::model::Summary;
use og_render::sections::clinvar::UNSCREENED_LABEL;
use og_render::{html, text};

fn reports(declared_sex: &str, unscreened: Option<&str>) -> [String; 2] {
    let extra = unscreened.map_or(String::new(), |u| format!(r#", "unscreened_contigs": {u}"#));
    let summary = Summary::parse(&format!(
        r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
            "run": {{"started_utc": null, "declared_sex": "{declared_sex}"}},
            "databases": {{"clinvar_release": "2026-09-28", "cpsr_clinvar_release": null, "hla_database": null}},
            "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
            "sections": {{"clinvar": {{"title": "ClinVar screen", "state": "ok", "data": {{
                "count": 0, "by_stars": {{"4": 0, "3": 0, "2": 0, "1": 0, "0": 0}},
                "hits": []{extra}}}}}}}}}"#
    ))
    .unwrap();
    [
        text::report(&summary).unwrap(),
        html::report(&summary).unwrap(),
    ]
}

const THREE: &str = r#"[{"contig": "chrM", "plp_records": 190},
    {"contig": "chrX", "plp_records": 26504}, {"contig": "chrY", "plp_records": 56}]"#;

#[test]
fn contigs_with_no_calls_are_named_with_their_plp_records() {
    let list = "chrM (190 ClinVar P/LP records), chrX (26504 ClinVar P/LP records), \
                chrY (56 ClinVar P/LP records)";
    let [text, html] = reports("male", Some(THREE));
    assert!(
        text.contains(&format!("  {UNSCREENED_LABEL}: {list}")),
        "{text}"
    );
    assert!(
        html.contains(&format!(
            r#"<span class="label">{UNSCREENED_LABEL}</span><span class="value"><span class="badge badge-yellow">{list}<"#
        )),
        "{html}"
    );
}

#[test]
fn a_female_sample_is_not_told_about_chry() {
    let [text, html] = reports("female", Some(THREE));
    for report in [&text, &html] {
        assert!(
            report.contains("chrX (26504 ClinVar P/LP records)"),
            "{report}"
        );
        assert!(!report.contains("chrY"), "{report}");
    }
    let only_y = r#"[{"contig": "chrY", "plp_records": 56}]"#;
    for report in reports("female", Some(only_y)) {
        assert!(!report.contains(UNSCREENED_LABEL), "{report}");
    }
    for report in reports("male", Some(only_y)) {
        assert!(
            report.contains("chrY (56 ClinVar P/LP records)"),
            "{report}"
        );
    }
}

#[test]
fn a_full_screen_or_an_older_summary_adds_no_line() {
    for unscreened in [Some("[]"), None] {
        for report in reports("male", unscreened) {
            assert!(!report.contains(UNSCREENED_LABEL), "{report}");
        }
    }
}
