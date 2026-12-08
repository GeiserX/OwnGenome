//! Step 06 on a VCF with no called genotype writes no hits, only the reason
//! (`clinvar/<sample>_clinvar_screen_status.txt`); og summary collect makes
//! the ClinVar section `missing` with that reason as its note and lists it
//! under not_run. The HTML card must say "Not assessed" with the reason, not
//! "Not run", and the text report must give the reason under Steps Not Run.
//! A section missing with no note still reads "Not run".

use og_render::model::Summary;
use og_render::{html, text};

const REASON: &str = "not assessed: the VCF has no called genotype on the contigs it shares with ClinVar (no GT, or GT ./. throughout)";

const NOT_ASSESSED_BADGE: &str = ">Not assessed</span>";

fn summary(note: &str, not_run: &str) -> String {
    format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": null}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "clinvar": {{"title": "ClinVar screen", "state": "missing", "step": "06", "source": null,
               "file_date": null, "note": {note}, "data": {{}}}}
 }},
 "cyp2d6": null, "not_run": [{not_run}], "not_assessed": []
}}"#
    )
}

fn render(json: &str) -> (String, String) {
    let s = Summary::parse(json).expect("a summary");
    (
        text::report(&s).expect("the text report"),
        html::report(&s).expect("the HTML report"),
    )
}

#[test]
fn a_screen_that_could_not_assess_the_sample_says_so_with_its_reason() {
    let (txt, page) = render(&summary(
        &format!("\"{REASON}\""),
        &format!("\"ClinVar screen ({REASON})\""),
    ));
    assert!(
        txt.contains(&format!("  - ClinVar screen ({REASON})")),
        "{txt}"
    );
    assert!(page.contains(NOT_ASSESSED_BADGE), "no Not assessed badge");
    assert!(
        page.contains(&format!("<div class=\"stale\">{REASON}</div>")),
        "no reason in the HTML card"
    );
}

#[test]
fn a_section_missing_with_no_note_still_reads_not_run() {
    let (_, page) = render(&summary("null", "\"ClinVar screen\""));
    assert!(!page.contains(NOT_ASSESSED_BADGE));
    assert!(page.contains(">Not run</span>"));
}
