//! Both reports link CPSR's own HTML report. When step 17 ran with the
//! secondary findings on, that report has a secondary-findings section with
//! simpler rules than this report's card: it leaves out a single homozygous
//! variant in MUTYH, CASQ2, TRDN, RPE65, GAA, BTD or ATP7B and has no rule
//! for CYP27A1 or ABCD1. The reports say so beside the link.

use og_render::model::{Line, Summary};
use og_render::sections::cpsr::{self, CPSR_SF_NOTE};

/// A summary with a CPSR section of `data`; `extra` adds top-level keys.
fn summary(data: &str, extra: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-24 12:00 UTC",
 "run": {{"started_utc": "2026-11-24 10:00 UTC", "declared_sex": "female"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],{extra}
 "sections": {{"cpsr": {{"title": "CPSR", "state": "ok", "step": "17",
   "source": "cpsr/S1.cpsr.grch38.html", "file_date": "2026-11-24 11:00:00", "note": null,
   "data": {data}}}}},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

/// Whether the text block and the HTML card carry the caveat.
fn shown(s: &Summary) -> (bool, bool) {
    let text = cpsr::text(s).unwrap();
    let card = &cpsr::html(s).unwrap().cards[0];
    (
        text.contains(&format!("  {CPSR_SF_NOTE}")),
        card.body.contains(&Line::Note(CPSR_SF_NOTE.to_owned())),
    )
}

#[test]
fn the_cpsr_link_says_its_secondary_findings_use_simpler_rules() {
    let s = summary(r#"{"html_report": true}"#, "");
    assert_eq!(shown(&s), (true, true));
    let text = cpsr::text(&s).unwrap();
    let link = text
        .iter()
        .position(|l| l == "  HTML report in cpsr/ (open in a browser)")
        .expect("the link line");
    assert_eq!(text[link + 1], format!("  {CPSR_SF_NOTE}"));
}

#[test]
fn no_caveat_without_the_cpsr_report_or_with_secondary_findings_off() {
    // No HTML report: nothing is linked.
    assert_eq!(
        shown(&summary(r#"{"html_report": false}"#, "")),
        (false, false)
    );
    // Preference off: step 17 ran CPSR without --secondary_findings.
    assert_eq!(
        shown(&summary(
            r#"{"html_report": true}"#,
            r#" "secondary_findings": false,"#
        )),
        (false, false)
    );
}
