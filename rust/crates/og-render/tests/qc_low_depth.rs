//! Both reports flag a mean depth under 15x.
//!
//! Below 15x small-variant calls lose accuracy (docs/16b-mosdepth.md), so a
//! negative result in any section is weaker. The QC card used to print the
//! depth as plain text at any depth. An exome's mean in the summary is its
//! on-target mean, so a 60x exome is not flagged.

use og_render::model::Summary;
use og_render::{html, text};

const WARNING: &str = "Mean depth 8.0x is under 15x: small-variant calls are less accurate and a negative result in any section is weaker";

fn summary(coverage: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-20 12:00 UTC",
 "run": {{"started_utc": "2026-11-20 10:00 UTC", "declared_sex": "male"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "coverage": {{"title": "Coverage (mosdepth)", "state": "ok", "step": "16b", "source": "qc/S1.mosdepth.summary.txt",
               "file_date": "2026-11-20 11:00:00", "note": null, "data": {coverage}}}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

fn qc_card(page: &str) -> &str {
    let start = page.find("Quality Control").expect("a QC card");
    let rest = &page[start..];
    rest.split("</section>").next().unwrap_or(rest)
}

#[test]
fn a_shallow_genome_is_flagged_in_both_reports() {
    let s = summary(r#"{"mean_depth": 8.0}"#);
    let txt = text::report(&s).expect("the text report");
    assert!(
        txt.contains(&format!("  Mean depth: 8.0x\n  ** {WARNING} **\n")),
        "{txt}"
    );
    let page = html::report(&s).expect("the HTML report");
    let card = qc_card(&page);
    assert!(card.contains("yellow\">8.0x<"), "{card}");
    assert!(card.contains("Low depth"), "{card}");
    assert!(card.contains(WARNING), "{card}");
}

#[test]
fn a_30x_genome_and_a_60x_exome_are_not_flagged() {
    for (coverage, depth) in [
        (r#"{"mean_depth": 30.0}"#, "30.0x"),
        (r#"{"mean_depth": 60.0, "on_target": true}"#, "60.0x"),
        (r#"{"mean_depth": 15.0}"#, "15.0x"),
    ] {
        let s = summary(coverage);
        let txt = text::report(&s).expect("the text report");
        assert!(txt.contains(&format!("  Mean depth: {depth}\n")), "{txt}");
        assert!(!txt.contains("is under 15x"), "{txt}");
        let page = html::report(&s).expect("the HTML report");
        let card = qc_card(&page);
        assert!(!card.contains("Low depth"), "{card}");
        assert!(!card.contains("is under 15x"), "{card}");
    }
}
