//! Both reports flag a mean depth under 15x.
//!
//! Below 15x small-variant calls lose accuracy (docs/16b-mosdepth.md), so a
//! negative small-variant result is weaker. The warning says only that, and
//! gives the callable coverage the run measured beside it. The QC card used to print the
//! depth as plain text at any depth. An exome's mean in the summary is its
//! on-target mean, so a 60x exome is not flagged.

use og_render::model::Summary;
use og_render::{html, text};

const WARNING: &str = "Mean depth 8.0x is under 15x: small-variant calls (SNVs and small indels) are less accurate, so a negative small-variant result is weaker. Callable coverage was not measured: gene callability (step 16b) gave no result";

fn summary(coverage: &str) -> Summary {
    with(coverage, "")
}

/// A summary with the coverage data given and `more` sections after it.
fn with(coverage: &str, more: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-20 12:00 UTC",
 "run": {{"started_utc": "2026-11-20 10:00 UTC", "declared_sex": "male"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "coverage": {{"title": "Coverage (mosdepth)", "state": "ok", "step": "16b", "source": "qc/S1.mosdepth.summary.txt",
               "file_date": "2026-11-20 11:00:00", "note": null, "data": {coverage}}}{more}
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
        (r#"{"mean_depth": 30.0}"#, "Mean depth: 30.0x"),
        (
            r#"{"mean_depth": 60.0, "on_target": true}"#,
            "Mean on-target depth (exome capture): 60.0x",
        ),
        (r#"{"mean_depth": 15.0}"#, "Mean depth: 15.0x"),
    ] {
        let s = summary(coverage);
        let txt = text::report(&s).expect("the text report");
        assert!(txt.contains(&format!("  {depth}\n")), "{txt}");
        assert!(!txt.contains("is under 15x"), "{txt}");
        let page = html::report(&s).expect("the HTML report");
        let card = qc_card(&page);
        assert!(!card.contains("Low depth"), "{card}");
        assert!(!card.contains("is under 15x"), "{card}");
    }
}

/// An exome names its mean as the on-target mean in the warning.
#[test]
fn a_shallow_exome_is_flagged_as_its_on_target_mean() {
    let s = summary(r#"{"mean_depth": 8.0, "on_target": true}"#);
    let txt = text::report(&s).expect("the text report");
    assert!(
        txt.contains(
            "  ** Mean on-target depth (exome capture) 8.0x is under 15x: small-variant calls"
        ),
        "{txt}"
    );
}

/// The warning gives the callable coverage step 16b measured.
#[test]
fn the_warning_gives_the_callable_coverage_the_run_measured() {
    let callability = r#",
  "callability": {"title": "Gene callability", "state": "ok", "step": "16b", "source": "qc/S1.callability.tsv",
                  "file_date": "2026-11-20 11:00:00", "note": null,
                  "data": {"read": 140, "catalog_genes": 150}}"#;
    let s = with(r#"{"mean_depth": 8.0}"#, callability);
    let w = og_render::sections::coverage::low_depth_warning(&s)
        .expect("a summary")
        .expect("a warning");
    assert!(
        w.ends_with(
            "Callable coverage: 140 of the 150 hard-to-read genes of the callability catalogue were read (step 16b)"
        ),
        "{w}"
    );
    let panel = callability.replace(
        r#""catalog_genes": 150"#,
        r#""catalog_genes": 150, "clinical_panel": {"read": [{"gene": "LDLR", "exons": 18}], "not_read": [{"gene": "TP53", "share": 0.2}]}"#,
    );
    let w =
        og_render::sections::coverage::low_depth_warning(&with(r#"{"mean_depth": 8.0}"#, &panel))
            .expect("a summary")
            .expect("a warning");
    assert!(
        w.ends_with("were read (step 16b), and 1 of the 2 other ACMG SF and CPIC genes"),
        "{w}"
    );
    let s = with(r#"{"mean_depth": 30.0}"#, callability);
    assert_eq!(
        og_render::sections::coverage::low_depth_warning(&s).expect("a summary"),
        None
    );
}

/// A mean just under 15 reads under it, on the depth line and in the
/// warning. 14.94 rounds as before.
#[test]
fn a_mean_just_under_the_limit_does_not_read_as_the_limit() {
    for (mean, shown) in [
        ("14.96", "14.9"),
        ("14.9999", "14.9"),
        ("14.94", "14.9"),
        // Under 10 no gene counts as read by it (og facts), so 9.96 is not 10.0.
        ("9.96", "9.9"),
        ("10.0", "10.0"),
    ] {
        let s = summary(&format!(r#"{{"mean_depth": {mean}}}"#));
        let txt = text::report(&s).expect("the text report");
        assert!(txt.contains(&format!("  Mean depth: {shown}x\n")), "{txt}");
        assert!(
            txt.contains(&format!("Mean depth {shown}x is under 15x")),
            "{txt}"
        );
        let page = html::report(&s).expect("the HTML report");
        let card = qc_card(&page);
        assert!(card.contains(&format!("yellow\">{shown}x<")), "{card}");
        assert!(!card.contains("15.0x"), "{card}");
        assert_eq!(card.contains("10.0x"), shown == "10.0", "{card}");
    }
}

/// A callability section whose data has another shape is that section's
/// error. The quality card keeps its depth and the caveat it had.
#[test]
fn a_callability_section_of_another_shape_leaves_the_quality_card() {
    let page = |data: &str| {
        let more = format!(
            r#",
  "callability": {{"title": "Gene callability", "state": "ok", "step": "16b", "source": null,
                  "file_date": null, "note": null, "data": {data}}}"#
        );
        let s = with(r#"{"mean_depth": 30.0}"#, &more);
        (
            text::report(&s).expect("the text report"),
            html::report(&s).expect("the HTML report"),
        )
    };
    for data in ["[]", "\"x\"", "7", "null"] {
        let (txt, html) = page(data);
        assert!(txt.contains("  Mean depth: 30.0x\n"), "{data}: {txt}");
        assert!(
            qc_card(&html).contains(">30.0x<"),
            "{data}: {}",
            qc_card(&html)
        );
    }
}
