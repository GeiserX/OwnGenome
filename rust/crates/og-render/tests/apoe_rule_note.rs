//! The APOE genotype rule's line reads odds ratios. Its note says they are
//! odds ratios of case-control studies of people of European descent, not a
//! lifetime risk. The HTML table shows it under the reading; the text report
//! and the live results (which take these lines) show it on the line.

use og_render::model::Summary;
use og_render::sections::apoe::{ODDS_RATIO_LIMIT, text_lines};
use og_render::{escape, html, text};

const NOTE: &str = "Odds ratios of Alzheimer's disease against e3/e3 from a meta-analysis of studies of people of European descent: odds ratios of those case-control studies, not a lifetime risk.";

fn rows(note: &str) -> Vec<pycompat::json::Value> {
    let v = pycompat::json::loads(&format!(
        r#"[{{"trait": "APOE allele (rs429358, Cys112Arg)", "rsid": "rs429358", "genotype": "T/C",
             "reading": "Arg112 on one copy, the e4 change.", "note": "A site note."}},
            {{"trait": "APOE alleles (e2, e3, e4, and the rare e1)", "rsid": "rs429358+rs7412",
             "genotype": "e3/e4", "reading": "One e4 copy: odds ratio about 3 against e3/e3.",
             "note": "{note}"}}]"#
    ))
    .unwrap();
    match v {
        pycompat::json::Value::Array(a) => a,
        _ => unreachable!(),
    }
}

#[test]
fn the_apoe_rule_line_carries_its_studies_and_limits() {
    let out = text_lines(&rows(NOTE)).unwrap();
    let rule = out
        .iter()
        .find(|l| l.contains("rs429358+rs7412"))
        .expect("the rule's line");
    assert!(
        rule.ends_with(&format!("odds ratio about 3 against e3/e3. {NOTE}")),
        "the odds ratio without its studies and limits: {rule}"
    );
    // A site line keeps its reading alone, as before.
    let site = out
        .iter()
        .find(|l| l.contains("(rs429358):"))
        .expect("the site's line");
    assert!(!site.contains("A site note."), "{site}");
}

/// A rule line with no note whose reading gives an odds ratio still says
/// the ratio is not a lifetime risk.
#[test]
fn a_rule_without_a_note_still_gets_the_odds_ratio_limit() {
    let out = text_lines(&rows("")).unwrap();
    let rule = out.iter().find(|l| l.contains("rs429358+rs7412")).unwrap();
    assert!(
        rule.ends_with(&format!(
            "odds ratio about 3 against e3/e3. {ODDS_RATIO_LIMIT}"
        )),
        "{rule}"
    );
}

/// The built-in note that summaries saved before 2026-11-21 hold (assets/
/// genotype_rules.tsv at c41baba76): it names the studies, not the limit.
const LEGACY_NOTE: &str = "Odds ratios from a meta-analysis of people of European descent (Farrer 1997); the e4 effect was weaker in African American and Hispanic people and stronger in Japanese people. Step 25's Alzheimer's score (PGS000334) includes the same two sites; docs/42-traits.md says why step 06 does not list APOE.";

/// A saved row with the legacy note: the text and HTML reports give the
/// odds ratio with the legacy note and the lifetime-risk limit. A row with
/// the current note is shown as saved, the limit not doubled.
#[test]
fn a_saved_legacy_note_gets_the_lifetime_risk_limit_in_both_reports() {
    let summary = |note: &str| {
        Summary::parse(&format!(
            r#"{{"schema_version": 2, "sample": "S1", "generated_utc": "2026-11-01 03:04 UTC",
            "run": {{"started_utc": "2026-11-01 02:00 UTC", "declared_sex": "male"}},
            "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
            "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
            "sections": {{"traits": {{"title": "traits", "step": "42", "state": "ok",
                "source": "traits/S1.tsv", "file_date": null, "note": null,
                "data": {{"called": 1, "not_covered": 0, "other_allele": 0, "low_gq": 0, "rows": [], "apoe": [
                {{"gene": "APOE", "trait": "APOE alleles (e2, e3, e4)", "rsid": "rs429358+rs7412",
                 "genotype": "e3/e4", "status": "called", "ancestry": "yes", "pmids": "8346443,9343467",
                 "reading": "e3/e4: odds of Alzheimer's disease about 3.2 times those of e3/e3.",
                 "note": "{note}"}}]}}}}}}}}"#
        ))
        .unwrap()
    };
    let legacy = summary(LEGACY_NOTE);
    let text = text::report(&legacy).unwrap();
    let html = html::report(&legacy).unwrap();
    let shown = format!("{LEGACY_NOTE} {ODDS_RATIO_LIMIT}");
    assert!(
        text.contains(&format!("those of e3/e3. {shown}")),
        "text report without the limit: {text}"
    );
    assert!(
        html.contains(escape::e(&shown).as_ref()),
        "HTML report without the limit: {html}"
    );
    // The current note already says it: shown as saved.
    let current = summary(NOTE);
    for report in [
        text::report(&current).unwrap(),
        html::report(&current).unwrap(),
    ] {
        assert!(!report.contains(ODDS_RATIO_LIMIT), "{report}");
    }
}
