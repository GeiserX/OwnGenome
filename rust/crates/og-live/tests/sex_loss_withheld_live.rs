//! The live page's mosaic sex-chromosome loss card for a loss sample QC
//! withheld because the sample may be contaminated: the call is
//! `not_estimated` but keeps its numbers. The card keeps the contamination
//! reason, gives the numbers only as "if it is a loss", is not flagged and
//! offers no finding, as the reports do. A detected loss is the control.
//! Synthetic summaries.

use pycompat::json::{self, Value};

const WHY: &str = "inconclusive: the estimates put a loss of the Y above 10%, but possible \
                   contamination (FREEMIX 0.1200), and DNA from another person shifts \
                   sex-chromosome depth and allele fractions the same way";

fn summary(call: &str, reason: &str) -> String {
    format!(
        r#"{{"databases": {{}}, "sections": {{"mosaic_sex_loss": {{"state": "ok",
        "title": "Mosaic loss of chromosome Y or X", "data": {{
          "call": "{call}", "chrom": "chrY", "reason": "{reason}",
          "depth_ratio": 0.35, "depth_ratio_expected": 0.5,
          "loss_depth": 0.3, "loss_depth_low": 0.25, "loss_depth_high": 0.35}}}}}}}}"#
    )
}

fn strs(v: Option<&Value>) -> Vec<String> {
    match v {
        Some(Value::Array(a)) => a
            .iter()
            .map(|x| match x {
                Value::Str(s) => s.clone(),
                other => panic!("{other:?}"),
            })
            .collect(),
        other => panic!("{other:?}"),
    }
}

struct Card {
    facts: Vec<(String, String)>,
    lines: Vec<String>,
    attention: bool,
    findings: usize,
}

/// The "mosaic" card of the results page, and the page's finding count.
fn card(summary: &str) -> Card {
    let v = json::loads(summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Value::Object(root) = &out else {
        panic!("{out:?}")
    };
    let Some(Value::Array(findings)) = root.get("findings") else {
        panic!("no findings in {out:?}")
    };
    let Some(Value::Array(chapters)) = root.get("chapters") else {
        panic!("no chapters")
    };
    for ch in chapters {
        let Value::Object(ch) = ch else { continue };
        let Some(Value::Array(cards)) = ch.get("sections") else {
            continue;
        };
        for c in cards {
            let Value::Object(c) = c else { continue };
            if c.get("id") != Some(&Value::Str("mosaic".into())) {
                continue;
            }
            let Some(Value::Array(facts)) = c.get("facts") else {
                panic!("{c:?}")
            };
            return Card {
                facts: facts
                    .iter()
                    .map(|f| {
                        let f = strs(Some(f));
                        (f[0].clone(), f[1].clone())
                    })
                    .collect(),
                lines: strs(c.get("lines")),
                attention: c.get("attention") == Some(&Value::Bool(true)),
                findings: findings.len(),
            };
        }
    }
    panic!("no mosaic card in {out:?}")
}

#[test]
fn a_loss_withheld_for_contamination_is_no_loss_finding_on_the_live_card() {
    let c = card(&summary("not_estimated", WHY));
    assert_eq!(
        c.facts,
        vec![("chrY".to_owned(), "not estimated".to_owned())]
    );
    assert!(
        c.lines
            .iter()
            .any(|l| l.contains("possible contamination (FREEMIX 0.1200)")),
        "{:?}",
        c.lines
    );
    assert!(
        c.lines.iter().any(|l| l.starts_with(
            "From depth, if it is a loss of the Y: share of the cells 30.0% (95% range 25.0% to 35.0% from the spread within this sample)"
        )),
        "{:?}",
        c.lines
    );
    assert!(
        !c.lines
            .iter()
            .any(|l| l.contains("share of the cells that lost")),
        "{:?}",
        c.lines
    );
    assert!(!c.attention, "a withheld loss is not flagged");
    assert_eq!(c.findings, 0);
}

#[test]
fn a_detected_loss_keeps_its_estimate_and_flag() {
    let c = card(&summary("detected", "loss of the Y above 10%"));
    assert_eq!(c.facts, vec![("chrY".to_owned(), "detected".to_owned())]);
    assert!(
        c.lines.iter().any(
            |l| l.starts_with("From depth: estimated share of the cells that lost the Y 30.0%")
        ),
        "{:?}",
        c.lines
    );
    assert!(c.attention);
}
