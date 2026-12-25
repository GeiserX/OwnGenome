//! A shallow genome says so on the live site.
//!
//! Below 15x mean depth small-variant calls lose accuracy
//! (docs/16b-mosdepth.md), so a negative small-variant result is weaker.
//! The site used to list the depth as a plain fact and lead with "No
//! finding in what these steps assessed is marked to act on" at any depth.
//! Now a low depth raises a Trust finding, flags the QC card, and the lead
//! says what it means whether or not a finding is one to act on. An exome's mean
//! in the summary is its on-target mean, so a 60x exome raises nothing.

mod util;

use pycompat::json::{Value, loads};
use std::fs;
use util::Work;

const CAVEAT: &str = "small-variant calls are less accurate, so a negative small-variant result is weaker. Callable coverage was not measured: gene callability (step 16b) gave no result.";

fn results(work: &Work, summary: &str, flags: &[&str]) -> Value {
    let path = work.dir.join("summary.json");
    fs::write(&path, summary).unwrap();
    let mut args = vec![path.to_str().unwrap().to_owned()];
    args.extend(flags.iter().map(|arg| (*arg).to_owned()));
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(
        og_live::results::cli(&args, &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    loads(&String::from_utf8(out).unwrap()).unwrap()
}

fn field<'a>(doc: &'a Value, key: &str) -> &'a Value {
    let Value::Object(fields) = doc else {
        panic!("expected an object with {key}");
    };
    fields
        .get(key)
        .unwrap_or_else(|| panic!("missing {key} in {doc:?}"))
}

fn list(doc: &Value) -> &[Value] {
    let Value::Array(items) = doc else {
        panic!("expected an array, got {doc:?}");
    };
    items
}

fn text(doc: &Value) -> &str {
    let Value::Str(s) = doc else {
        panic!("expected text, got {doc:?}");
    };
    s
}

fn qc_card(doc: &Value) -> &Value {
    list(field(doc, "chapters"))
        .iter()
        .flat_map(|chapter| list(field(chapter, "sections")))
        .find(|card| text(field(card, "id")) == "qc")
        .expect("a qc card")
}

fn low_depth_findings(doc: &Value) -> Vec<&Value> {
    list(field(doc, "findings"))
        .iter()
        .filter(|f| text(field(f, "title")).contains("is under 15x"))
        .collect()
}

/// A run with an empty ClinVar screen, the coverage given, and optionally
/// one pathogenic CPSR call.
fn run(coverage: &str, act: bool) -> String {
    let cpsr = if act {
        r#""cpsr":{"state":"ok","data":{"plp":[{"gene":"GENEA","variant":"c.100del",
            "final":"Pathogenic","clinvar":"Pathogenic"}]}},"#
    } else {
        ""
    };
    format!(
        r#"{{"sample":"S","sections":{{{cpsr}
        "clinvar":{{"state":"ok","data":{{"hits":[],"count":0}}}},
        "sample_qc":{{"state":"ok","data":{{"contamination":"ok","sex_check":"ok","freemix":0.001}}}},
        "coverage":{{"state":"ok","data":{coverage}}}}}}}"#
    )
}

#[test]
fn a_shallow_genome_raises_a_trust_finding_and_qualifies_the_lead() {
    let work = Work::new("qc-low-depth");
    for act in [false, true] {
        let summary = run(r#"{"mean_depth":8.0}"#, act);
        let doc = results(&work, &summary, &[]);
        let found = low_depth_findings(&doc);
        assert_eq!(found.len(), 1, "{:?}", field(&doc, "findings"));
        assert_eq!(text(field(found[0], "level")), "trust");
        assert_eq!(
            text(field(found[0], "title")),
            "Mean depth 8.0x is under 15x"
        );
        let card = qc_card(&doc);
        assert_eq!(field(card, "attention"), &Value::Bool(true));
        let facts = list(field(card, "facts"));
        assert!(
            facts.iter().any(|f| {
                let row = list(f);
                text(&row[0]) == "Mean depth" && text(&row[1]).starts_with("8.0x (under 15x")
            }),
            "{facts:?}"
        );

        let overview = results(&work, &summary, &["--overview"]);
        let lead = text(field(&overview, "lead"));
        assert!(
            lead.starts_with("Read the data-quality section first: Mean depth 8.0x is under 15x."),
            "{lead}"
        );
        assert!(
            lead.contains(&format!("At a mean depth of 8.0×, under 15×, {CAVEAT}")),
            "act={act}: {lead}"
        );
        let closed = text(field(&overview, "lead_closed"));
        assert!(closed.contains(CAVEAT), "act={act}: {closed}");
    }
}

#[test]
fn a_30x_genome_and_a_60x_exome_keep_todays_lead() {
    let work = Work::new("qc-enough-depth");
    for coverage in [
        r#"{"mean_depth":30.0}"#,
        r#"{"mean_depth":60.0,"on_target":true}"#,
        r#"{"mean_depth":15.0}"#,
    ] {
        let summary = run(coverage, false);
        let doc = results(&work, &summary, &[]);
        assert!(low_depth_findings(&doc).is_empty(), "{coverage}");
        assert_eq!(field(qc_card(&doc), "attention"), &Value::Bool(false));
        let overview = results(&work, &summary, &["--overview"]);
        let lead = text(field(&overview, "lead"));
        assert!(
            lead.starts_with(
                "No finding in what these steps assessed is marked to act on; sections 8 and 9 say what they do not see. Mean "
            ),
            "{lead}"
        );
        assert!(!lead.contains(CAVEAT), "{lead}");
    }
}

/// An exome's finding and lead name its mean as the on-target mean.
#[test]
fn a_shallow_exome_names_its_on_target_mean() {
    let work = Work::new("qc-low-depth-exome");
    let summary = run(r#"{"mean_depth":8.0,"on_target":true}"#, false);
    let doc = results(&work, &summary, &[]);
    let found = low_depth_findings(&doc);
    assert_eq!(found.len(), 1, "{:?}", field(&doc, "findings"));
    assert_eq!(
        text(field(found[0], "title")),
        "Mean on-target depth (exome capture) 8.0x is under 15x"
    );
    let overview = results(&work, &summary, &["--overview"]);
    let lead = text(field(&overview, "lead"));
    assert!(
        lead.contains(&format!(
            "At a mean on-target depth of 8.0×, under 15×, {CAVEAT}"
        )),
        "{lead}"
    );
}

/// A mean just under 15 reads under it in the finding, the card and the lead.
#[test]
fn a_mean_just_under_the_limit_does_not_read_as_the_limit() {
    let work = Work::new("qc-just-under");
    for (mean, shown) in [("14.96", "14.9"), ("9.96", "9.9")] {
        let summary = run(&format!(r#"{{"mean_depth":{mean}}}"#), false);
        let doc = results(&work, &summary, &[]);
        let found = low_depth_findings(&doc);
        assert_eq!(
            text(field(found[0], "title")),
            format!("Mean depth {shown}x is under 15x")
        );
        let facts = list(field(qc_card(&doc), "facts"));
        assert!(
            facts
                .iter()
                .any(|f| text(&list(f)[1]).starts_with(&format!("{shown}x (under 15x"))),
            "{facts:?}"
        );
        let overview = results(&work, &summary, &["--overview"]);
        let lead = text(field(&overview, "lead"));
        assert!(
            lead.contains(&format!("At a mean depth of {shown}×, under 15×")),
            "{lead}"
        );
    }
}
