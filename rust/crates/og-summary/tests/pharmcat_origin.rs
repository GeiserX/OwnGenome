//! A PharmCAT report step 07 wrote to `vcf/` stands for the calls there now, or is left out.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{CPIC, STARTED, Sample};
use og_pgx::origin::{LEFT_OUT, NOT_RECORDED, OTHER_CALLS};
use pycompat::json::Value;

const HAND: &str = "vcf/S.report.json";
const PIPELINE: &str = "pharmcat/S.report.json";

fn report(version: &str, call: &str) -> String {
    format!(
        r#"{{"pharmcatVersion":"{version}","genes":{{"CYP2C19":{{"variants":[{{"chromosome":"chr10","position":94761900,"call":"{call}"}}]}}}}}}"#
    )
}

/// A folder with calls in vcf/, a report beside them and its CPIC table.
fn folder(case: &str, calls: &str, hand: &str) -> Sample {
    let d = Sample::new(case, "S");
    d.put("vcf/S.vcf.gz", calls);
    d.put(HAND, hand);
    d.put(
        CPIC,
        "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n",
    );
    for (name, at) in [("vcf/S.vcf.gz", 0), (HAND, 100), (CPIC, 200)] {
        d.date(name, STARTED + at);
    }
    d
}

/// The record step 07 leaves: `calls` and `report` as they were then.
fn record(d: &Sample, calls: &str, report: &str) {
    let row = |kind: &str, name: &str, bytes: &str| {
        use sha2::{Digest, Sha256};
        let sum: String = Sha256::digest(bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        format!("{kind}\t{name}\t{}\t{sum}\t{sum}\n", bytes.len())
    };
    d.put(
        "vcf/S.pharmcat_run.tsv",
        row("vcf", "S.vcf.gz", calls) + &row("report", "S.report.json", report),
    );
}

fn at<'a>(summary: &'a Value, path: &str) -> Option<&'a Value> {
    path.split('.').try_fold(summary, |v, key| match v {
        Value::Object(m) => m.get(key),
        _ => None,
    })
}

fn section(summary: &Value, key: &str) -> [Option<String>; 4] {
    ["state", "note", "data.version", "data.origin"].map(|f| {
        match at(summary, &format!("sections.{key}.{f}")) {
            Some(Value::Str(s)) => Some(s.clone()),
            _ => None,
        }
    })
}

#[test]
fn the_record_decides_whether_a_report_in_vcf_is_shown() {
    let hand = report("3.4.0", "C/C");
    let d = folder("same", "calls A", &hand);
    record(&d, "calls A", &hand);
    let s = d.collect();
    let [state, _, version, origin] = section(&s, "pharmcat");
    assert_eq!(
        (state.as_deref(), version.as_deref(), origin),
        (Some("ok"), Some("3.4.0"), None)
    );

    // The calls are other ones now, with an old time, as mv leaves them.
    let d = folder("other", "calls B", &hand);
    record(&d, "calls A", &hand);
    let s = d.collect();
    for key in ["pharmcat", "cpic"] {
        let [state, note, version, _] = section(&s, key);
        assert_ne!(state.as_deref(), Some("ok"), "{key}");
        assert!(note.is_some_and(|n| n.contains(OTHER_CALLS)), "{key}");
        assert_eq!(version, None, "{key}");
    }
}

#[test]
fn without_a_record_the_calls_in_both_reports_are_compared() {
    let hand = report("3.4.0", "C/T");
    for (case, pipeline, version, origin) in [
        ("differs", "C/C", "3.2.0", Some(LEFT_OUT)),
        ("agrees", "T|C", "3.4.0", None),
    ] {
        let d = folder(case, "calls", &hand);
        d.put(PIPELINE, report("3.2.0", pipeline));
        d.date(PIPELINE, STARTED + 50);
        let s = d.collect();
        let [state, _, v, o] = section(&s, "pharmcat");
        assert_eq!(state.as_deref(), Some("ok"), "{case}");
        assert_eq!(
            (v.as_deref(), o.as_deref()),
            (Some(version), origin),
            "{case}"
        );
        // The CPIC table was made after the report that is left out, from it.
        let ok = section(&s, "cpic")[0].as_deref() == Some("ok");
        assert_eq!(ok, origin.is_none(), "{case}");
    }
}

#[test]
fn a_pipeline_table_newer_than_the_hand_made_report_stays() {
    let d = folder("pipeline-newer", "calls", &report("3.4.0", "C/T"));
    d.put(PIPELINE, report("3.2.0", "C/C"));
    d.date(PIPELINE, STARTED + 150);
    let s = d.collect();
    let [state, _, version, origin] = section(&s, "pharmcat");
    assert_eq!(
        (state.as_deref(), version.as_deref(), origin),
        (Some("ok"), Some("3.2.0"), None)
    );
    assert_eq!(section(&s, "cpic")[0].as_deref(), Some("ok"));
}

#[test]
fn a_report_nothing_says_the_origin_of_is_shown_with_that_note() {
    let d = folder("unknown", "calls", &report("3.4.0", "C/T"));
    let s = d.collect();
    let [state, _, version, origin] = section(&s, "pharmcat");
    assert_eq!(
        (state.as_deref(), version.as_deref(), origin.as_deref()),
        (Some("ok"), Some("3.4.0"), Some(NOT_RECORDED))
    );
}
