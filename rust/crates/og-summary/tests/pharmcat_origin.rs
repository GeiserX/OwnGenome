//! A PharmCAT report step 07 wrote to `vcf/` stands for the calls there now, or is left out.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{CPIC, PYP, STARTED, Sample};
use og_pgx::origin::{LEFT_OUT, NOT_RECORDED, OTHER_CALLS};
use pycompat::json::Value;

const HAND: &str = "vcf/S.report.json";
const PIPELINE: &str = "pharmcat/S.report.json";

fn report(version: &str, call: &str) -> String {
    format!(
        r#"{{"pharmcatVersion":"{version}","genes":{{"CYP2C19":{{"callSource":"MATCHER","sourceDiplotypes":[{{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}}],"variants":[{{"chromosome":"chr10","position":94761900,"call":"{call}"}}]}}}}}}"#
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
    write_proof(&d, HAND, None);
    for (name, at) in [
        ("vcf/S.vcf.gz", 0),
        (HAND, 100),
        (CPIC, 200),
        ("cpic/S_cpic_recommendations.txt", 200),
        ("cpic/S_cpic.proof", 200),
    ] {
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
    write_proof(&d, PIPELINE, None);
    d.date("cpic/S_cpic_recommendations.txt", STARTED + 200);
    d.date("cpic/S_cpic.proof", STARTED + 200);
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

fn write_proof(d: &Sample, report: &str, comparison: Option<&str>) {
    let report_bytes = std::fs::read(d.path(report)).unwrap();
    let phen_bytes = std::fs::read(d.path(CPIC)).unwrap();
    let rec = b"Synthetic recommendations.\n";
    d.put(
        "cpic/S_cpic_recommendations.txt",
        "Synthetic recommendations.\n",
    );
    let comp_bytes = comparison.map(|c| std::fs::read(d.path(c)).unwrap());
    let proof = og_pgx::origin::format_cpic_proof(
        &report_bytes,
        &phen_bytes,
        rec,
        comp_bytes.as_deref(),
        false,
    );
    d.put("cpic/S_cpic.proof", proof);
    if let Ok(m) = std::fs::metadata(d.path(CPIC))
        && let Ok(t) = m.modified()
    {
        let _ = std::fs::File::options()
            .write(true)
            .open(d.path("cpic/S_cpic_recommendations.txt"))
            .and_then(|f| f.set_modified(t));
        let _ = std::fs::File::options()
            .write(true)
            .open(d.path("cpic/S_cpic.proof"))
            .and_then(|f| f.set_modified(t));
    }
}

/// The record step 27 leaves: which report its phenotype table is from.
fn step27(d: &Sample, report: &str) {
    use sha2::{Digest, Sha256};
    let row = |name: &str| {
        let bytes = std::fs::read(d.path(name)).unwrap();
        let sum: String = Sha256::digest(&bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        format!("{name}\t{}\t1\t{sum}\t{sum}\n", bytes.len())
    };
    d.put("cpic/S_cpic.run", row(report) + &row(CPIC));
    let comp = "pypgx/S_pharmcat_comparison.tsv";
    write_proof(d, report, d.path(comp).is_file().then_some(comp));
}

#[test]
fn beside_a_report_that_is_left_out_only_a_table_of_the_shown_report_counts() {
    let d = folder("step-27-again", "calls", &report("3.4.0", "C/T"));
    d.put(PIPELINE, report("3.2.0", "C/C"));
    d.date(PIPELINE, STARTED + 50);
    d.put(
        PYP,
        "Gene\tDiplotype\tPhenotype\nCYP2C19\t*1/*1\tNormal Metabolizer\n",
    );
    d.date(PYP, STARTED + 10);
    let comparison = "pypgx/S_pharmcat_comparison.tsv";
    d.put(comparison, "Gene\tMatch\nCYP2C19\tYes\n");
    // After the report that is left out, and between the two reports.
    for at_time in [200, 70] {
        d.date(CPIC, STARTED + at_time);
        d.date(comparison, STARTED + at_time);
        for (made_from, shown) in [(None, false), (Some(HAND), false), (Some(PIPELINE), true)] {
            match made_from {
                None => {
                    drop(std::fs::remove_file(d.path("cpic/S_cpic.run")));
                    drop(std::fs::remove_file(d.path("cpic/S_cpic.proof")));
                }
                Some(name) => step27(&d, name),
            }
            let s = d.collect();
            let what = format!("{made_from:?} at {at_time}");
            assert_eq!(
                section(&s, "pharmcat")[2].as_deref(),
                Some("3.2.0"),
                "{what}"
            );
            assert_eq!(
                section(&s, "cpic")[0].as_deref() == Some("ok"),
                shown,
                "{what}"
            );
            assert_eq!(
                section(&s, "cpic")[1]
                    .as_deref()
                    .is_some_and(|n| n.contains("Run step 27 again")),
                !shown,
                "{what}"
            );
            assert_eq!(section(&s, "pypgx")[0].as_deref(), Some("ok"), "{what}");
            let counts = at(&s, "sections.pypgx.data.comparison");
            assert_eq!(
                counts.is_some_and(|c| !matches!(c, Value::Null)),
                shown,
                "{what}"
            );
        }
    }
    // The record is of a table that is not there any more.
    d.put(
        CPIC,
        "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*2\tIntermediate Metabolizer\tnon-normal\n",
    );
    d.date(CPIC, STARTED + 200);
    assert_ne!(section(&d.collect(), "cpic")[0].as_deref(), Some("ok"));
}

/// The pipeline writes no record. Its tables are shown when no newer report is
/// left out: without a report in vcf/, and with an older one of other calls.
#[test]
fn the_pipelines_tables_need_no_record() {
    for (case, hand) in [("nextflow", false), ("nextflow-hand", true)] {
        let d = folder(case, "calls", &report("3.4.0", "C/T"));
        if !hand {
            std::fs::remove_file(d.path(HAND)).unwrap();
        }
        d.put(PIPELINE, report("3.2.0", "C/C"));
        d.put(
            PYP,
            "Gene\tDiplotype\tPhenotype\nCYP2C19\t*1/*1\tNormal Metabolizer\n",
        );
        let comparison = "pypgx/S_pharmcat_comparison.tsv";
        d.put(comparison, "Gene\tMatch\nCYP2C19\tYes\n");
        write_proof(&d, PIPELINE, Some(comparison));
        for (name, at) in [
            (PYP, 140),
            (PIPELINE, 150),
            (CPIC, 160),
            ("cpic/S_cpic_recommendations.txt", 160),
            ("cpic/S_cpic.proof", 160),
            (comparison, 160),
        ] {
            d.date(name, STARTED + at);
        }
        let s = d.collect();
        assert_eq!(
            section(&s, "pharmcat")[2].as_deref(),
            Some("3.2.0"),
            "{case}"
        );
        assert_eq!(section(&s, "cpic")[0].as_deref(), Some("ok"), "{case}");
        let counts = at(&s, "sections.pypgx.data.comparison");
        assert!(counts.is_some_and(|c| !matches!(c, Value::Null)), "{case}");
    }
}
