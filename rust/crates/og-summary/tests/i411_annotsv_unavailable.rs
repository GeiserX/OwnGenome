//! An absent AnnotSV classification is no screen: step 05's class 4-5 count
//! is not 0 when AnnotSV wrote no classified table.
//!
//! Step 05 and the ANNOTSV module write `<sample>_annotsv_status.tsv`
//! (bin/annotsv-status): `classified`, `no_input` or `unavailable`, with the
//! input and unannotated SV counts. Before this, an empty checked table, or
//! the header-only table og sv postfilter wrote when AnnotSV produced no
//! table, collected as `count: 0`, and both reports said "Class 4-5 SVs: 0"
//! under a "Complete" badge. Now the status decides: `unavailable`, or an
//! empty (0-byte) checked table without a status saying AnnotSV classified
//! the SVs, gives `count: null` and an `unavailable` reason; a classified
//! zero stays 0.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");
const HEADER: &str = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!(
            "og-annotsv-unavailable-{}-{tag}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn put(&self, rel: &str, body: &str) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or(&Value::Null),
        _ => panic!("not an object: {v:?}"),
    }
}

/// The annotsv section's data for a sample folder holding `checked` and,
/// when given, `status` (its data row).
fn annotsv(tag: &str, checked: &str, status: Option<&str>) -> Value {
    let d = Dir::new(tag);
    d.put("annotsv/S_sv_class4_5_checked.tsv", checked);
    if let Some(row) = status {
        // a five-column row is today's status, with classified_svs
        let head = if row.split('\t').count() == 5 {
            "status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs"
        } else {
            "status\tinput_svs\tannotated_svs\tunannotated_svs"
        };
        d.put("annotsv/S_annotsv_status.tsv", &format!("{head}\n{row}\n"));
    }
    let summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.0.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::C,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let section = field(field(&summary, "sections"), "annotsv");
    assert_eq!(
        field(section, "state"),
        &Value::Str("ok".into()),
        "{section:?}"
    );
    field(section, "data").clone()
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => panic!("not a string: {v:?}"),
    }
}

#[test]
fn red_first_an_empty_checked_table_without_a_status_is_unavailable() {
    // A 0-byte checked table and no status: nothing says AnnotSV classified
    // anything, so the count is not 0.
    let data = annotsv("empty", "", None);
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification table"
    );
}

#[test]
fn a_status_of_unavailable_wins_over_an_empty_table() {
    // AnnotSV wrote no table for 12 input SVs; og sv postfilter's header
    // alone is no screen either.
    let data = annotsv("unavailable", HEADER, Some("unavailable\t12\t0\t12"));
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 12 SVs"
    );
    assert_eq!(field(&data, "input_svs"), &Value::Int(12));
    assert_eq!(field(&data, "unannotated_svs"), &Value::Int(12));
    assert_eq!(text(field(&data, "annotsv_status")), "unavailable");
    assert_eq!(field(&data, "rows"), &Value::Array(Vec::new()));
}

#[test]
fn a_classified_zero_stays_zero() {
    for (tag, checked, status) in [
        ("classified", HEADER, Some("classified\t12\t10\t2")),
        ("no-input", "", Some("no_input\t0\t0\t0")),
        // A header-only table from a run before the status file: as before.
        ("legacy", HEADER, None),
    ] {
        let data = annotsv(tag, checked, status);
        assert_eq!(field(&data, "count"), &Value::Int(0), "{tag}: {data:?}");
        assert_eq!(field(&data, "unavailable"), &Value::Null, "{tag}");
    }
    let data = annotsv("classified-counts", HEADER, Some("classified\t12\t10\t2"));
    assert_eq!(field(&data, "input_svs"), &Value::Int(12));
    assert_eq!(field(&data, "unannotated_svs"), &Value::Int(2));
}

#[test]
fn full_rows_without_a_class_are_no_classification() {
    // AnnotSV annotated the one inversion it was given but could not rank
    // it (ACMG_class NA): bin/annotsv-status says unavailable, and the
    // reason says the SV was annotated without a class.
    let data = annotsv("unranked", "", Some("unavailable\t1\t1\t0\t0"));
    assert_eq!(field(&data, "count"), &Value::Null, "{data:?}");
    assert_eq!(
        text(field(&data, "unavailable")),
        "AnnotSV produced no classification of 1 SVs: it annotated 1 but gave none a class"
    );
    assert_eq!(field(&data, "classified_svs"), &Value::Int(0));
}

#[test]
fn a_mixed_run_keeps_its_count_and_how_many_have_a_class() {
    // 5 SVs: 2 with a class, 2 annotated with ACMG_class NA, 1 unannotated.
    let data = annotsv("mixed", HEADER, Some("classified\t5\t4\t1\t2"));
    assert_eq!(field(&data, "count"), &Value::Int(0), "{data:?}");
    assert_eq!(field(&data, "unavailable"), &Value::Null);
    assert_eq!(field(&data, "classified_svs"), &Value::Int(2));
    assert_eq!(field(&data, "input_svs"), &Value::Int(5));
    assert_eq!(field(&data, "unannotated_svs"), &Value::Int(1));
}
