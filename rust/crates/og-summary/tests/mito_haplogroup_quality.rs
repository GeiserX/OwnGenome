//! HaploGrep's extended report gives each sample a Quality: how well its
//! variants fit the branch (a Kulczynski score from 0 to 1). The collector
//! kept only the haplogroup, so a weak fit read like a strong one. It now
//! keeps the Quality, and leaves it out when the report has none.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

fn collect(tag: &str, report: &str) -> Value {
    let d = std::env::temp_dir().join(format!("og-mito-quality-{}-{tag}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("mito")).unwrap();
    fs::write(d.join("mito/S_haplogroup.txt"), report).unwrap();
    let v = post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let _ = fs::remove_dir_all(&d);
    v
}

fn at<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k),
        _ => None,
    })
}

#[test]
fn red_first_the_quality_reaches_the_summary() {
    let v = collect(
        "q",
        "\"SampleID\"\t\"Haplogroup\"\t\"Rank\"\t\"Quality\"\n\"S\"\t\"H1a\"\t\"1\"\t\"0.8512\"\n",
    );
    let data = &["sections", "haplogroup", "data"];
    let q = at(&v, &[data, &["quality"][..]].concat());
    assert_eq!(q, Some(&Value::Str("0.8512".into())), "{v:?}");
}

#[test]
fn a_report_without_quality_has_none() {
    let v = collect(
        "noq",
        "\"SampleID\"\t\"Haplogroup\"\t\"Rank\"\n\"S\"\t\"H1a\"\t\"0.95\"\n",
    );
    let h = at(&v, &["sections", "haplogroup", "data", "haplogroup"]);
    assert_eq!(h, Some(&Value::Str("H1a".into())), "{v:?}");
    assert_eq!(at(&v, &["sections", "haplogroup", "data", "quality"]), None);
}
