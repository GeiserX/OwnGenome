//! Step 43's "Analysed" line gave the span from the first to the last site
//! read on each chromosome, which cannot tell a dense scan from a sparse
//! one that reads 0% because no tract could reach 50 kb. The table has the
//! sites read; the summary now keeps them.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

fn collect(tag: &str, sites: Option<&str>) -> Value {
    let d = std::env::temp_dir().join(format!("og-archaic-sites-{}-{tag}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("archaic")).unwrap();
    let mut t = String::from(
        "key\tvalue\nsample\tS\npopulation\tALL\nanalysed_bp\t79800002\nanalysed_chromosomes\t2\n",
    );
    if let Some(n) = sites {
        t += &format!("analysed_sites\t{n}\n");
    }
    t += "neanderthal_segments\t0\nneanderthal_bp\t0\nneanderthal_percent\t0.00\n\
          denisovan_segments\t0\ndenisovan_bp\t0\ndenisovan_percent\t0.00\n";
    fs::write(d.join("archaic/S_archaic.tsv"), t).unwrap();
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
fn red_first_the_sites_read_reach_the_summary() {
    let v = collect("n", Some("5500"));
    assert_eq!(
        at(&v, &["sections", "archaic", "data", "analysed_sites"]),
        Some(&Value::Int(5500)),
        "{v:?}"
    );
}

#[test]
fn an_older_table_without_the_column_still_reads() {
    let v = collect("old", None);
    assert_eq!(
        at(&v, &["sections", "archaic", "data", "analysed_bp"]),
        Some(&Value::Int(79_800_002)),
        "{v:?}"
    );
    assert_eq!(
        at(&v, &["sections", "archaic", "data", "analysed_sites"]),
        None
    );
}
