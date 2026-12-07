//! The Lp(a) section's `risk_alleles` counts the G copies of rs10455872.
//! Zero is a genotype result: a called genotype with no G. When step 42
//! wrote no traits table, or the marker's row was not called, the count is
//! unknown and the field is null, as the marker's own row already says.
//!
//! Before the fix the section wrote 0 in both cases, so a script reading
//! summary.json saw no risk copies where the marker was never read.

use og_summary::collect::{Group, Input, collect};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

static N: AtomicUsize = AtomicUsize::new(0);

const TRAITS_HEAD: &str = "rsid\tgene\ttrait\tgenotype\tstatus\treading\tancestry\tnote\tpmids\n";

/// The Lp(a) section's data for a sample with step 46's table and, when
/// given, step 42's traits table.
fn lpa(traits: Option<&str>) -> Value {
    let n = N.fetch_add(1, Ordering::Relaxed);
    let d: PathBuf =
        std::env::temp_dir().join(format!("og-lpa-unread-{}-{n}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    let put = |rel: &str, body: &str| {
        let p = d.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(p, body).unwrap();
    };
    put(
        "S/lpa/S_lpa_kiv2.tsv",
        "metric\tvalue\nstatus\testimated\nkiv2_copies\t35\nci95_low\t30\nci95_high\t40\nclass\tlow\nmessage\tok\n",
    );
    if let Some(t) = traits {
        put("S/traits/S_traits.tsv", &format!("{TRAITS_HEAD}{t}"));
    }
    let input = Input {
        sample: "S".into(),
        sample_dir: d.join("S").to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    let v = collect(&input).unwrap().to_json();
    let _ = fs::remove_dir_all(&d);
    let mut at = &v;
    for k in ["sections", "lpa", "data"] {
        match at {
            Value::Object(o) => at = o.get(k).unwrap_or_else(|| panic!("no {k}: {v:?}")),
            _ => panic!("not an object: {at:?}"),
        }
    }
    at.clone()
}

fn risk(data: &Value) -> Value {
    match data {
        Value::Object(o) => o.get("risk_alleles").cloned().expect("risk_alleles"),
        _ => panic!("not an object: {data:?}"),
    }
}

#[test]
fn red_first_an_unread_marker_has_no_risk_allele_count() {
    // No traits table: step 42 did not run.
    assert_eq!(risk(&lpa(None)), Value::Null);
    // The marker's row is there but not called.
    let row = "rs10455872\tLPA\tLp(a)\t.\tnot_covered\t.\t.\t.\t.\n";
    assert_eq!(risk(&lpa(Some(row))), Value::Null);
    // A called genotype that is not two bases is not a count either.
    let row = "rs10455872\tLPA\tLp(a)\tA/<DEL>\tcalled\t.\t.\t.\t.\n";
    assert_eq!(risk(&lpa(Some(row))), Value::Null);
}

#[test]
fn a_called_genotype_keeps_its_count_zero_included() {
    for (gt, n) in [("A/A", 0), ("A/G", 1), ("G|G", 2)] {
        let row = format!("rs10455872\tLPA\tLp(a)\t{gt}\tcalled\t.\t.\t.\t.\n");
        assert_eq!(risk(&lpa(Some(&row))), Value::Int(n), "{gt}");
    }
}
