//! The live page's CPIC card shows step 27's pypgx warnings with their
//! caveat: a CYP2B6 or SLCO1B1 call gives its diplotype without pypgx
//! 0.26.0's legacy label, and a NUDT15 `*2` call reads Indeterminate as a
//! retired name, as the text and HTML reports show them. Synthetic summary.

use pycompat::json::{self, Value};

const WARNINGS: [&str; 2] = [
    "PharmCAT has no result for CYP2B6, but pypgx (step 32) called *6/*35 (phenotype not shown: legacy pypgx 0.26.0 label; look the diplotype up in CPIC's current table). The medications above do not cover CYP2B6.",
    "PharmCAT has no result for NUDT15, but pypgx (step 32) called *1/*2 (Indeterminate (NUDT15 *2 is a retired allele name; CPIC gives it no current phenotype)). The medications above do not cover NUDT15.",
];

/// The lines of the results page's CPIC card.
fn cpic_lines() -> Vec<String> {
    let warnings = WARNINGS
        .iter()
        .map(|w| format!("{w:?}"))
        .collect::<Vec<_>>()
        .join(", ");
    let summary = format!(
        r#"{{"databases": {{}}, "sections": {{"cpic": {{"state": "ok", "title": "CPIC recommendations",
        "data": {{"undocumented_checked": true, "parse_failed": false, "non_normal": 0, "ambiguous": 0, "not_called": 2,
        "genes": [{{"gene": "CYP2C19", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "status": "normal"}}],
        "warnings": [{warnings}]}}}}}}}}"#
    );
    let v = json::loads(&summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Value::Object(root) = &out else {
        panic!("{out:?}")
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
            if c.get("id") != Some(&Value::Str("cpic".into())) {
                continue;
            }
            let Some(Value::Array(lines)) = c.get("lines") else {
                panic!("{c:?}")
            };
            return lines
                .iter()
                .map(|l| match l {
                    Value::Str(s) => s.clone(),
                    other => panic!("{other:?}"),
                })
                .collect();
        }
    }
    panic!("no CPIC card in {out:?}")
}

#[test]
fn legacy_and_retired_pypgx_calls_keep_their_caveat_on_the_live_card() {
    let lines = cpic_lines();
    let has = |t: &str| lines.iter().any(|l| l.contains(t));
    assert!(
        has(
            "WARNING: PharmCAT has no result for CYP2B6, but pypgx (step 32) called *6/*35 (phenotype not shown: legacy pypgx 0.26.0 label"
        ),
        "{lines:?}"
    );
    assert!(
        has("called *1/*2 (Indeterminate (NUDT15 *2 is a retired allele name"),
        "{lines:?}"
    );
    assert!(!has("Poor Metabolizer"), "{lines:?}");
}
