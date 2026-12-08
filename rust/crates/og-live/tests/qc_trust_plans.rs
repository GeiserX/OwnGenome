//! The live sex-mismatch and same-person findings say what to do for their
//! own cause.
//!
//! Every Trust finding used to get the level's plan, which ends "Check the
//! sample's label and the run's inputs, then run it again." A rerun of the
//! same input gives the same sex mismatch, and a real sex-chromosome
//! difference needs a karyotype or a chromosomal microarray. A rerun does not
//! help a duplicate, a resequenced sample or an identical twin either. Other
//! Trust findings keep the level's plan.

#[path = "port_live_server_util.rs"]
mod util;

use pycompat::json::{Value, loads};
use std::fs;
use util::Work;

const LEVEL_RERUN: &str = "Check the sample's label and the run's inputs, then run it again.";

fn findings(work: &Work, summary: &str) -> Vec<Value> {
    let path = work.dir.join("summary.json");
    fs::write(&path, summary).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(
        og_live::results::cli(&[path.to_str().unwrap().to_owned()], &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    let doc = loads(&String::from_utf8(out).unwrap()).unwrap();
    let Value::Object(fields) = doc else {
        panic!("expected an object");
    };
    let Some(Value::Array(found)) = fields.get("findings") else {
        panic!("no findings");
    };
    found.clone()
}

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    let Value::Object(fields) = v else {
        panic!("expected an object with {key}");
    };
    fields.get(key).unwrap_or_else(|| panic!("missing {key}"))
}

fn plan_of(found: &[Value], title_start: &str) -> Vec<String> {
    let f = found
        .iter()
        .find(|f| matches!(field(f, "title"), Value::Str(t) if t.starts_with(title_start)))
        .unwrap_or_else(|| panic!("no finding {title_start}: {found:?}"));
    let Value::Array(steps) = field(f, "plan") else {
        panic!("no plan");
    };
    steps
        .iter()
        .map(|s| match s {
            Value::Str(s) => s.clone(),
            other => panic!("a step that is not text: {other:?}"),
        })
        .collect()
}

#[test]
fn sex_mismatch_points_to_a_karyotype_and_same_person_does_not_ask_for_a_rerun() {
    let work = Work::new("qc-trust-plans");
    let found = findings(
        &work,
        r#"{"sample":"S","run":{"declared_sex":"female"},"sections":{
        "sample_qc":{"state":"ok","data":{"sex_check":"mismatch","declared_sex":"female",
            "inferred_sex":"male","contamination":"warn","freemix":0.05,
            "identity":"checked","same_person_as":"S2 (0.99)"}}}}"#,
    );

    let sex = plan_of(&found, "Declared and measured sex differ");
    assert!(
        sex.iter()
            .any(|s| s.contains("ask a doctor about a karyotype or a chromosomal microarray")),
        "{sex:?}"
    );
    assert!(!sex.iter().any(|s| s == LEVEL_RERUN), "{sex:?}");

    let same = plan_of(&found, "The same person as");
    assert!(
        same.iter().any(|s| s.contains("identical twin")),
        "{same:?}"
    );
    assert!(
        same.iter()
            .any(|s| s == "Run it again only if an input was wrong."),
        "{same:?}"
    );
    assert!(!same.iter().any(|s| s == LEVEL_RERUN), "{same:?}");

    // Another Trust finding keeps the level's plan.
    let mixed = plan_of(&found, "Another person's DNA may be mixed in");
    assert!(mixed.iter().any(|s| s == LEVEL_RERUN), "{mixed:?}");
}
