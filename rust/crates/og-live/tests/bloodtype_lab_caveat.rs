//! The predicted blood groups are not for transfusion, transplant or
//! pregnancy (anti-D) decisions. `og bloodtype report` says so on its
//! header line (`og_bloodtype::LAB_TYPE_CAVEAT`); the live site shows the
//! same groups on the results page's blood group card and in the family
//! page's side-by-side table, so both carry that caveat word for word.
//! Synthetic summaries.

use std::collections::HashMap;

use og_bloodtype::LAB_TYPE_CAVEAT;
use og_live::family::side_by_side;
use pycompat::json::{self, Value};

const BLOODTYPE: &str = r#"{"state": "ok", "title": "Blood Groups", "data": {"abo": "O", "rhd": "D+",
    "systems": [{"system": "ABO", "phenotype": "O", "genotype": "O.01/O.01", "confidence": "high", "note": ""},
    {"system": "RhD", "phenotype": "D+", "genotype": "RHD/RHD", "confidence": "high", "note": ""},
    {"system": "Kell", "phenotype": "K-k+", "genotype": "KEL*02/KEL*02", "confidence": "high", "note": ""}]}}"#;

fn get<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(o) => o.get(k),
        _ => None,
    }
}

fn texts(v: Option<&Value>) -> Vec<String> {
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

/// The caveats of the results page's blood group card.
fn card_caveats(summary: &str) -> Vec<String> {
    let v = json::loads(summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Some(Value::Array(chapters)) = get(&out, "chapters") else {
        panic!("no chapters in {out:?}")
    };
    for ch in chapters {
        let Some(Value::Array(cards)) = get(ch, "sections") else {
            continue;
        };
        for card in cards {
            if texts(get(card, "keys")).iter().any(|k| k == "bloodtype") {
                return texts(get(card, "caveat"));
            }
        }
    }
    panic!("no blood group card in {out:?}")
}

#[test]
fn the_results_card_says_the_groups_are_not_for_transfusion_decisions() {
    let summary = format!(r#"{{"databases": {{}}, "sections": {{"bloodtype": {BLOODTYPE}}}}}"#);
    let caveats = card_caveats(&summary);
    assert!(
        caveats.iter().any(|c| c.contains(LAB_TYPE_CAVEAT)),
        "the blood group card carries the caveat word for word: {caveats:?}"
    );
}

#[test]
fn the_family_table_says_it_under_the_blood_groups_only() {
    let with = json::loads(&format!(r#"{{"sections": {{"bloodtype": {BLOODTYPE}}}}}"#)).unwrap();
    let without = json::loads(r#"{"sections": {}}"#).unwrap();
    let names = vec!["DEMO-A".to_owned(), "DEMO-B".to_owned()];
    let table = side_by_side(
        &names,
        &HashMap::from([
            ("DEMO-A".to_owned(), Some(with)),
            ("DEMO-B".to_owned(), Some(without.clone())),
        ]),
    );
    let Some(Value::Array(rows)) = get(&table, "rows") else {
        panic!("{table:?}")
    };
    assert!(
        rows.iter()
            .any(|r| matches!(get(r, "group"), Some(Value::Str(g)) if g == "Blood groups")),
        "control: the table has blood group rows: {table:?}"
    );
    match get(&table, "caveat") {
        Some(Value::Str(c)) => assert!(
            c.contains(LAB_TYPE_CAVEAT),
            "the family table's blood group caveat holds it word for word: {c:?}"
        ),
        other => panic!("the family table with blood groups has a caveat: {other:?}"),
    }
    let none = side_by_side(
        &names,
        &HashMap::from([
            ("DEMO-A".to_owned(), Some(without.clone())),
            ("DEMO-B".to_owned(), Some(without)),
        ]),
    );
    assert!(
        get(&none, "caveat").is_none(),
        "no blood group caveat without blood groups: {none:?}"
    );
}

#[test]
fn the_report_note_holds_the_step_caveat_word_for_word() {
    // og-render does not depend on og-bloodtype, so its note holds a copy.
    assert!(
        og_render::notes::BLOODTYPE_NOTE.contains(LAB_TYPE_CAVEAT),
        "{}",
        og_render::notes::BLOODTYPE_NOTE
    );
}
