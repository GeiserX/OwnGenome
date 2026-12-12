//! The live ClinVar finding carries step 06's neighbour caveat: a called
//! variant a few bases away that may share the hit's copy.

use og_live::results::build;
use pycompat::json::{Value, loads};

/// Step 06's neighbour note on the synthetic hit chr22:30000210 C>T
/// (SYNTH2) with a called C>G one base away in the same gene; the same
/// hit and neighbour as the og-clinvar, og-render and og-facts regressions.
const NEIGHBOUR: &str = "a called variant chr22:30000211 C>G sits 1 bp away (phase unknown, in the hit's gene); no ClinVar record of the combined change matched, and it may alter the same codon or reading frame, so this single-record classification may not apply";

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(map) => map.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

/// The one live finding of a summary holding the synthetic hit, with
/// `extra` fields added to it.
fn finding(extra: &str) -> Value {
    let summary = format!(
        r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
            "chrom":"chr22","pos":30000210,"ref":"C","alt":"T","genotype":"het",
            "gene":"SYNTH2","significance":"Pathogenic","stars":1,"dp":35,"gq":60,
            "low_confidence":false{extra}}}]}}}}}}}}"#
    );
    let doc = build("S", &loads(&summary).expect("summary"), None).expect("build");
    let found = list(field(&doc, "findings"));
    let [one] = found else { panic!("{found:?}") };
    one.clone()
}

fn evidence(f: &Value) -> Vec<(String, String)> {
    list(field(f, "evidence"))
        .iter()
        .map(|r| {
            let r = list(r);
            (text(&r[0]).to_owned(), text(&r[1]).to_owned())
        })
        .collect()
}

#[test]
fn the_live_clinvar_finding_names_a_called_neighbour() {
    let plain = finding("");
    assert!(
        !evidence(&plain).iter().any(|(k, _)| k == "Nearby call"),
        "{plain:?}"
    );
    assert!(!format!("{plain:?}").contains("a few bases away"));
    let f = finding(&format!(
        r#","combined_allele":"{NEIGHBOUR}","neighbour":"{NEIGHBOUR}""#
    ));
    assert!(
        evidence(&f)
            .iter()
            .any(|(k, v)| k == "Nearby call" && v == NEIGHBOUR),
        "{f:?}"
    );
    assert!(
        format!("{f:?}").contains(
            "A called variant a few bases away may sit on the same copy and change the same codon or reading frame"
        ),
        "{f:?}"
    );
}

fn carrier_doc(merged: bool) -> Value {
    let other = if merged {
        r#","clinvar":{"state":"ok","data":{"count":1,"hits":[{"gene":"SYNTH2","chrom":"chr22","pos":30000210,"ref":"C","alt":"T","genotype":"het","significance":"Pathogenic","stars":1}]}}"#
    } else {
        ""
    };
    let summary = format!(
        r#"{{"sections":{{"carrier":{{"state":"ok","data":{{"carriers":[{{
        "gene":"SYNTH2","variant":"chr22:30000210 C>T","genotype":"het",
        "condition":"Synthetic","inheritance":"AR","significance":"Pathogenic","stars":1,
        "neighbour":"{NEIGHBOUR}"}}]}}}}{other}}}}}"#
    );
    build("S", &loads(&summary).unwrap(), None).unwrap()
}

#[test]
fn carrier_table_keeps_the_neighbour_with_and_without_clinvar() {
    for merged in [false, true] {
        let doc = carrier_doc(merged);
        let card = list(field(&doc, "chapters"))
            .iter()
            .flat_map(|chapter| list(field(chapter, "sections")))
            .find(|c| text(field(c, "id")) == "carrier-list")
            .unwrap();
        let row = &list(field(field(card, "table"), "rows"))[0];
        assert_eq!(text(&list(row)[3]), "Pathogenic");
        assert!(text(list(row).last().unwrap()).contains(NEIGHBOUR));
    }
}

#[test]
fn carrier_finding_keeps_the_neighbour_even_after_merging() {
    for merged in [false, true] {
        let doc = carrier_doc(merged);
        let found = list(field(&doc, "findings"));
        assert_eq!(found.len(), 1);
        assert_eq!(
            evidence(&found[0])
                .iter()
                .filter(|(k, v)| k == "Nearby call" && v == NEIGHBOUR)
                .count(),
            1
        );
    }
}
