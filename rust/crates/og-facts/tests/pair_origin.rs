//! A pair on separate copies keeps what each of its variants says of its
//! origin. A change in a gene of blood clones can be inherited or acquired, and
//! an acquired one is no change on a second copy the person was born with. Every
//! call here is made up.

use std::path::{Path, PathBuf};

use og_facts::build::{Genome, build};
use og_facts::panels::Panels;
use pycompat::json::{Value, loads};

const SAMPLE: &str = "SYN-01";

struct Bases;

impl Genome for Bases {
    fn get(&mut self, _: &str, start: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((start..end)
            .map(|p| if p % 2 == 0 { b'A' } else { b'C' })
            .collect())
    }
}

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(o) => o.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn text<'a>(v: &'a Value, key: &str) -> &'a str {
    match field(v, key) {
        Value::Str(s) => s,
        _ => "",
    }
}

fn list<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    match field(v, key) {
        Value::Array(a) => a,
        _ => &[],
    }
}

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// The summary of the one fact of a MUTYH pair on separate copies whose hits
/// carry `more`.
fn pair_summary(name: &str, more: [&str; 2]) -> String {
    // Odd 1-based positions have the reference base A.
    let sites = [45_331_601_u64, 45_331_605];
    let keys = sites.map(|pos| format!("chr1:{pos} A>G"));
    let hits = [0, 1].map(|i| {
        format!(
            r#"{{"stars":2,"chrom":"chr1","pos":{},"ref":"A","alt":"G","genotype":"het","gene":"MUTYH",
            "significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false,
            "clinvar_condition":"Familial adenomatous polyposis 2"{}}}"#,
            sites[i], more[i]
        )
    });
    let rows = keys.each_ref().map(|key| {
        format!(
            r#"{{"gene":"MUTYH","variant":"{key}","genotype":"het","inheritance":"AR","dominant":"AD",
            "clinical_assessment":{{"version":8,"outcome":"trans","witness":["{}","{}"]}}}}"#,
            keys[0], keys[1]
        )
    });
    let json = format!(
        r#"{{"schema_version":2,"sample":"{SAMPLE}","generated_utc":"2026-10-01 09:15 UTC",
        "run":{{"declared_sex":"female"}},"manifest":[],"sections":{{
        "clinvar":{{"state":"ok","data":{{"count":2,"hits":[{}]}}}},
        "carrier":{{"state":"ok","data":{{"carriers":[],"hom_or_hemizygous":[{}]}}}}}}}}"#,
        hits.join(","),
        rows.join(",")
    );
    loads(&json).expect("valid summary");
    let root = std::env::temp_dir().join(format!(
        "og-facts-pair-origin-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    let dir = root.join(SAMPLE);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("summary.json"), json).unwrap();
    let panels = Panels::load(&repo().join("assets")).unwrap();
    let built = build(SAMPLE, &dir, &panels, &mut Bases).unwrap();
    std::fs::remove_dir_all(&root).unwrap();
    let found: Vec<&Value> = list(&built.doc, "facts")
        .iter()
        .filter(|f| text(f, "gene") == "MUTYH")
        .collect();
    assert_eq!(found.len(), 1, "{name}: one fact for the pair: {found:?}");
    assert_eq!(list(found[0], "variants").len(), 2, "{name}");
    let summary = text(found[0], "summary");
    assert!(summary.contains("separate copies"), "{name}: {summary}");
    summary.to_owned()
}

const UNRESOLVED: &str = "origin unresolved (inherited vs acquired blood clone)";
const LOW: &str =
    r#","origin_unresolved":true,"allele_fraction":0.12,"fraction_source":"DeepVariant AD""#;
const HALF: &str =
    r#","origin_unresolved":true,"allele_fraction":0.48,"fraction_source":"DeepVariant AD""#;

#[test]
fn a_pair_names_the_origin_of_each_variant() {
    let summary = pair_summary("each", [LOW, HALF]);
    for part in [
        "for variant 1: allele fraction 12.0% (DeepVariant AD), origin unresolved",
        "for variant 2: allele fraction 48.0% (DeepVariant AD), origin unresolved",
    ] {
        assert!(summary.contains(part), "{part}: {summary}");
    }
    assert_eq!(summary.matches(UNRESOLVED).count(), 2, "{summary}");
}

#[test]
fn a_pair_says_an_origin_that_is_the_same_once() {
    let summary = pair_summary("same", [LOW, LOW]);
    assert!(
        summary.contains("for both variants: allele fraction 12.0% (DeepVariant AD)"),
        "{summary}"
    );
    assert_eq!(summary.matches(UNRESOLVED).count(), 1, "{summary}");
}

#[test]
fn a_pair_names_only_the_variant_with_an_open_origin() {
    let summary = pair_summary("second", ["", HALF]);
    assert!(summary.contains("for variant 2: allele"), "{summary}");
    assert_eq!(summary.matches(UNRESOLVED).count(), 1, "{summary}");

    let none = pair_summary("none", ["", ""]);
    assert!(!none.contains("origin"), "{none}");
}
