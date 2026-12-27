//! Two ClinVar hits in one recessive gene that no assessment settles: what the
//! facts export says of each. Every call here is made up.

use std::path::{Path, PathBuf};

use og_facts::build::{Genome, build};
use og_facts::panels::Panels;
use pycompat::json::Value;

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

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// Category and summary of each fact for `gene`, from a summary with these
/// heterozygous hits. `more` holds further fields of the summary itself.
fn facts(name: &str, gene: &str, hits: &[(&str, u64)], more: &str) -> Vec<(String, String)> {
    let hits: Vec<String> = hits
        .iter()
        .map(|(chrom, pos)| {
            assert!(pos % 2 == 1, "odd positions have the reference base A");
            format!(
                r#"{{"stars":2,"chrom":"{chrom}","pos":{pos},"ref":"A","alt":"G","genotype":"het",
                "gene":"{gene}","significance":"Pathogenic","dp":35,"gq":60,"low_confidence":false}}"#
            )
        })
        .collect();
    let json = format!(
        r#"{{"schema_version":2,"sample":"{SAMPLE}","generated_utc":"2026-10-01 09:15 UTC",{more}
        "run":{{"declared_sex":"female"}},"manifest":[],"sections":{{
        "clinvar":{{"state":"ok","data":{{"count":{},"hits":[{}]}}}}}}}}"#,
        hits.len(),
        hits.join(",")
    );
    let root = std::env::temp_dir().join(format!(
        "og-facts-carrier-pairs-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    let dir = root.join(SAMPLE);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("summary.json"), json).unwrap();
    let panels = Panels::load(&repo().join("assets")).unwrap();
    let built = build(SAMPLE, &dir, &panels, &mut Bases).unwrap();
    std::fs::remove_dir_all(&root).unwrap();
    let Value::Array(all) = field(&built.doc, "facts") else {
        panic!("{name}: no facts")
    };
    all.iter()
        .filter(|f| text(f, "gene") == gene)
        .map(|f| {
            (
                text(f, "category").to_owned(),
                text(f, "summary").to_owned(),
            )
        })
        .collect()
}

const OFF: &str = r#""secondary_findings":false,"#;

/// MUTYH is on CPSR's panel, so the choice to leave out secondary findings
/// does not take the note on its pair away, as in the reports.
#[test]
fn a_mutyh_pair_says_so_with_secondary_findings_off_too() {
    let pair = [("chr1", 45_331_601), ("chr1", 45_331_605)];
    for (name, more) in [("on", ""), ("off", OFF)] {
        let found = facts(name, "MUTYH", &pair, more);
        assert_eq!(found.len(), 2, "{name}: {found:?}");
        for (category, summary) in &found {
            assert_eq!(category, "monogenic_pathogenic", "{name}: {summary}");
            assert!(
                summary.contains("More than one MUTYH variant"),
                "{name}: {summary}"
            );
        }
    }
    // A single hit with the choice off names no secondary-findings list.
    let one = facts("one", "MUTYH", &pair[..1], OFF);
    assert_eq!(one.len(), 1, "{one:?}");
    assert!(!one[0].1.contains("More than one"), "{one:?}");
    assert!(!one[0].1.contains("ACMG"), "{one:?}");
}
