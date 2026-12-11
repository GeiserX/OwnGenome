//! The live site's ClinVar card and home line make no penetrance claim from
//! a hit's frequency: a homozygous CFTR F508del at gnomAD AF 0.013 is a
//! severe recessive genotype, so its frequency cell names the inheritance
//! to check, and the card's caveat and the home line ask to read the
//! condition's prevalence, penetrance and inheritance. A hit with no
//! frequency still reads "unknown". Synthetic summaries.

use og_live::state;
use og_render::model::Summary;
use og_render::notes::CLINVAR_FREQ_NOTE;
use pycompat::json::{self, Value};

const SECTION: &str = r#"{"state": "ok", "title": "ClinVar", "data": {"count": 2,
    "by_stars": {"4": 1, "3": 0, "2": 0, "1": 1, "0": 0},
    "hits": [
      {"gene": "CFTR", "chrom": "chr7", "pos": 117559590, "ref": "ATCT", "alt": "A",
       "genotype": "hom", "significance": "Pathogenic", "stars": 4, "af": 0.013, "common": true},
      {"gene": "GENEB", "chrom": "chr1", "pos": 1000, "ref": "C", "alt": "T",
       "genotype": "het", "significance": "Likely_pathogenic", "stars": 1, "af": null, "common": false}
    ]}}"#;

fn summary() -> String {
    format!(r#"{{"databases": {{}}, "sections": {{"clinvar": {SECTION}}}}}"#)
}

fn strs(v: Option<&Value>) -> Vec<String> {
    let Some(Value::Array(a)) = v else {
        panic!("{v:?}")
    };
    a.iter()
        .map(|c| match c {
            Value::Str(s) => s.clone(),
            other => panic!("{other:?}"),
        })
        .collect()
}

/// The ClinVar card's caveats and its table's `Frequency` cells.
fn card() -> (Vec<String>, Vec<String>) {
    let v = json::loads(&summary()).unwrap();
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
        for card in cards {
            let Value::Object(card) = card else { continue };
            if !matches!(card.get("keys"), Some(Value::Array(k)) if k.iter().any(|k| matches!(k, Value::Str(s) if s == "clinvar")))
            {
                continue;
            }
            let Some(Value::Object(table)) = card.get("table") else {
                panic!("{card:?}")
            };
            let col = strs(table.get("columns"))
                .iter()
                .position(|c| c == "Frequency")
                .unwrap();
            let Some(Value::Array(rows)) = table.get("rows") else {
                panic!("{table:?}")
            };
            let freq = rows.iter().map(|r| strs(Some(r))[col].clone()).collect();
            return (strs(card.get("caveat")), freq);
        }
    }
    panic!("no ClinVar card in {out:?}")
}

fn home_line() -> String {
    let s = Summary::parse(&summary()).unwrap();
    let raw = json::loads(SECTION).unwrap();
    state::headline("clinvar", Some(&raw), &s).unwrap().0
}

/// Red first (review): the live card read "common: unlikely to be a
/// high-penetrance finding" and its caveat and home line called a hit above
/// 1% "unlikely to be a high-penetrance finding".
#[test]
fn a_common_homozygous_hit_reads_check_inheritance_on_the_live_card_and_home_line() {
    let (caveats, freq) = card();
    assert_eq!(
        freq,
        [
            "gnomAD AF 0.013; common in gnomAD (above 1%): expected for some recessive and founder alleles; check inheritance",
            "gnomAD AF unknown",
        ]
    );
    assert!(
        caveats.iter().any(|c| c == CLINVAR_FREQ_NOTE),
        "{caveats:?}"
    );
    let line = home_line();
    assert!(line.contains(CLINVAR_FREQ_NOTE), "{line}");
    for text in caveats.iter().chain(&freq).chain([&line]) {
        for old in [
            "unlikely to be a high-penetrance",
            "high-penetrance finding",
        ] {
            assert!(!text.contains(old), "{text}");
        }
    }
    for text in [CLINVAR_FREQ_NOTE, &line] {
        assert!(
            text.contains("read it with the prevalence, penetrance and inheritance")
                && text.contains("a hit whose frequency is unknown has not been checked"),
            "{text}"
        );
    }
}
