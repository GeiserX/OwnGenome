//! Two different hits in one recessive gene of a summary from an older release:
//! the live page counts no carrier finding and says that a clinical test has to
//! show which copies carry them, as the report and the facts export do.

use og_live::results::build;
use pycompat::json::{Value, loads};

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

fn row(gene: &str, variant: &str) -> String {
    format!(
        r#"{{"gene":"{gene}","variant":"{variant}","genotype":"het","inheritance":"AR",
        "significance":"Pathogenic","stars":2,"condition":"Condition of {gene}",
        "low_confidence":false}}"#
    )
}

fn hit(gene: &str, chrom: &str, pos: u32, r: &str, a: &str, more: &str) -> String {
    format!(
        r#"{{"chrom":"{chrom}","pos":{pos},"ref":"{r}","alt":"{a}","genotype":"het",
        "gene":"{gene}","significance":"Pathogenic","stars":2,"low_confidence":false{more}}}"#
    )
}

fn page(rows: &[String], hits: &[String]) -> Value {
    let clinvar = if hits.is_empty() {
        String::new()
    } else {
        format!(
            r#""clinvar":{{"state":"ok","data":{{"count":{},"hits":[{}]}}}},"#,
            hits.len(),
            hits.join(",")
        )
    };
    let json = format!(
        r#"{{"sections":{{{clinvar}"carrier":{{"state":"ok","data":{{"genes_on_list":3,
        "carriers":[{}],"hom_or_hemizygous":[],"set_aside":[]}}}}}}}}"#,
        rows.join(",")
    );
    build("S", &loads(&json).expect("valid summary"), None).expect("build results")
}

/// The card's count of carrier findings.
fn carriers(doc: &Value) -> &str {
    let card = list(field(doc, "chapters"))
        .iter()
        .flat_map(|chapter| list(field(chapter, "sections")))
        .find(|c| text(field(c, "id")) == "carrier-list")
        .expect("the carrier list's card");
    list(field(card, "facts"))
        .iter()
        .find(|f| text(&list(f)[0]) == "Carrier findings")
        .map(|f| text(&list(f)[1]))
        .expect("the count")
}

/// The level of each finding that names `variant`, and whether it says that a
/// test has to show which copies carry the two.
fn findings(doc: &Value, variant: &str) -> Vec<(String, bool)> {
    list(field(doc, "findings"))
        .iter()
        .filter(|f| format!("{f:?}").contains(variant))
        .map(|f| {
            let said = format!("{f:?}");
            (
                text(field(f, "level")).to_owned(),
                said.contains("More than one ")
                    && said.contains("determine which copies carry them"),
            )
        })
        .collect()
}

const A: &str = "chr7:117559590 A>G";
const B: &str = "chr7:117559690 C>T";

#[test]
fn two_unassessed_hits_in_a_recessive_gene_are_held_for_review() {
    let rows = [
        row("CFTR", A),
        row("CFTR", B),
        row("GBE1", "chr3:81500000 A>G"),
    ];
    let hits = [
        hit("CFTR", "chr7", 117_559_590, "A", "G", ""),
        hit("CFTR", "chr7", 117_559_690, "C", "T", ""),
    ];
    for (name, hits) in [("carrier list only", &hits[..0]), ("ClinVar hits", &hits)] {
        let doc = page(&rows, hits);
        assert_eq!(carriers(&doc), "1", "{name}");
        for variant in [A, B] {
            assert_eq!(
                findings(&doc, variant),
                [("review".to_owned(), true)],
                "{name}: {variant}"
            );
        }
        assert_eq!(
            findings(&doc, "chr3:81500000 A>G"),
            [("carrier".to_owned(), false)],
            "{name}: the single hit"
        );
    }
}

/// One hit, or a second one that cannot pair, says what it said before.
#[test]
fn hits_that_cannot_pair_keep_their_result() {
    let one = page(&[row("CFTR", A)], &[]);
    assert_eq!(carriers(&one), "1");
    assert_eq!(findings(&one, A), [("carrier".to_owned(), false)]);

    let aside = page(
        &[
            row("BTD", "chr3:15645186 G>C"),
            row("BTD", "chr3:15645190 G>C"),
        ],
        &[],
    );
    assert_eq!(carriers(&aside), "2");
    for variant in ["chr3:15645186 G>C", "chr3:15645190 G>C"] {
        assert_eq!(findings(&aside, variant), [("carrier".to_owned(), false)]);
    }

    // ClinVar names a dominant condition for the second change.
    let dominant = page(
        &[row("CFTR", A)],
        &[
            hit("CFTR", "chr7", 117_559_590, "A", "G", ""),
            hit(
                "CFTR",
                "chr7",
                117_559_690,
                "C",
                "T",
                r#","clinvar_condition":"Autosomal dominant condition of CFTR""#,
            ),
        ],
    );
    assert_eq!(carriers(&dominant), "1");
    for variant in [A, B] {
        assert!(
            findings(&dominant, variant).iter().all(|(_, note)| !note),
            "{variant}"
        );
    }
}
