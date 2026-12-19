//! SRSF2's P95 hotspot is hit by missense changes and by a recurrent
//! in-frame deletion, c.284_307del (p.P95_R102del). The table's P95 rule
//! read missense changes only, so that deletion was `other_change`, not
//! counted. Only the exact allele counts: other deletions near P95 stay out.

use indexmap::IndexMap;
use og_chip::report::{GeneModel, classify};
use og_chip::table::Row;

const DEL: &str = "CGGCGGCTGTGGTGTGAGTCCGGGG";

fn call(missense: &str, pos: &str, r: &str, a: &str) -> (String, String, String) {
    let mut genes = IndexMap::new();
    genes.insert(
        "SRSF2".to_owned(),
        GeneModel {
            cds: Vec::new(),
            tx: "T".into(),
            chrom: "chr17".into(),
            strand: "-".into(),
            exons: vec![(76_736_400, 76_737_200, 1)],
        },
    );
    let table = [Row {
        gene: "SRSF2".into(),
        truncating: "none".into(),
        missense: missense.into(),
        note: "n".into(),
        pmids: "21909114".into(),
    }];
    let line: Vec<String> = [
        "chr17",
        pos,
        r,
        a,
        "PASS",
        "inframe_deletion|SRSF2|T|protein_coding|-|95PPDSHHSR>95P|x",
        "40,6",
        "0.130",
        "46",
    ]
    .map(str::to_owned)
    .to_vec();
    let out = classify(
        &[line],
        &table,
        &genes,
        "calls.tsv",
        og_chip::report::Sex::Unknown,
    )
    .unwrap();
    (out[0][12].clone(), out[0][13].clone(), out[0][14].clone())
}

#[test]
fn red_first_p95_r102del_counts_in_the_p95_class() {
    let (st, cls, note) = call("P95", "76736853", DEL, "C");
    assert_eq!(
        (st.as_str(), cls.as_str()),
        ("chip", "inframe_deletion"),
        "{note}"
    );
    assert!(
        note.contains("P95_R102del, the in-frame deletion at hotspot P95"),
        "{note}"
    );
}

#[test]
fn only_that_allele_and_only_with_the_p95_rule() {
    // Another in-frame deletion nearby is not curated.
    let (st, _, _) = call("P95", "76736856", "CGGCTGTGG", "C");
    assert_eq!(st, "other_change");
    // A table that does not count P95 does not count it either.
    let (st, _, _) = call("none", "76736853", DEL, "C");
    assert_eq!(st, "other_change");
}
