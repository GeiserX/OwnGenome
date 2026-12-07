//! A call at 35% VAF or more is `likely_germline`: without a matched normal
//! sample an inherited variant and a large clone look the same. Before the
//! fix that cut came first, so a call FilterMutectCalls rejected, or one
//! with two reads, also read `likely_germline`, and a passing call in a
//! gene's CHIP class (a large clone at a hotspot) read exactly like an
//! inherited variant outside it.

use indexmap::IndexMap;
use og_chip::report::{GeneModel, classify};
use og_chip::table::Row;

fn status(flt: &str, aa: &str, ad: &str, af: &str, dp: &str) -> (String, String) {
    let mut genes = IndexMap::new();
    genes.insert(
        "G".to_owned(),
        GeneModel {
            tx: "T".into(),
            chrom: "chr2".into(),
            strand: "-".into(),
            exons: vec![(100, 200, 1)],
        },
    );
    let table = [Row {
        gene: "G".into(),
        truncating: "none".into(),
        missense: "R882".into(),
        note: "n".into(),
        pmids: "123456".into(),
    }];
    let call: Vec<String> = [
        "chr2",
        "150",
        "C",
        "T",
        flt,
        &format!("missense|G|T|pc|-|{aa}|x"),
        ad,
        af,
        dp,
    ]
    .map(str::to_owned)
    .to_vec();
    let r = classify(&[call], &table, &genes, "calls.tsv").unwrap();
    (r[0][12].clone(), r[0][14].clone())
}

#[test]
fn red_first_a_rejected_call_at_a_high_vaf_reads_filtered() {
    let (st, note) = status("strand_bias", "882R>882H", "20,19", "0.48", "39");
    assert_eq!(st, "filtered", "{note}");
    assert_eq!(note, "FilterMutectCalls: strand_bias");
}

#[test]
fn red_first_two_reads_at_a_high_vaf_read_low_support() {
    let (st, note) = status("PASS", "882R>882H", "2,2", "0.50", "4");
    assert_eq!(st, "low_support", "{note}");
}

#[test]
fn red_first_a_passing_call_in_class_at_a_high_vaf_says_its_origin_is_unresolved() {
    let (st, note) = status("PASS", "882R>882H", "20,19", "0.48", "39");
    assert_eq!(st, "likely_germline", "still not counted: {note}");
    assert!(
        note.starts_with("VAF 0.48: at or above the 35% cut"),
        "{note}"
    );
    assert!(
        note.contains("in the gene's class (hotspot R882): origin unresolved, a large clone or an inherited variant; a clinical test tells them apart"),
        "{note}"
    );
    // Outside the class: no such sentence.
    let (st, note) = status("PASS", "700R>700H", "20,19", "0.48", "39");
    assert_eq!(st, "likely_germline");
    assert!(!note.contains("origin unresolved"), "{note}");
}
