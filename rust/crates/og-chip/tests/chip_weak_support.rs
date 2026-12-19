//! A `chip` call needs 3 reads with the change and no depth floor. Calls
//! on 3 or 4 reads, or under 20x, are more often sequencing artifacts
//! (Vlasschaert et al. 2023), but their note read like any other call.
//! They stay counted, with a note that the support is weak.

use indexmap::IndexMap;
use og_chip::report::{GeneModel, classify};
use og_chip::table::Row;

fn note(ad: &str, af: &str, dp: &str) -> (String, String) {
    let mut genes = IndexMap::new();
    genes.insert(
        "G".to_owned(),
        GeneModel {
            cds: Vec::new(),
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
        "PASS",
        "missense|G|T|pc|-|882R>882H|x",
        ad,
        af,
        dp,
    ]
    .map(str::to_owned)
    .to_vec();
    let r = classify(
        &[call],
        &table,
        &genes,
        "calls.tsv",
        og_chip::report::Sex::Unknown,
    )
    .unwrap();
    (r[0][12].clone(), r[0][14].clone())
}

#[test]
fn red_first_a_call_on_3_or_4_reads_says_its_support_is_weak() {
    for (ad, af, dp, want) in [
        (
            "27,3",
            "0.100",
            "30",
            "weak support, 3 reads with the change at 30x",
        ),
        (
            "36,4",
            "0.100",
            "40",
            "weak support, 4 reads with the change at 40x",
        ),
    ] {
        let (st, n) = note(ad, af, dp);
        assert_eq!(st, "chip", "still counted: {n}");
        assert!(n.contains(want), "{n}");
        assert!(
            n.contains("calls with fewer than 5 reads or under 20x are more often sequencing artifacts; a targeted deep test can confirm it"),
            "{n}"
        );
    }
}

#[test]
fn red_first_a_call_under_20x_says_its_support_is_weak() {
    let (st, n) = note("10,6", "0.330", "16");
    assert_eq!(st, "chip");
    assert!(
        n.contains("weak support, 6 reads with the change at 16x"),
        "{n}"
    );
}

#[test]
fn five_reads_at_20x_or_more_get_no_such_note() {
    let (st, n) = note("35,5", "0.125", "40");
    assert_eq!(st, "chip");
    assert!(!n.contains("weak support"), "{n}");
}
