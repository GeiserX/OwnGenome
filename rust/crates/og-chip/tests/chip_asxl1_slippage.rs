//! ASXL1's run of 8 G (GRCh38 chr20:32,434,639-32,434,646) slips in PCR and
//! sequencing. Vlasschaert et al. 2023 found c.1934delG (p.G645Vfs*58) an
//! artifact at every VAF, and c.1934dupG (p.G646Wfs*12) real only from 10%.
//! Before the fix both counted as CHIP from 2% with 3 reads.

use indexmap::IndexMap;
use og_chip::report::{GeneModel, classify};
use og_chip::table::Row;

fn call(pos: &str, r: &str, a: &str, aa: &str, ad: &str, af: &str, dp: &str) -> (String, String) {
    let mut genes = IndexMap::new();
    genes.insert(
        "ASXL1".to_owned(),
        GeneModel {
            cds: Vec::new(),
            tx: "T".into(),
            chrom: "chr20".into(),
            strand: "+".into(),
            exons: vec![(32_434_000, 32_436_000, 13)],
        },
    );
    let table = [Row {
        gene: "ASXL1".into(),
        truncating: "exons:12-13".into(),
        missense: "none".into(),
        note: "n".into(),
        pmids: "123456".into(),
    }];
    let line: Vec<String> = [
        "chr20",
        pos,
        r,
        a,
        "PASS",
        &format!("frameshift|ASXL1|T|protein_coding|+|{aa}|x"),
        ad,
        af,
        dp,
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
    (out[0][12].clone(), out[0][14].clone())
}

#[test]
fn red_first_the_g8_deletion_is_never_counted() {
    for (ad, af) in [("90,6", "0.060"), ("60,30", "0.330")] {
        let (st, note) = call("32434638", "AG", "A", "645G>645X", ad, af, "96");
        assert_eq!(st, "artifact_prone", "{note}");
        assert!(note.starts_with("c.1934delG (p.G645Vfs*58) in ASXL1's run of 8 G: it is mostly a PCR or sequencing artifact"), "{note}");
        assert!(
            note.contains("not counted, a clinical test can confirm it"),
            "{note}"
        );
    }
}

#[test]
fn red_first_the_g8_duplication_counts_only_from_10_percent() {
    let (st, note) = call("32434638", "A", "AG", "645G>645GX", "90,6", "0.060", "96");
    assert_eq!(st, "artifact_prone", "{note}");
    assert!(
        note.starts_with(
            "c.1934dupG (p.G646Wfs*12) in ASXL1's run of 8 G: under 10% VAF it is mostly"
        ),
        "{note}"
    );
    let (st, note) = call("32434638", "A", "AG", "645G>645GX", "40,6", "0.130", "46");
    assert_eq!(st, "chip", "{note}");
}

#[test]
fn other_asxl1_frameshifts_still_count() {
    // Another frameshift in exon 13 at a low VAF is not this artifact.
    let (st, note) = call("32434700", "A", "AT", "666G>666X", "90,6", "0.060", "96");
    assert_eq!(st, "chip", "{note}");
    // Two Gs more at the same place is not the one-G slip.
    let (st, note) = call("32434638", "A", "AGG", "645G>645GX", "90,6", "0.060", "96");
    assert_eq!(st, "chip", "{note}");
}
