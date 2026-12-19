//! FilterMutectCalls passes a multi-allelic site when any one of its
//! alleles passes, and writes each allele's own result in
//! `INFO/AS_FilterStatus`. Step 49 splits the site into one line per
//! allele, so each line carried the site's PASS.
//!
//! Before the fix, an allele that FilterMutectCalls rejected (here for
//! strand bias) read `chip` when its site passed because of the other
//! allele.

use indexmap::IndexMap;
use og_chip::report::{GeneModel, classify};
use og_chip::table::Row;

fn genes() -> IndexMap<String, GeneModel> {
    let mut g = IndexMap::new();
    g.insert(
        "G".to_owned(),
        GeneModel {
            cds: Vec::new(),
            tx: "T".into(),
            chrom: "chr2".into(),
            strand: "-".into(),
            exons: vec![(100, 200, 1)],
        },
    );
    g
}

fn table() -> Vec<Row> {
    vec![Row {
        gene: "G".into(),
        truncating: "none".into(),
        missense: "R882".into(),
        note: "n".into(),
        pmids: "123456".into(),
    }]
}

/// One line of the calls table: a hotspot change with 15 of 100 reads,
/// then the site's `AS_FilterStatus` and bcftools norm's `OG_SPLIT` tag.
fn call(alt: &str, aa: &str, as_status: &str, split: &str) -> Vec<String> {
    [
        "chr2",
        "150",
        "C",
        alt,
        "PASS",
        &format!("missense|G|T|pc|-|{aa}|x"),
        "85,15",
        "0.150",
        "100",
        as_status,
        split,
    ]
    .map(str::to_owned)
    .to_vec()
}

fn status(c: Vec<String>) -> (String, String, String) {
    let r = classify(
        &[c],
        &table(),
        &genes(),
        "calls.tsv",
        og_chip::report::Sex::Unknown,
    )
    .unwrap();
    (r[0][12].clone(), r[0][11].clone(), r[0][14].clone())
}

#[test]
fn red_first_a_rejected_allele_of_a_passing_site_is_filtered() {
    // Site C>T,A: FilterMutectCalls rejected T for strand bias and weak
    // evidence, and passed A, so the site reads PASS.
    let as_status = "strand_bias,weak_evidence|SITE";
    let (st, flt, note) = status(call("T", "882R>882H", as_status, "chr2|150|C|T,A|1"));
    assert_eq!(st, "filtered", "{note}");
    assert_eq!(flt, "strand_bias;weak_evidence");
    assert!(note.contains("strand_bias;weak_evidence"), "{note}");
    // The allele that passed is still counted.
    let (st, flt, _) = status(call("A", "882R>882C", as_status, "chr2|150|C|T,A|2"));
    assert_eq!((st.as_str(), flt.as_str()), ("chip", "PASS"));
}

#[test]
fn a_biallelic_site_reads_its_one_entry() {
    assert_eq!(status(call("T", "882R>882H", "SITE", ".")).0, "chip");
    assert_eq!(
        status(call("T", "882R>882H", "strand_bias", ".")).0,
        "filtered"
    );
}

#[test]
fn an_allele_with_no_entry_of_its_own_is_not_counted() {
    // Two entries and no allele index: which one is this allele's is not
    // known, so it is not counted.
    assert_eq!(
        status(call("T", "882R>882H", "SITE|strand_bias", ".")).0,
        "filtered"
    );
    assert_eq!(
        status(call(
            "T",
            "882R>882H",
            "SITE|strand_bias",
            "chr2|150|C|T,A|3"
        ))
        .0,
        "filtered"
    );
}

#[test]
fn a_split_allele_without_its_status_is_not_counted() {
    // A split line whose site wrote no AS_FilterStatus: the site's PASS
    // may have come from the other allele, so this one is held.
    for missing in [".", ""] {
        assert_eq!(
            status(call("T", "882R>882H", missing, "chr2|150|C|T,A|1")).0,
            "filtered",
            "status {missing:?}"
        );
    }
    // A line that was not split keeps its site's FILTER.
    assert_eq!(status(call("T", "882R>882H", ".", ".")).0, "chip");
}

#[test]
fn calls_without_the_allele_columns_read_as_before() {
    let mut c = call("T", "882R>882H", "", "");
    c.truncate(9);
    assert_eq!(status(c).0, "chip");
}

#[test]
fn only_site_passes_an_allele_and_a_malformed_entry_is_kept_as_evidence() {
    // Site C>T,A whose status gives T the entry PASS, which FilterMutectCalls
    // never writes (an allele that failed no filter reads SITE): T is held
    // and its entry kept; A, whose entry is SITE, is counted.
    let as_status = "PASS|SITE";
    let (st, flt, note) = status(call("T", "882R>882H", as_status, "chr2|150|C|T,A|1"));
    assert_eq!(
        (st.as_str(), flt.as_str()),
        ("filtered", "allele_status_unknown:PASS"),
        "{note}"
    );
    assert!(note.contains("allele_status_unknown:PASS"), "{note}");
    let (st, flt, _) = status(call("A", "882R>882C", as_status, "chr2|150|C|T,A|2"));
    assert_eq!((st.as_str(), flt.as_str()), ("chip", "PASS"));
    // A list that holds PASS, SITE or an empty item is no filter list.
    for entry in [
        "strand_bias,PASS",
        "SITE,weak_evidence",
        "strand_bias,",
        ".",
    ] {
        let (st, _, note) = status(call(
            "T",
            "882R>882H",
            &format!("{entry}|SITE"),
            "chr2|150|C|T,A|1",
        ));
        assert_eq!(st, "filtered", "{entry}: {note}");
    }
    // The same entry on a site that was not split is held as well.
    assert_eq!(status(call("T", "882R>882H", "PASS", ".")).0, "filtered");
}

#[test]
fn a_realigned_biallelic_four_field_tag_passes_like_missing() {
    // bcftools norm -m -any --old-rec-tag OG_SPLIT -f writes CHROM|POS|REF|ALT
    // (4 fields, no allele index) when it left-aligns an unsplit biallelic indel.
    let (st, flt, note) = status(call("C", "882R>882H", "SITE", "chr2|150|CA|C"));
    assert_eq!((st.as_str(), flt.as_str()), ("chip", "PASS"), "{note}");

    // Single-entry rejection still filters the allele.
    let (st, flt, _) = status(call("C", "882R>882H", "strand_bias", "chr2|150|CA|C"));
    assert_eq!((st.as_str(), flt.as_str()), ("filtered", "strand_bias"));

    // Multi-entry and malformed status stay non-passing on a 4-field tag.
    let (st, flt, _) = status(call("C", "882R>882H", "SITE|strand_bias", "chr2|150|CA|C"));
    assert_eq!(
        (st.as_str(), flt.as_str()),
        ("filtered", "allele_status_unknown")
    );
    let (st, flt, _) = status(call("C", "882R>882H", "PASS", "chr2|150|CA|C"));
    assert_eq!(
        (st.as_str(), flt.as_str()),
        ("filtered", "allele_status_unknown:PASS")
    );

    // An unsplit realigned biallelic line without AS_FilterStatus keeps PASS.
    let (st, flt, _) = status(call("C", "882R>882H", ".", "chr2|150|CA|C"));
    assert_eq!((st.as_str(), flt.as_str()), ("chip", "PASS"));
}

#[test]
fn five_field_split_tag_uses_index_and_malformed_tags_stay_filtered() {
    // A 5-field split tag still indexes into AS_FilterStatus.
    let (st, flt, _) = status(call(
        "T",
        "882R>882H",
        "strand_bias|SITE",
        "chr2|150|C|T,A|1",
    ));
    assert_eq!((st.as_str(), flt.as_str()), ("filtered", "strand_bias"));
    let (st, flt, _) = status(call(
        "A",
        "882R>882C",
        "strand_bias|SITE",
        "chr2|150|C|T,A|2",
    ));
    assert_eq!((st.as_str(), flt.as_str()), ("chip", "PASS"));

    // Malformed OG_SPLIT tags stay non-passing even when AS_FilterStatus is SITE.
    for bad_tag in [
        "chr2|150|CA",
        "chr2|150|C|T,A",
        "|||",
        "chr2|notapos|CA|C",
        "chr2|150|C|T,A|bad",
        "chr2|150|C|T,A|0",
        "chr2|150|C|T,A|1|extra",
        "chr2|150|C|T,A|extra|1",
        "garbage",
    ] {
        let (st, flt, note) = status(call("T", "882R>882H", "SITE", bad_tag));
        assert_eq!(
            (st.as_str(), flt.as_str()),
            ("filtered", "allele_status_unknown"),
            "tag {bad_tag:?}: {note}"
        );
    }
}
