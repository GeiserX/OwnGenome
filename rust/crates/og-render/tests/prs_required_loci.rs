//! A score whose percentile og prs table withheld because a locus it cannot
//! do without had no genotype (its `percentile_note` names the loci). Both
//! reports must show that note on the score's own row, and must not call it
//! a variant-only input.

use std::path::Path;

use og_render::model::Summary;
use og_render::{html, text};

const NOTE: &str = "percentile withheld: no genotype at rs429358, rs7412; the score without them is not the published model";

/// The golden summary with the T2D score's note naming two missing loci.
fn summary() -> Summary {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/golden/summary-collect/all/all.json");
    let mut j = std::fs::read_to_string(p).unwrap();
    let from = "\"percentile_note\": \"percentile withheld: the input lists variants only\"";
    assert_eq!(j.matches(from).count(), 1);
    j = j.replace(from, &format!("\"percentile_note\": \"{NOTE}\""));
    Summary::parse(&j).unwrap()
}

#[test]
fn a_withheld_percentile_names_the_missing_loci_on_its_row() {
    let s = summary();
    let txt = text::report(&s).unwrap();
    let row = txt
        .lines()
        .find(|l| l.contains("PGS000014"))
        .expect("the T2D row");
    assert!(row.ends_with(&format!("PGS000014  {NOTE}")), "{row}");
    let page = html::report(&s).unwrap();
    assert!(page.contains(&format!("<td>{NOTE}</td>")), "{page}");
    for r in [&txt, &page] {
        assert!(!r.contains("the input lists variants only"), "{r}");
    }
}
