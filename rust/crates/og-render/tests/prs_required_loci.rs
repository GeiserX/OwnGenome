//! A score whose percentile og prs table withheld because a locus it cannot
//! do without had no genotype (its `percentile_note` names the loci). Both
//! reports must show that note on the score's own row, and must not call it
//! a variant-only input.

use std::path::Path;

use og_render::model::Summary;
use og_render::{html, text};

const NOTE: &str = "percentile withheld: no called genotype that pgsc_calc matched at rs429358, rs7412; the score without them is not the published model";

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

/// A panel run whose only percentile was withheld for a required locus:
/// `adjusted` is false, yet the panel ran, so both reports say why the
/// percentile is missing and never that no panel was installed.
#[test]
fn a_panel_run_whose_only_percentile_is_held_does_not_read_as_no_panel() {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/golden/summary-collect/all/all.json");
    let mut j = std::fs::read_to_string(p).unwrap();
    for (from, to) in [
        ("\"adjusted\": true", "\"adjusted\": false".to_owned()),
        ("\"percentile\": \"75\"", "\"percentile\": \"\"".to_owned()),
        (
            "\"percentile_note\": \"percentile withheld: the input lists variants only\"",
            format!("\"percentile_note\": \"{NOTE}\""),
        ),
    ] {
        assert_eq!(j.matches(from).count(), 1, "{from}");
        j = j.replace(from, &to);
    }
    let s = Summary::parse(&j).unwrap();
    let txt = text::report(&s).unwrap();
    let page = html::report(&s).unwrap();
    for r in [&txt, &page] {
        assert!(
            r.contains("Percentile withheld: the reference panel ran, but a locus the score"),
            "{r}"
        );
        assert!(
            !r.contains("no ancestry reference panel was installed"),
            "{r}"
        );
        assert!(!r.contains("the input lists variants only"), "{r}");
    }
}
