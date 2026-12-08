//! A score pgsc_calc did not compute (og prs table writes `Score_SUM` NA
//! under pgsc_calc's minimum overlap of 75%; og summary collect keeps the
//! row's `matched_pct`) has no sum. Neither report may call it a raw score,
//! and when no score was computed the line under the scores must not say
//! that the ancestry panel was missing.

use std::path::Path;

use og_render::model::Summary;
use og_render::{html, text};

const RAW: &str = "raw score only";
const NO_PANEL: &str = "no ancestry reference panel was installed";
const UNDER: &str = "not computed: 61.2% of 120 variants matched, under pgsc_calc";

/// The HTML escapes the apostrophe, so the checks stop before it.
/// The golden summary with each `(from, to)` replaced once.
fn summary(edits: &[(&str, &str)]) -> Summary {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/golden/summary-collect/all/all.json");
    let mut j = std::fs::read_to_string(p).unwrap();
    for (from, to) in edits {
        assert_eq!(j.matches(from).count(), 1, "{from}");
        j = j.replace(from, to);
    }
    Summary::parse(&j).unwrap()
}

/// Every score not computed in a panel run: no percentile anywhere, so
/// `adjusted` is false, as og summary collect writes it.
#[test]
fn no_score_computed_is_neither_a_raw_score_nor_a_missing_panel() {
    let s = summary(&[
        ("\"adjusted\": true", "\"adjusted\": false"),
        ("\"percentile\": \"75\"", "\"percentile\": \"\""),
        (
            "\"percentile_note\": \"percentile withheld: the input lists variants only\"",
            "\"percentile_note\": \"\"",
        ),
        (
            "\"score\": \"0.5\",",
            "\"score\": \"NA\", \"matched_pct\": \"61.2\",",
        ),
        (
            "\"score\": \"0.1\",",
            "\"score\": \"NA\", \"matched_pct\": \"NA\",",
        ),
        ("\"score\": null,", "\"score\": \"NA\","),
    ]);
    let txt = text::report(&s).unwrap();
    let page = html::report(&s).unwrap();
    for r in [&txt, &page] {
        assert!(r.contains(UNDER), "{r}");
        assert!(
            r.contains("not computed: pgsc_calc gave no sum for this score"),
            "{r}"
        );
        assert!(r.contains("No score was computed"), "{r}");
        assert!(!r.contains(RAW), "{r}");
        assert!(!r.contains(NO_PANEL), "{r}");
        assert!(!r.contains("--ancestry-panel adds it"), "{r}");
    }
    assert!(!txt.contains("NA (NA/"), "{txt}");
    // The HTML card's title does not call the missing sums raw scores.
    assert!(!page.contains("raw, not percentiles"), "{page}");
    assert!(
        page.contains("Polygenic Risk Scores (not computed)"),
        "{page}"
    );
}

/// One score not computed beside one with a percentile: its cell gives the
/// match rate, and the other score keeps its percentile.
#[test]
fn one_score_not_computed_beside_a_percentile() {
    let s = summary(&[(
        "\"score\": \"0.1\",",
        "\"score\": \"NA\", \"matched_pct\": \"61.2\",",
    )]);
    let page = html::report(&s).unwrap();
    let txt = text::report(&s).unwrap();
    assert!(page.contains("75 (EUR)"), "{page}");
    for r in [&txt, &page] {
        assert!(
            r.contains("not computed: 61.2% of 20 variants matched, under pgsc_calc"),
            "{r}"
        );
    }
}
