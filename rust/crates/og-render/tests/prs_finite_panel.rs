//! pgsc_calc ranks a score among the reference samples of one group, a few
//! hundred people in the 1000 Genomes panel. Both reports show the
//! percentile as a whole number, `>99` or `<1` at the ends, and the note
//! names how many people the rank comes from when og prs table counted them.

use std::path::Path;

use og_render::model::Summary;
use og_render::sections::prs;
use og_render::{html, text};

/// The golden summary with the CAD percentile set to `pct` and, when given,
/// the group size og summary collect copies from the ancestry table.
fn summary(pct: &str, size: Option<&str>) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/golden/summary-collect/all/all.json");
    let j = std::fs::read_to_string(p).unwrap();
    let from = "\"percentile\": \"75\"";
    assert_eq!(j.matches(from).count(), 1);
    let j = j.replace(from, &format!("\"percentile\": \"{pct}\""));
    match size {
        Some(n) => {
            let from = "\"second_population\": \"AFR\"";
            assert_eq!(j.matches(from).count(), 1);
            j.replace(from, &format!("{from}, \"group_size\": \"{n}\""))
        }
        None => j,
    }
}

#[test]
fn a_percentile_is_a_whole_number_with_open_ends() {
    for (raw, want) in [
        ("100.0", ">99"),
        ("99.7", ">99"),
        ("99.0", "99"),
        ("94.44", "94"),
        ("50.5", "51"),
        ("1.0", "1"),
        ("0.3", "<1"),
        ("0.0", "<1"),
        ("NA", "NA"),
    ] {
        assert_eq!(prs::whole(raw), want, "{raw}");
    }
}

#[test]
fn both_reports_show_no_false_decimal_and_name_the_reference_size() {
    for (pct, cell, dot) in [
        ("100.0", ">99 (EUR)", "100"),
        ("0.3", "<1 (EUR)", "0.3"),
        ("99.00001", ">99 (EUR)", "99"),
        ("0.9999999", "<1 (EUR)", "1"),
    ] {
        let s = Summary::parse(&summary(pct, Some("503"))).unwrap();
        let t = text::report(&s).unwrap();
        let h = html::report(&s).unwrap();
        assert!(t.contains(&format!("percentile {cell}")), "{t}");
        let esc = |x: &str| x.replace('>', "&gt;").replace('<', "&lt;");
        assert!(h.contains(&esc(cell)), "{h}");
        // The strip chart's label beside the dot is the same whole number.
        let label = esc(cell.trim_end_matches(" (EUR)"));
        assert!(h.contains(&format!(">{label}</text></a>")), "{h}");
        assert!(!h.contains(&format!(">{dot}</text></a>")), "{h}");
        for r in [&t, &h] {
            assert!(!r.contains(&format!("{pct} (EUR)")), "{r}");
            assert!(
                r.contains("among the 503 EUR samples of the HGDP+1kGP reference panel"),
                "{r}"
            );
            assert!(
                r.contains("The rank comes from 503 people, so it is coarse"),
                "{r}"
            );
        }
    }
}

#[test]
fn without_a_count_the_note_still_says_the_rank_is_coarse() {
    let s = Summary::parse(&summary("100.0", None)).unwrap();
    let t = text::report(&s).unwrap();
    assert!(t.contains("percentile >99 (EUR)"), "{t}");
    assert!(
        t.contains(
            "The rank comes from the group's reference samples (their number is not \
             available), so it is coarse"
        ),
        "{t}"
    );
}
