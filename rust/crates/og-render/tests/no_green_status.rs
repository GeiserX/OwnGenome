//! A step that ran is not a finding, and a negative screen is not an
//! all-clear: no Status badge reads green.

use og_render::model::{Colour, HtmlPart, Inline, Line, Summary};
use og_render::sections::{annotsv, cpsr, pgx, roh, vntyper};

fn summary(sections: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{"sample": "S", "run": {{"declared_sex": null}}, "databases": {{}}, "sections": {{{sections}}}}}"#
    ))
    .unwrap()
}

/// Every badge of the cards, as (text, colour).
fn badges(part: &HtmlPart) -> Vec<(String, Colour)> {
    part.cards
        .iter()
        .flat_map(|c| &c.body)
        .filter_map(|l| match l {
            Line::Stat(_, Inline::Badge(t, c)) => Some((t.clone(), *c)),
            _ => None,
        })
        .collect()
}

#[test]
fn complete_and_negative_badges_are_never_green() {
    let s = summary(
        r#""roh": {"state": "ok", "data": {"segments": 0, "total_mb": 0.0, "largest_mb": 0.0,
            "autosomal_over_5mb": [], "masked_mb": 0.0, "sex_chromosome_segments": 0}},
        "vntyper": {"state": "ok", "data": {"status": "negative", "message": "No frameshift found."}},
        "cpic": {"state": "ok", "data": {"non_normal": [], "ambiguous": [], "warnings": []}},
        "annotsv": {"state": "ok", "data": {"count": 0, "consensus": 0, "single_caller": 0, "exon_edge_checked": false, "exon_edge": 0, "common": 0, "rows": []}},
        "mt_haplogroup": {"state": "ok", "data": {}}"#,
    );
    let mut seen = Vec::new();
    for (name, part) in [
        ("roh", roh::html(&s).unwrap()),
        ("vntyper", vntyper::html(&s).unwrap()),
        ("cpic", pgx::cpic_html(&s).unwrap()),
        ("annotsv", annotsv::html(&s).unwrap()),
    ] {
        for (text, colour) in badges(&part) {
            assert_ne!(colour, Colour::Green, "{name}: {text}");
            seen.push(text);
        }
    }
    for text in ["Complete", "negative"] {
        assert!(seen.iter().any(|t| t == text), "{text}: {seen:?}");
    }
    let sec = s.section("mt_haplogroup");
    match sec.done() {
        Inline::Badge(text, colour) => {
            assert_eq!(text, "Complete");
            assert_ne!(colour, Colour::Green);
        }
        other => panic!("{other:?}"),
    }
}

/// A section with a file of an earlier run does not read as complete, in the
/// contents, on its card or in the text report, and Quality control names it.
#[test]
fn a_section_with_an_older_file_says_so_everywhere() {
    let note = "In part from an earlier run: sv_merged/S.vcf.gz (2023-11-14 21:13 UTC), step 22 was failed";
    let annotsv = |extra: &str| {
        let s = summary(&format!(
            r#""annotsv": {{"title": "AnnotSV", "step": "05", "state": "ok", {extra} "data": {{"count": 0, "consensus": 0,
                "single_caller": 0, "exon_edge_checked": false, "exon_edge": 0, "common": 0, "rows": [],
                "annotsv_status": "classified", "input_svs": 1, "unannotated_svs": 0, "classified_svs": 1}}}}"#
        ));
        (
            og_render::sections::qc::text(&s).unwrap().join("\n"),
            badges(&annotsv::html(&s).unwrap()),
            og_render::text::head(&s, "annotsv", None)
                .unwrap()
                .unwrap()
                .lines
                .join("\n"),
        )
    };
    let (qc, badge, head) = annotsv(&format!(
        r#""note": "{note}", "older_files": [{{"file": "sv_merged/S.vcf.gz"}}],"#
    ));
    assert!(
        qc.contains("In part from an earlier run (each section names the files): AnnotSV"),
        "{qc}"
    );
    assert_eq!(badge[0], ("In part older".to_owned(), Colour::Yellow));
    assert!(head.contains(note), "{head}");
    let (qc, badge, head) = annotsv("");
    assert_eq!((qc.as_str(), badge[0].0.as_str()), ("", "Complete"));
    assert!(!head.contains("earlier run"), "{head}");
}

/// CPSR's card and CPIC's card say it too.
#[test]
fn the_cpsr_and_cpic_cards_say_it_too() {
    for older in [false, true] {
        let extra = if older {
            r#""note": "In part from an earlier run: x", "older_files": [{"file": "x"}],"#
        } else {
            ""
        };
        let s = summary(&format!(
            r#""cpsr": {{"title": "CPSR", "step": "17", "state": "ok", {extra} "data": {{"html_report": true}}}},
               "cpic": {{"title": "CPIC", "step": "27", "state": "ok", {extra} "data": {{"genes": [], "called": 0, "non_normal": 0, "warnings": []}}}}"#
        ));
        let want = if older { "In part older" } else { "Complete" };
        for part in [cpsr::html(&s).unwrap(), pgx::cpic_html(&s).unwrap()] {
            assert_eq!(badges(&part)[0].0, want);
        }
    }
}
