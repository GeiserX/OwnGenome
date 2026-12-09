//! A step that ran is not a finding, and a negative screen is not an
//! all-clear: no Status badge reads green.

use og_render::model::{Colour, HtmlPart, Inline, Line, Summary};
use og_render::sections::{annotsv, haplogroups, paralogs, pgx, roh, vntyper};

fn summary(sections: &str) -> Summary {
    Summary::parse(&format!(r#"{{"sample": "S", "sections": {{{sections}}}}}"#)).unwrap()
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
    for badge in [haplogroups::done_badge(&sec), paralogs::done_badge(&sec)] {
        match badge {
            Inline::Badge(text, colour) => {
                assert_eq!(text, "Complete");
                assert_ne!(colour, Colour::Green);
            }
            other => panic!("{other:?}"),
        }
    }
}
