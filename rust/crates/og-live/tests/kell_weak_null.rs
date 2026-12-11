//! KEL c.1664G>T, which ISBT lists both as K0 and as Kmod, read through
//! `og summary collect` into the live page: the Kell row keeps the reason
//! its antigens read absent or weak. The c.1664G>A null is the control.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use og_render::sections::bloodtype::WEAK_NULL_NOTE;
use pycompat::json::{Dump, dumps};

#[test]
fn the_live_card_shows_why_a_kell_c1664g_t_call_is_k0_or_kmod() {
    for (weak, name) in [(true, "live-kell-kmod"), (false, "live-kell-k0")] {
        let d = Sample::new(name, "S");
        put_kell_c1664(&d, weak);
        let summary = d.collect();
        let page = dumps(
            &og_live::results::build("S", &summary, None).unwrap(),
            &Dump::default(),
        )
        .unwrap();
        assert_eq!(
            page.contains(
                "Kell: two null copies, at least one of them an allele also listed as Kmod"
            ),
            weak,
            "{name}: {page}"
        );
        assert_eq!(page.contains("ISBT lists it both as K0 (KEL*02N.47, no Kell antigens) and as Kmod (KEL*02M.18, weak Kell antigens)"), weak, "{name}: {page}");
        assert!(
            !page.contains("Kell: two null copies: no Kell antigen"),
            "{name}: {page}"
        );
    }
}

/// The reports pick the note by the phrase step 41 writes for every null
/// allele ISBT also lists with weak antigens.
#[test]
fn every_weak_null_note_carries_the_phrase_the_reports_look_for() {
    for (row, _, _, _, note) in og_bloodtype::rules::WEAK_NULLS {
        assert!(note.contains(WEAK_NULL_NOTE), "{row}: {note}");
    }
}
