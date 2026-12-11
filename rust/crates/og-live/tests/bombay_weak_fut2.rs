//! Two FUT1 null copies with weak FUT2 null calls, read through
//! `og summary collect` into the live page: the ABO row keeps why the
//! Bombay subtype is open.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, dumps};

#[test]
fn the_live_abo_row_says_why_the_bombay_subtype_is_open() {
    let d = Sample::new("live-bombay-weak-fut2", "S");
    put_bombay_weak_fut2(&d);
    let summary = d.collect();
    let page = dumps(
        &og_live::results::build("S", &summary, None).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    assert!(
        page.contains("H-deficient (Bombay subtype not determined)"),
        "{page}"
    );
    assert!(
        page.contains("ABO: A and B on different chromosomes assumed"),
        "{page}"
    );
    assert!(page.contains("Bombay subtype not determined: the non-secretor reading rests on FUT2 null calls that are not firm"), "{page}");
    assert!(!page.contains("Oh (Bombay)"), "{page}");
}
