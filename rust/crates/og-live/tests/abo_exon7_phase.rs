//! A lone ABO exon 7 copy without shared phase with c.261, read through
//! `og summary collect` into the live page and the family grid: each keeps
//! step 41's phase limitation, which the bare ABO phenotype loses.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, dumps};
use std::collections::HashMap;

#[test]
fn the_live_card_and_the_family_grid_keep_the_abo_phase_limitation() {
    for (open, name, note, cell) in [
        (
            true,
            "live-abo-open",
            "ABO: ABO group not determined: without shared phase with c.261",
            "not determined (group B or A: exon 7 phase not read)",
        ),
        (
            false,
            "live-abo-implied",
            "not placed by phase relative to c.261delG; only one placement adds up to two ABO alleles",
            "O (implied: exon 7 phase not read)",
        ),
    ] {
        let d = Sample::new(name, "S");
        put_abo_unplaced_exon7(&d, open);
        let summary = d.collect();
        let page = dumps(
            &og_live::results::build("S", &summary, None).unwrap(),
            &Dump::default(),
        )
        .unwrap();
        assert!(page.contains(note), "{name}: {page}");
        let members = HashMap::from([("S".to_owned(), Some(summary))]);
        let grid = dumps(
            &og_live::family::side_by_side(&["S".to_owned()], &members),
            &Dump::default(),
        )
        .unwrap();
        assert!(grid.contains(cell), "{name}: {grid}");
    }
}
