//! A run that declares the sample other than male did not run step 37, so
//! the live page shows no Y haplogroup from an earlier run's files.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, dumps};

fn page(d: &Sample) -> String {
    let summary = d.collect();
    let page = og_live::results::build("S", &summary, None).unwrap();
    dumps(&page, &Dump::default()).unwrap()
}

#[test]
fn a_female_run_shows_no_earlier_y_haplogroup() {
    let d = Sample::new("live-y-stale", "S");
    put_lineage(&d);
    d.put("run_manifest.tsv", "run\tdeclared_sex\tmale\n");
    let male = page(&d);
    for shown in ["R-M269", "R-FT12345"] {
        assert!(male.contains(shown), "{shown}");
    }
    d.put("run_manifest.tsv", "run\tdeclared_sex\tfemale\n");
    let female = page(&d);
    assert!(female.contains("H1a"), "the mtDNA haplogroup stays");
    for gone in ["R-M269", "R-FT12345"] {
        assert!(!female.contains(gone), "{gone}");
    }
}
