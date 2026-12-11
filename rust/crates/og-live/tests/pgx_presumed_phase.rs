//! An unphased DPYD call from step 27's table, read through `og summary
//! collect` into the live page: the finding and the CPIC card keep the
//! observed diplotype and the phase caveat on the recommendation-derived
//! phenotype.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, dumps};

#[test]
fn the_live_page_keeps_the_phase_caveat_of_an_unphased_dpyd_phenotype() {
    let d = Sample::new("live-dpyd-presumed", "S");
    put_cpic_unphased_dpyd(&d);
    let [diplotype, phenotype] = DPYD_PRESUMED;
    let summary = d.collect();
    let findings = og_live::results::findings(&summary).unwrap();
    let dpyd = findings
        .iter()
        .find(|f| f.section == "cpic" && f.gene.as_deref() == Some("DPYD"))
        .unwrap_or_else(|| panic!("no DPYD finding: {findings:?}"));
    assert_eq!(dpyd.title, format!("DPYD: {phenotype}"));
    let evidence = |label: &str| {
        dpyd.evidence
            .iter()
            .find(|(l, _)| l == label)
            .map(|(_, v)| v.as_str())
    };
    assert_eq!(evidence("Diplotype"), Some(diplotype), "{dpyd:?}");
    assert_eq!(evidence("Phenotype"), Some(phenotype), "{dpyd:?}");
    let page = dumps(
        &og_live::results::build("S", &summary, None).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    assert!(page.contains(phenotype), "{page}");
}
