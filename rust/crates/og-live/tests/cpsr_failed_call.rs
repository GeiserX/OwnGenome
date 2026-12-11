//! CPSR's check of the sample's own call failed (FORMAT/FT), read through
//! `og summary collect` into the live page: no source of the allele shows
//! it at Act, and CPSR's card qualifies CPSR's own HTML report.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, dumps};

#[test]
fn a_failed_cpsr_call_check_keeps_every_source_of_the_allele_below_act() {
    let d = Sample::new("live-cpsr-ft-failed", "S");
    put_cpsr_ft_failed(&d);
    let summary = d.collect();
    let findings = og_live::results::findings(&summary).unwrap();
    let brca1: Vec<_> = findings
        .iter()
        .filter(|f| f.gene.as_deref() == Some("BRCA1"))
        .collect();
    let sections: Vec<_> = brca1.iter().map(|f| f.section).collect();
    for section in ["clinvar", "cpsr"] {
        assert!(sections.contains(&section), "{section}: {sections:?}");
    }
    for f in &brca1 {
        assert_ne!(f.level, "act", "{}: {f:?}", f.section);
    }
    let clinvar = brca1.iter().find(|f| f.section == "clinvar").unwrap();
    assert!(
        clinvar
            .evidence
            .iter()
            .any(|(_, v)| v.contains("FT LowQual")),
        "{clinvar:?}"
    );
    let page = dumps(
        &og_live::results::build("S", &summary, None).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    for fragment in [
        "low-confidence call (FT LowQual): check the reads",
        "own HTML report lists the P/LP rows without these call checks: read the 1 held here",
    ] {
        assert!(page.contains(fragment), "missing {fragment:?}");
    }
}
