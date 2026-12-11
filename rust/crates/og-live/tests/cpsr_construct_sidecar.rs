//! The live CPSR findings and card read the construct marks from step 17's
//! read-check table through the collector: a clear row at a known
//! lab-construct site carries the site caveat, a flagged one there the hold
//! too, and a flagged row at no site neither.

#[allow(dead_code)]
#[path = "../../og-summary/tests/port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use og_live::results;
use og_summary::{CONSTRUCT_CAVEAT, CONSTRUCT_FLAGGED_HOLD};

/// Step 17's read-check table as `og cdna check --cpsr --construct` writes it
/// for `put_cpsr`'s P/LP rows: BRCA2 clear and MSH2 flagged, each at the
/// construct site named (empty: none), and BRCA1 flagged at no site.
fn put_cpsr_construct_sidecar(d: &Sample, brca2_site: &str, msh2_site: &str) {
    let header = "chrom\tpos\tref\talt\talt_reads\talt_clipped\tref_reads\tref_clipped\tcdna_check\tcdna_note\tconstruct_site";
    let note = "possible cDNA/transgene contamination: check the reads";
    d.put(
        "cpsr/S_cpsr_cdna_check.tsv",
        format!(
            "{header}\n\
             13\t32340300\tG\tA\t12\t0\t10\t0\tclear\t\t{brca2_site}\n\
             2\t47800000\tA\tG\t9\t8\t11\t0\tflagged\t{note}\t{msh2_site}\n\
             17\t43045700\tC\tT\t10\t9\t8\t0\tflagged\t{note}\t\n"
        ),
    );
}

fn evidence(f: &results::FindingView, label: &str) -> Option<String> {
    f.evidence
        .iter()
        .find(|(l, _)| l == label)
        .map(|(_, v)| v.clone())
}

#[test]
fn live_cpsr_construct_marks_come_from_the_read_check_table() {
    let d = Sample::new("live-cpsr-construct", "S");
    put_cpsr(&d);
    put_cpsr_construct_sidecar(&d, "BRCA2 TEST SITE", "MSH2 TEST SITE");
    let summary = d.collect();
    let found = results::findings(&summary).unwrap();
    let cpsr = |gene: &str| {
        found
            .iter()
            .find(|f| f.section == "cpsr" && f.gene.as_deref() == Some(gene))
            .unwrap_or_else(|| {
                panic!(
                    "no CPSR finding for {gene}: {:?}",
                    found
                        .iter()
                        .map(|f| (&f.section, &f.gene))
                        .collect::<Vec<_>>()
                )
            })
    };
    // Clear at a site: its reads and the site caveat, no hold.
    let brca2 = cpsr("BRCA2");
    assert_eq!(
        evidence(brca2, "Known lab-construct site").as_deref(),
        Some(CONSTRUCT_CAVEAT)
    );
    assert!(
        evidence(brca2, "cDNA read check")
            .is_some_and(|r| r.contains("known lab-construct site (BRCA2 TEST SITE): clear")),
        "{:?}",
        brca2.evidence
    );
    assert_eq!(evidence(brca2, "Held for confirmation"), None);
    // Flagged at a site: the caveat and the hold.
    let msh2 = cpsr("MSH2");
    assert_eq!(
        evidence(msh2, "Known lab-construct site").as_deref(),
        Some(CONSTRUCT_CAVEAT)
    );
    assert_eq!(
        evidence(msh2, "Held for confirmation").as_deref(),
        Some(CONSTRUCT_FLAGGED_HOLD)
    );
    // Flagged at no site: its reads, neither note.
    let brca1 = cpsr("BRCA1");
    assert!(evidence(brca1, "cDNA read check").is_some());
    assert_eq!(evidence(brca1, "Known lab-construct site"), None);
    assert_eq!(evidence(brca1, "Held for confirmation"), None);
}
