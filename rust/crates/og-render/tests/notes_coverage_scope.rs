//! The QC caveat said the gene callability card "lists" the genes that get
//! far fewer reads. The card checks only the catalog of hard-to-read genes
//! in assets/callability_genes.tsv, and since step 16b measures them the
//! ACMG SF and CPIC genes, so a gene outside it never reaches the card,
//! however it was read.

use og_render::notes::{
    COVERAGE_NOTE, COVERAGE_ON_TARGET_NOTE, COVERAGE_ON_TARGET_PANEL_NOTE, COVERAGE_PANEL_NOTE,
};

/// The caveat of a genome and that of an exome.
#[test]
fn red_first_the_coverage_caveat_says_the_card_checks_a_catalog_only() {
    for note in [COVERAGE_NOTE, COVERAGE_ON_TARGET_NOTE] {
        assert!(!note.contains("card lists those"), "{note}");
        for part in [
            "checks only a catalog of hard-to-read genes (assets/callability_genes.tsv)",
            "a gene missing from the card was not necessarily read well",
        ] {
            assert!(note.contains(part), "{part:?} is not in: {note}");
        }
    }
}

/// The caveats of a run whose step 16b measured the ACMG SF and CPIC genes
/// differ from those in that scope alone.
#[test]
fn a_run_that_measured_the_clinical_genes_says_so() {
    let was = "a catalog of hard-to-read genes (assets/callability_genes.tsv)";
    let now = "the hard-to-read, ACMG SF and CPIC genes of assets/callability_genes.tsv";
    for (before, after) in [
        (COVERAGE_NOTE, COVERAGE_PANEL_NOTE),
        (COVERAGE_ON_TARGET_NOTE, COVERAGE_ON_TARGET_PANEL_NOTE),
    ] {
        assert!(before.contains(was), "{before}");
        assert_eq!(before.replace(was, now), after);
    }
}
