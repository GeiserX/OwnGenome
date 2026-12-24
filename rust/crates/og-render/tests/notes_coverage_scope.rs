//! The QC caveat said the gene callability card "lists" the genes that get
//! far fewer reads. The card checks only the catalog of hard-to-read genes
//! in assets/callability_genes.tsv, so a gene outside it (TP53, MLH1, most
//! actionable genes) never reaches the card, however it was read.

use og_render::notes::{COVERAGE_NOTE, COVERAGE_ON_TARGET_NOTE};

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
