//! The QC caveat said the gene callability card "lists" the genes that get
//! far fewer reads. The card checks only the catalog of hard-to-read genes
//! in assets/callability_genes.tsv, so a gene outside it (BRCA1, TP53, most
//! actionable genes) never reaches the card, however it was read.

use og_render::notes::COVERAGE_NOTE;

#[test]
fn red_first_the_coverage_caveat_says_the_card_checks_a_catalog_only() {
    assert!(
        !COVERAGE_NOTE.contains("callability card lists those"),
        "{COVERAGE_NOTE}"
    );
    assert!(
        COVERAGE_NOTE
            .contains("checks only a catalog of hard-to-read genes (assets/callability_genes.tsv)"),
        "{COVERAGE_NOTE}"
    );
    assert!(
        COVERAGE_NOTE.contains("a gene missing from the card was not necessarily read well"),
        "{COVERAGE_NOTE}"
    );
}
