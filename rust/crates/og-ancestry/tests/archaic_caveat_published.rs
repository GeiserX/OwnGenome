//! Step 43's figure joins the Altai and Vindija segments and skips Chen et
//! al.'s call-set filters and CpG mask, so it runs above the published
//! per-person totals by design (2.1 times their median for HG002, docs/43).
//! The caveat of og archaic report did not say so.

use og_ancestry::archaic::CAVEAT;

#[test]
fn red_first_the_caveat_says_the_figure_is_larger_than_published_by_design() {
    assert!(
        CAVEAT.contains("joins the Altai and Vindija segments"),
        "{CAVEAT}"
    );
    assert!(
        CAVEAT.contains("larger than their per-person totals by design (2.1 times their median for the benchmark genome HG002)"),
        "{CAVEAT}"
    );
    assert!(
        CAVEAT.contains("compare it only with other runs of this step"),
        "{CAVEAT}"
    );
}
