//! A typical European sees about 4% Neanderthal from step 43, beside docs
//! that say most people carry about 2%. The caveat did not say the step's
//! figure is larger than the published totals by design.

use og_render::notes::ARCHAIC_NOTE;

#[test]
fn red_first_the_archaic_caveat_says_compare_only_within_this_step() {
    assert!(
        ARCHAIC_NOTE.contains("larger than the published per-person totals by design (2.1 times their median for the benchmark genome HG002)"),
        "{ARCHAIC_NOTE}"
    );
    assert!(
        ARCHAIC_NOTE.contains(
            "compare it only with other runs of this step, not with the usual figure of about 2%"
        ),
        "{ARCHAIC_NOTE}"
    );
}
