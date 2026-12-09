//! og ancient report's caveat said a genome near an ancient group "shares
//! ancestry with it, it does not descend from those people". A distance on
//! four PCA axes shows neither: different histories land on the same spot,
//! and people do descend in part from groups this step projects. Nor did
//! it say the axes are West Eurasian.

use og_ancestry::ancient::{CAVEAT, SCOPE_NOTE};

#[test]
fn red_first_the_caveat_neither_claims_nor_denies_descent() {
    assert!(!CAVEAT.contains("shares ancestry"), "{CAVEAT}");
    assert!(!CAVEAT.contains("does not descend"), "{CAVEAT}");
    assert!(
        CAVEAT.starts_with("Closeness on a PCA is genetic similarity, not descent: it neither shows nor rules out descent"),
        "{CAVEAT}"
    );
    assert!(
        SCOPE_NOTE.starts_with("The axes describe West Eurasia"),
        "{SCOPE_NOTE}"
    );
    // Each fits on one line of the 900-pixel plot at 12 px.
    assert!(CAVEAT.len() <= 120 && SCOPE_NOTE.len() <= 120);
}
