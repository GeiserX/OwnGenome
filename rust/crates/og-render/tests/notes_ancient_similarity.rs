//! The ancient PCA caveat said a genome near an ancient group "shares
//! ancestry with it and does not descend from those people". PCA closeness
//! shows neither, and the axes describe West Eurasia only.

use og_render::notes::ANCIENT_NOTE;

#[test]
fn red_first_the_ancient_caveat_says_resemblance_on_west_eurasian_axes() {
    assert!(!ANCIENT_NOTE.contains("shares ancestry"), "{ANCIENT_NOTE}");
    assert!(!ANCIENT_NOTE.contains("does not descend"), "{ANCIENT_NOTE}");
    assert!(
        ANCIENT_NOTE.contains("resembles it on these axes, which neither shows nor rules out that you descend from those people"),
        "{ANCIENT_NOTE}"
    );
    assert!(
        ANCIENT_NOTE.contains("The axes describe variation within West Eurasia: a genome with most of its ancestry from elsewhere falls at the edge, and its nearest groups say little."),
        "{ANCIENT_NOTE}"
    );
}
