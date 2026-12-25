//! The CHIP caveat called the counted changes "a CHIP gene's published
//! classes", as if every published CHIP variant were read. Step 49 counts a
//! narrow set of classes in 13 genes: DNMT3A missense only at R882, no TET2
//! missense, so many changes the large studies count are not counted.

use og_render::notes::CHIP_NOTE;

#[test]
fn red_first_the_chip_caveat_says_its_classes_are_narrow() {
    assert!(!CHIP_NOTE.contains("published classes"), "{CHIP_NOTE}");
    assert!(
        CHIP_NOTE.contains("a narrow set of the best-known classes in 13 CHIP genes"),
        "{CHIP_NOTE}"
    );
    assert!(
        CHIP_NOTE.contains("DNMT3A missense only at R882, and no TET2 missense"),
        "{CHIP_NOTE}"
    );
    assert!(
        CHIP_NOTE.contains("many changes the large CHIP studies count are left out"),
        "{CHIP_NOTE}"
    );
    // The 35% rule is still stated.
    assert!(
        CHIP_NOTE.contains("35% VAF or more stay outside the CHIP count")
            && CHIP_NOTE.contains("Supported hotspots are listed separately for review")
            && CHIP_NOTE.contains("origin is unresolved"),
        "{CHIP_NOTE}"
    );
}
