//! The carrier list holds autosomal recessive and X-linked genes. The
//! partner rule (a child is at risk when both partners carry a change for
//! the same condition) is true for autosomal recessive genes only. A woman
//! with one changed copy of an X-linked gene passes it to each child with a
//! 1 in 2 chance; a son who inherits it can be affected whatever her partner
//! carries, while a daughter's risk also depends on her father's X, and the
//! woman can have signs herself. Before the fix the caveat gave every row
//! the partner rule.

use og_render::notes::CARRIER_NOTE;

#[test]
fn red_first_the_carrier_caveat_separates_x_linked_genes() {
    for words in [
        "In an autosomal recessive gene, a carrier of one change is usually",
        "a child is at risk when both partners carry a disease-causing change for the same condition",
        "a woman with one changed copy passes it to each child with a 1 in 2 chance",
        "a son who inherits it can be affected whatever her partner carries",
        "the risk for a daughter also depends on the X she gets from her father",
        "have signs themselves, so a clinician should review it",
    ] {
        assert!(CARRIER_NOTE.contains(words), "{words}: {CARRIER_NOTE}");
    }
    // The partner never stops mattering for a daughter.
    assert!(
        !CARRIER_NOTE.contains("partner does not matter"),
        "{CARRIER_NOTE}"
    );
}
