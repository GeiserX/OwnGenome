//! The carrier list holds autosomal recessive and X-linked genes. The
//! partner rule (a child is at risk when a partner carries a change in the
//! same gene) is true for autosomal recessive genes only. A woman with one
//! changed copy of an X-linked gene passes it to each son with a 1 in 2
//! chance whatever the partner carries, and can have signs herself. Before
//! the fix the caveat gave every row the partner rule.

use og_render::notes::CARRIER_NOTE;

#[test]
fn red_first_the_carrier_caveat_separates_x_linked_genes() {
    assert!(
        CARRIER_NOTE.contains("In an autosomal recessive gene, a carrier of one change is usually"),
        "{CARRIER_NOTE}"
    );
    assert!(
        CARRIER_NOTE.contains("In an X-linked gene the partner does not matter"),
        "{CARRIER_NOTE}"
    );
    assert!(
        CARRIER_NOTE.contains("passes it to each son with a 1 in 2 chance"),
        "{CARRIER_NOTE}"
    );
    assert!(
        CARRIER_NOTE.contains("have signs themselves, so a clinician should review it"),
        "{CARRIER_NOTE}"
    );
}
