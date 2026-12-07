//! The blood group caveat said the ABO and RhD labels are predicted from
//! the DNA, but not that they cannot stand in for a laboratory's blood
//! typing. Transfusion and pregnancy care (anti-D, RhIG) rest on that
//! typing, and a partial D carrier can read D+ here.

use og_render::notes::BLOODTYPE_NOTE;

#[test]
fn red_first_the_blood_group_caveat_names_the_decisions_it_is_not_for() {
    assert!(
        BLOODTYPE_NOTE.contains("Not for transfusion, transplant, pregnancy or anti-D (RhIG) decisions: those need a clinical laboratory's blood typing."),
        "{BLOODTYPE_NOTE}"
    );
}
