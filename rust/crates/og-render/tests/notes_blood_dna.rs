//! CHIP, mosaic loss of chrY or chrX and MoChA's events are clones of blood
//! cells. Most consumer genomes are sequenced from saliva or a cheek swab,
//! which hold fewer blood cells, so a clone shows in a smaller share and is
//! missed more often. Before the fix the three caveats did not say so.

use og_render::notes::{CHIP_NOTE, MCA_NOTE, MOSAIC_NOTE};

#[test]
fn red_first_the_blood_clone_caveats_say_they_read_blood_dna() {
    for (name, note) in [
        ("CHIP_NOTE", CHIP_NOTE),
        ("MOSAIC_NOTE", MOSAIC_NOTE),
        ("MCA_NOTE", MCA_NOTE),
    ] {
        assert!(
            note.contains(
                "This reads the DNA as blood DNA: saliva or cheek-swab DNA holds fewer blood cells"
            ),
            "{name}: {note}"
        );
        assert!(note.contains("missed more often"), "{name}: {note}");
    }
}
