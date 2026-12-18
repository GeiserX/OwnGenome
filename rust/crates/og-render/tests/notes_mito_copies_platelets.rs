//! The mtDNA copies note says that in blood the number also depends on
//! the mix of cells: platelets carry mtDNA but no nucleus, so they add to
//! the chrM depth and not to the autosomal depth the ratio divides by.
//!
//! Before the fix the note named only the tissue and the library, so a
//! reader could take a difference between two blood samples for a change
//! in the copies of each cell. The rendered text and HTML of the note are
//! in the report-render golden `m-mito-ok`.

use og_render::notes;

#[test]
fn red_first_the_copies_note_names_the_platelet_effect() {
    let note = notes::text("MITO_COPIES_NOTE").expect("the note exists");
    assert!(
        note.contains(
            "In blood it also depends on the mix of cells: platelets carry mtDNA but no \
             nucleus, so a sample with more platelets reads higher."
        ),
        "{note}"
    );
    // The mito card still shows the note.
    let mito = notes::SECTION_NOTES
        .iter()
        .find(|(s, _)| *s == "mito")
        .expect("the mito section");
    assert!(mito.1.contains(&"MITO_COPIES_NOTE"));
}
