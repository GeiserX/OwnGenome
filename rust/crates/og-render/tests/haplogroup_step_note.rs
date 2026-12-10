//! Steps 12 and 37 print the haplogroup in their own output, so they print
//! the report's one-line note with it: a haplogroup follows one line of
//! ancestry only and does not give ethnicity or overall ancestry. The step
//! scripts hold the note's text word for word as `og_render::notes` has it.

use std::path::Path;

use og_render::notes::{MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};

fn script(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../scripts")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

#[test]
fn step_12_prints_the_mitochondrial_haplogroup_note() {
    let s = script("12-mito-haplogroup.sh");
    assert!(
        s.contains(&format!("echo \"{MT_HAPLOGROUP_NOTE}\"")),
        "scripts/12-mito-haplogroup.sh prints the haplogroup without the note: {MT_HAPLOGROUP_NOTE}"
    );
}

#[test]
fn step_37_prints_the_y_haplogroup_note() {
    let s = script("37-y-haplogroup.sh");
    assert!(
        s.contains(&format!("echo \"{Y_HAPLOGROUP_NOTE}\"")),
        "scripts/37-y-haplogroup.sh prints the haplogroup without the note: {Y_HAPLOGROUP_NOTE}"
    );
}
