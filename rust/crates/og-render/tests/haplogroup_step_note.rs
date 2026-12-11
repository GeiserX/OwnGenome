//! Steps 12 and 37 print the haplogroup in their own output, so they print
//! the report's one-line note with it: a haplogroup follows one line of
//! ancestry only and does not give ethnicity or overall ancestry. The step
//! scripts hold the note's text word for word as `og_render::notes` has it.
//! The Nextflow mitochondrial task prints the haplogroup and the note as step
//! 12 does; the Y task prints its haplogroup through `og y tree-place`, which
//! prints the note itself (og-reports ytree.rs, tested there and in the
//! y-tree-place goldens).

use std::path::Path;

use og_render::notes::{MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};

fn script(name: &str) -> String {
    repo_file(&format!("scripts/{name}"))
}

fn repo_file(rel: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .join(rel);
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

#[test]
fn step_37_prints_the_y_note_once_beside_a_current_tree_placement() {
    // og y tree-place prints the note under a placement, so step 37 adds it
    // only for a Yleaf call that the current tree did not place.
    let s = script("37-y-haplogroup.sh");
    assert!(
        s.contains(r#"if [ "$HG" != NA ] && [[ "$TREE_LINE" != *" (level "* ]]; then"#),
        "step 37 prints the note again under a placement that already has it"
    );
}

#[test]
fn the_nextflow_mito_task_prints_the_haplogroup_with_its_note() {
    let s = repo_file("modules/local/mito_haplogroup/main.nf");
    let shown = s.find("head -5 \"${meta.id}_haplogroup.txt\"");
    let note = s.find(&format!("echo \"{MT_HAPLOGROUP_NOTE}\""));
    assert!(
        matches!((shown, note), (Some(a), Some(b)) if a < b),
        "modules/local/mito_haplogroup/main.nf: the haplogroup without the note under it"
    );
}
