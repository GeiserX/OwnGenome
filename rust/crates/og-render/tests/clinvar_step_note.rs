//! Step 06 prints its count of ClinVar hits, 0 included, so it prints the
//! report's scope note with it: the screen reads only the small variants
//! ClinVar lists as P/LP, and no hit is not an all-clear. The step script
//! and the Nextflow module CLINVAR_SCREEN hold the note's text word for word
//! as `og_render::notes` has it.

use std::path::Path;

use og_render::notes::CLINVAR_SCOPE_NOTE;

#[test]
fn step_06_prints_the_clinvar_scope_note_with_its_count() {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/06-clinvar-screen.sh");
    let s = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let count = s
        .find("echo \"Count: ${HIT_COUNT} pathogenic hits\"")
        .expect("step 06 prints its hit count");
    let note = s.find(&format!("echo \"{CLINVAR_SCOPE_NOTE}\"")).unwrap_or_else(|| {
        panic!("scripts/06-clinvar-screen.sh prints its count without the note: {CLINVAR_SCOPE_NOTE}")
    });
    assert!(note > count, "the note comes after the count it qualifies");
}

#[test]
fn the_nextflow_clinvar_screen_prints_the_scope_note_with_its_count() {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../modules/local/clinvar_screen/main.nf");
    let s = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let count = s
        .find("echo \"ClinVar pathogenic hits: \\${HITS}\"")
        .expect("CLINVAR_SCREEN prints its hit count");
    let note = s.find(&format!("echo \"{CLINVAR_SCOPE_NOTE}\"")).unwrap_or_else(|| {
        panic!("modules/local/clinvar_screen/main.nf prints its count without the note: {CLINVAR_SCOPE_NOTE}")
    });
    assert!(note > count, "the note comes after the count it qualifies");
    // Once, in the task script: not in its stub or a comment.
    assert_eq!(s.matches(CLINVAR_SCOPE_NOTE).count(), 1);
}
