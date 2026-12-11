//! Step 03 prints a count of its VCF's records when it ends. That count
//! holds RefCall (0/0) and filtered records too, so it carries the report's
//! label and note, not "Total variants".

use std::path::Path;

use og_render::notes::VARIANTS_NOTE;

#[test]
fn step_03_counts_records_with_the_reports_note() {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/03-deepvariant.sh");
    let s = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    assert!(
        !s.contains("Total variants"),
        "step 03 calls every VCF record a variant"
    );
    let count = s
        .find("echo \"  VCF records (PASS and filtered): ")
        .expect("step 03 prints its record count with the report's label");
    let note = s
        .find(&format!("echo \"  {VARIANTS_NOTE}\""))
        .unwrap_or_else(|| panic!("step 03 prints its count without the note: {VARIANTS_NOTE}"));
    assert!(note > count, "the note comes after the count it qualifies");
}
