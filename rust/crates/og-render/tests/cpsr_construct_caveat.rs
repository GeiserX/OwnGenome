//! The CPSR block lists the P/LP rows its cDNA read check flagged, and marks
//! a row at a known lab-construct site. With that mark it says what the
//! ClinVar card and step 06's log say: the call can be real, check the reads,
//! and a flagged call there is held until a clinical test confirms it. The
//! live CPSR card reads the same lines.

use og_render::sections::cdna::{CONSTRUCT_CAVEAT, CONSTRUCT_FLAGGED_HOLD};
use og_render::sections::clinvar::D;
use og_render::sections::cpsr::lines;

fn block(construct: &str) -> Vec<String> {
    let v = pycompat::json::loads(&format!(
        r#"{{"own_class_column": false, "low_confidence": 0, "call_floor_dp": 10, "cdna_flagged": 1,
            "plp": [{{"gene": "GENEX", "variant": "21:1151 A>C", "final": "Pathogenic",
              "cdna": {{"check": "flagged", "note": "possible cDNA/transgene contamination: check the reads",
                "alt_reads": 9, "alt_clipped": 9, "ref_reads": 6, "ref_clipped": 0, "construct": {construct}}}}}]}}"#
    ))
    .unwrap();
    let dbs = pycompat::json::loads(r#"{"clinvar_release": "2026-09-28"}"#).unwrap();
    lines(&D::new(&v, "cpsr"), &D::new(&dbs, "databases")).unwrap()
}

#[test]
fn a_flagged_cpsr_row_at_a_construct_site_is_held_for_confirmation() {
    let out = block(r#""GENEX X1Y""#);
    assert!(
        out.iter()
            .any(|l| l.contains("known lab-construct site (GENEX X1Y)")),
        "{out:?}"
    );
    assert!(
        out.iter().any(|l| l.trim() == CONSTRUCT_CAVEAT),
        "the construct mark without the caveat: {out:?}"
    );
    assert!(
        out.iter().any(|l| l.trim() == CONSTRUCT_FLAGGED_HOLD),
        "a flagged row at a construct site without the hold: {out:?}"
    );
    // The caveat no longer says which cause is likelier.
    assert!(!CONSTRUCT_CAVEAT.contains("likel"), "{CONSTRUCT_CAVEAT}");
}

#[test]
fn a_flagged_cpsr_row_at_no_construct_site_gets_no_caveat() {
    let out = block("null");
    assert!(!out.iter().any(|l| l.contains(CONSTRUCT_CAVEAT)), "{out:?}");
    assert!(
        !out.iter().any(|l| l.contains(CONSTRUCT_FLAGGED_HOLD)),
        "{out:?}"
    );
}
