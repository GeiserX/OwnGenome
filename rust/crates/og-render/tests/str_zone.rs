//! The intermediate range of a repeat locus names the allele in it, and
//! drops its reassurance when the other allele is above the range or not
//! sized (GeneReviews and the ACMG FMR1 standard class each allele).

use og_render::sections::str::zone_text;

fn locus(counts: &str, sizing: &str, zone: &str, label: &str) -> pycompat::json::Value {
    pycompat::json::loads(&format!(
        r#"{{"locus": "X", "repeat_count": "{counts}", "allele_sizing": "{sizing}",
            "zone": "{zone}", "zone_label": "{label}", "zone_citation": "GeneReviews"}}"#
    ))
    .unwrap()
}

const FMR1: &str = "intermediate (gray zone; not disease-causing; may expand in offspring)";
const DMPK: &str = "premutation (mutable normal; no symptoms; may expand in offspring)";

#[test]
fn the_zone_names_its_allele_when_the_other_is_normal() {
    let t = zone_text(&locus("30/50", "sized/sized", "45-54", FMR1))
        .unwrap()
        .unwrap();
    assert_eq!(t, format!("50 repeats in 45-54: {FMR1}"));
}

#[test]
fn a_full_mutation_on_the_other_allele_drops_the_reassurance() {
    let t = zone_text(&locus("50/210", "sized/sized", "45-54", FMR1))
        .unwrap()
        .unwrap();
    assert!(
        t.starts_with("50 repeats in 45-54: intermediate allele"),
        "{t}"
    );
    assert!(t.contains("the other allele is 210 repeats"), "{t}");
    assert!(!t.contains("not disease-causing"), "{t}");
}

#[test]
fn an_unsized_other_allele_drops_the_reassurance() {
    let t = zone_text(&locus("40/120", "sized/flanking_only", "35-49", DMPK))
        .unwrap()
        .unwrap();
    assert!(
        t.starts_with("40 repeats in 35-49: premutation allele"),
        "{t}"
    );
    assert!(t.contains("120 (not sized)"), "{t}");
    assert!(!t.contains("no symptoms"), "{t}");
}

#[test]
fn no_zone_gives_no_text() {
    assert_eq!(
        zone_text(&locus("20/22", "sized/sized", "", "")).unwrap(),
        None
    );
}
