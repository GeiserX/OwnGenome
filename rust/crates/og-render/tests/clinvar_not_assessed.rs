//! Step 06 on a VCF with no called genotype writes no hits, only the reason
//! (`clinvar/<sample>_clinvar_screen_status.txt`); og summary collect makes
//! the ClinVar section `missing` with that reason as its note and lists it
//! under not_run. The HTML card must say "Not assessed" with the reason, not
//! "Not run", and the text report must give the reason under Steps Not Run.
//! A section missing with no note still reads "Not run".

use og_render::model::Summary;
use og_render::{html, text};

const REASON: &str = "not assessed: the VCF has no called genotype on the contigs it shares with ClinVar (no GT, or GT ./. throughout)";

const NOT_ASSESSED_BADGE: &str = ">Not assessed</span>";

fn summary(note: &str, not_run: &str) -> String {
    summary_with(note, not_run, "{}")
}

fn summary_with(note: &str, not_run: &str, data: &str) -> String {
    format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": null}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "clinvar": {{"title": "ClinVar screen", "state": "missing", "step": "06", "source": null,
               "file_date": null, "note": {note}, "data": {data}}}
 }},
 "cyp2d6": null, "not_run": [{not_run}], "not_assessed": []
}}"#
    )
}

fn render(json: &str) -> (String, String) {
    let s = Summary::parse(json).expect("a summary");
    (
        text::report(&s).expect("the text report"),
        html::report(&s).expect("the HTML report"),
    )
}

#[test]
fn a_screen_that_could_not_assess_the_sample_says_so_with_its_reason() {
    let (txt, page) = render(&summary(
        &format!("\"{REASON}\""),
        &format!("\"ClinVar screen ({REASON})\""),
    ));
    assert!(
        txt.contains(&format!("  - ClinVar screen ({REASON})")),
        "{txt}"
    );
    assert!(page.contains(NOT_ASSESSED_BADGE), "no Not assessed badge");
    assert!(
        page.contains(&format!("<div class=\"stale\">{REASON}</div>")),
        "no reason in the HTML card"
    );
}

#[test]
fn a_section_missing_with_no_note_still_reads_not_run() {
    let (_, page) = render(&summary("null", "\"ClinVar screen\""));
    assert!(!page.contains(NOT_ASSESSED_BADGE));
    assert!(page.contains(">Not run</span>"));
}

/// The always-report list step 06 read from the sample's gVCF alone: an ALT
/// call and a confident reference block.
const GVCF_LIST: &str = r#"{"deep_intronic": [
  {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G", "gene": "GENE1", "hgvs": "NM_1:c.1-500A>G",
   "clinvar_id": "1", "call": "het", "detail": "GQ 45, DP 28"},
  {"chrom": "chr1", "pos": 200, "ref": "C", "alt": "T", "gene": "GENE2", "hgvs": "NM_2:c.2-600C>T",
   "clinvar_id": "2", "call": "ref", "detail": "GQ 50 (gVCF block)"}]}"#;

#[test]
fn a_screen_not_assessed_shows_the_always_report_list_read_from_the_gvcf() {
    let (txt, page) = render(&summary_with(
        &format!("\"{REASON}\""),
        &format!("\"ClinVar screen ({REASON})\""),
        GVCF_LIST,
    ));
    let note = og_render::sections::clinvar::DEEP_INTRONIC_GVCF_NOTE;
    for (what, out) in [("text", &txt), ("HTML", &page)] {
        assert!(out.contains("GENE1"), "{what}: no ALT site\n{out}");
        assert!(out.contains("GENE2"), "{what}: no reference site\n{out}");
        assert!(out.contains("GQ 50"), "{what}: no block GQ\n{out}");
        assert!(
            out.contains("gVCF alone"),
            "{what}: not said where it came from\n{out}"
        );
    }
    assert!(txt.contains(note), "{txt}");
    // The screen itself still reads not assessed.
    assert!(page.contains(NOT_ASSESSED_BADGE), "no Not assessed badge");
    assert!(
        txt.contains(&format!("  - ClinVar screen ({REASON})")),
        "{txt}"
    );
}
