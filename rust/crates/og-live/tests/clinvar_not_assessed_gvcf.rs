//! Step 06 on a VCF with no called genotype keeps the ClinVar screen not
//! assessed, but still reads the always-report list from the sample's
//! verified gVCF alone (an ALT call and a confident reference block). The
//! Live card must show that list beside the reason, never an empty card.

use std::fs;

const REASON: &str = "not assessed: the VCF has no called genotype on the contigs it shares with ClinVar (no GT, or GT ./. throughout)";

fn summary(data: &str) -> String {
    format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": null}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "clinvar": {{"title": "ClinVar screen", "state": "missing", "step": "06", "source": null,
               "file_date": null, "note": "{REASON}", "data": {data}}}
 }},
 "cyp2d6": null, "not_run": ["ClinVar screen ({REASON})"], "not_assessed": []
}}"#
    )
}

/// The page data og live results writes for the summary.
fn live(summary: &str) -> String {
    let path = std::env::temp_dir().join(format!(
        "og-clinvar-gvcf-{}-{}.json",
        std::process::id(),
        summary.len()
    ));
    fs::write(&path, summary).unwrap();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = og_live::results::cli(&[path.to_string_lossy().into_owned()], &mut out, &mut err);
    fs::remove_file(&path).unwrap();
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&err));
    String::from_utf8(out).unwrap()
}

#[test]
fn a_screen_not_assessed_shows_the_always_report_list_read_from_the_gvcf() {
    let card = live(&summary(
        r#"{"deep_intronic": [
  {"chrom": "chr1", "pos": 100, "ref": "A", "alt": "G", "gene": "GENE1", "hgvs": "NM_1:c.1-500A>G",
   "clinvar_id": "1", "call": "het", "detail": "GQ 45, DP 28"},
  {"chrom": "chr1", "pos": 200, "ref": "C", "alt": "T", "gene": "GENE2", "hgvs": "NM_2:c.2-600C>T",
   "clinvar_id": "2", "call": "ref", "detail": "GQ 50 (gVCF block)"}]}"#,
    ));
    assert!(card.contains("gVCF alone"), "{card}");
    assert!(
        card.contains("Known deep intronic site (always reported): GENE1"),
        "{card}"
    );
    assert!(card.contains("GENE2"), "{card}");
    assert!(card.contains("GQ 50"), "{card}");
}

#[test]
fn a_screen_not_assessed_without_the_list_shows_no_lines() {
    let card = live(&summary("{}"));
    assert!(!card.contains("Known deep intronic site"), "{card}");
    assert!(!card.contains("gVCF alone"), "{card}");
}
