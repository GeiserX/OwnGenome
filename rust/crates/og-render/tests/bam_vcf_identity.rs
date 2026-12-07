//! A samplesheet row with an alignment and a VCF goes through
//! BAM_VCF_IDENTITY, a genotype concordance check. HTML_REPORT writes its
//! status and counts to run_manifest.tsv. When too few sites could be
//! compared (`unverified`), both reports must say at the top that the two
//! files are not confirmed to be one person, with the number of sites. A
//! `same` status, or no row at all, adds nothing.

use og_render::model::Summary;
use og_render::{html, text};

const CAVEAT: &str = "Alignment and VCF identity unverified: only 30 sites could be compared";

fn summary(identity_rows: &str) -> String {
    format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": "2026-11-06 10:00 UTC", "declared_sex": "male"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [["run", "written_utc", "2026-11-06 12:00:00 UTC"],
              ["run", "git_commit", "0123456789abcdef0123456789abcdef01234567"]{identity_rows}],
 "sections": {{
  "variants": {{"title": "Variant calling", "state": "ok", "step": "03", "source": "x", "file_date": null, "note": null,
               "data": {{"total": 20000, "pass": 14545, "snps": 11111, "indels": 6667}}}}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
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

/// The part of the report before its first chapter.
fn head(report: &str, end: &str) -> String {
    report[..report.find(end).expect("the report head ends")].to_owned()
}

#[test]
fn an_unverified_identity_is_said_at_the_top_of_both_reports() {
    let (txt, page) = render(&summary(
        r#", ["run", "bam_vcf_identity", "unverified"], ["run", "bam_vcf_identity_sites", "30"],
              ["run", "bam_vcf_identity_discordant", "0"]"#,
    ));
    let txt_head = head(&txt, "#####");
    assert!(txt_head.contains(CAVEAT), "text head:\n{txt_head}");
    assert!(
        txt_head.contains("cannot confirm that its VCF-based results"),
        "text head:\n{txt_head}"
    );
    let page_head = head(&page, "</header>");
    assert!(page_head.contains(CAVEAT), "HTML header:\n{page_head}");
}

#[test]
fn a_same_identity_or_no_check_adds_no_caveat() {
    for rows in [
        r#", ["run", "bam_vcf_identity", "same"], ["run", "bam_vcf_identity_sites", "1800"],
              ["run", "bam_vcf_identity_discordant", "12"]"#,
        "",
    ] {
        let (txt, page) = render(&summary(rows));
        assert!(!txt.contains("identity unverified"), "rows {rows:?}");
        assert!(!page.contains("identity unverified"), "rows {rows:?}");
    }
}
