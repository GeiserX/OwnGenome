//! A Delly call whose RDCN neither the sex nor a Delly GT can judge keeps
//! its reason: step 05 writes the rule `depth_baseline_unknown`, which does
//! not move the call, and both reports show the rule and its reason on the
//! class 4-5 row. A row with no rule shows none.

use og_render::model::Summary;
use og_render::{html, text};

const REASON: &str = "rule depth_baseline_unknown: read depth not checked (Delly RDCN 1: with no sex and no Delly GT, 1 or 2 copies may be normal here)";

fn summary() -> Summary {
    Summary::parse(
        r#"{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-21 12:00 UTC",
 "run": {"started_utc": "2026-11-21 10:00 UTC", "declared_sex": null},
 "databases": {"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null},
 "manifest": [],
 "sections": {
  "annotsv": {"title": "Structural Variants, Class 4 and 5 (AnnotSV)", "state": "ok", "step": "05",
   "source": "annotsv/S1_sv_class4_5_checked.tsv", "file_date": "2026-11-21 11:00:00", "note": null,
   "data": {"count": 2, "consensus": null, "consensus_note": null, "single_caller": 2,
    "exon_edge": 0, "exon_edge_checked": true, "common": 0, "downgraded": [], "rows": [
    {"type": "DEL", "sv": "chrX:50000000-50005000", "acmg_class": "4", "genes": ["G1"], "caller": "delly",
     "support": 1, "support_callers": ["delly"], "exon_edge": "no", "population_af": null,
     "rule": "depth_baseline_unknown", "rule_detail": "read depth not checked (Delly RDCN 1: with no sex and no Delly GT, 1 or 2 copies may be normal here)"},
    {"type": "DEL", "sv": "chrX:60000000-60005000", "acmg_class": "4", "genes": ["G2"], "caller": "delly",
     "support": 1, "support_callers": ["delly"], "exon_edge": "no", "population_af": null,
     "rule": "", "rule_detail": ""}]}}
 },
 "cyp2d6": null, "not_run": [], "not_assessed": []
}"#,
    )
    .expect("a summary")
}

/// The block of section `sid` in the HTML report.
fn frame<'a>(page: &'a str, sid: &str) -> &'a str {
    page.split_once(&format!("id=\"{sid}\">"))
        .map_or("", |(_, rest)| {
            rest.split("</section>").next().unwrap_or("")
        })
}

#[test]
fn both_reports_show_why_a_delly_rdcn_was_not_checked() {
    let s = summary();
    let txt = text::report(&s).expect("the text report");
    let page = html::report(&s).expect("the HTML report");
    let block = frame(&page, "structural-variants");
    assert_eq!(txt.matches(REASON).count(), 1, "{txt}");
    assert_eq!(block.matches(REASON).count(), 1, "{block}");
    // The row with no rule shows none.
    assert_eq!(txt.matches("rule ").count(), 1, "{txt}");
}
