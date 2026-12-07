//! A class 4-5 SV whose other callers' calls leave out part of it: step 22
//! groups calls that overlap by half or more, so a second caller can vote
//! for a deletion whose exons its own call does not remove. `og summary
//! collect` writes `support_note` on such a row, and the reports show it
//! beside the caller count.

use og_render::escape::e;
use og_render::model::Summary;
use og_render::{html, text};

const NOTE: &str = "support for the region only: delly's call leaves out 400 bp of this one, so it may not delete the same exons";

fn summary(note: Option<&str>) -> Summary {
    let note = note.map_or(String::new(), |n| format!(r#", "support_note": "{n}""#));
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-21 12:00 UTC",
 "run": {{"started_utc": "2026-11-21 10:00 UTC", "declared_sex": "female"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "annotsv": {{"title": "Structural Variants, Class 4 and 5 (AnnotSV)", "state": "ok", "step": "05",
   "source": "annotsv/S1_sv_class4_5_checked.tsv", "file_date": "2026-11-21 11:00:00", "note": null,
   "data": {{"count": 1, "consensus": "sv_merged/S1_sv_consensus.vcf.gz", "consensus_note": null, "single_caller": 0,
    "exon_edge": 0, "exon_edge_checked": true, "common": 0, "downgraded": [], "rows": [
    {{"type": "DEL", "sv": "chr1:1000-2000", "acmg_class": "5", "genes": ["G1"], "caller": "manta",
     "support": 2, "support_callers": ["manta", "delly"]{note}, "exon_edge": "no", "population_af": null}}]}}}}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

#[test]
fn the_reports_say_when_support_is_for_the_region_only() {
    let s = summary(Some(NOTE));
    let txt = text::report(&s).expect("the text report");
    let page = html::report(&s).expect("the HTML report");
    assert!(
        txt.contains(&format!("support: 2 callers (manta, delly); {NOTE}")),
        "{txt}"
    );
    assert!(page.contains(&*e(NOTE)), "{page}");

    // Without the note the support reads as before.
    let plain = text::report(&summary(None)).expect("the text report");
    assert!(
        plain.contains("support: 2 callers (manta, delly)\n"),
        "{plain}"
    );
    assert!(!plain.contains("region only"), "{plain}");
}
