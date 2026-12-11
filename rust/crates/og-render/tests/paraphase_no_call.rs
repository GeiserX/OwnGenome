//! A Paraphase `no call` reaches both reports with the reason its row
//! gives, and the card's note no longer says every `no call` is one
//! haplotype at a depth that did not settle one copy or two: a GBA1 row
//! with only a fusion copy and a haplotype Paraphase could not place is
//! `no call` because that haplotype may be an intact GBA1.

use og_render::model::Summary;
use og_render::{html, text};

const DETAIL: &str = "copies of GBA1 alone (Paraphase's gene1 haplotypes); pseudogene copies 0 (gene2 haplotypes); \
    GBA1/pseudogene fusion copies 1 (fusion haplotypes, not counted as GBA1); 1 haplotype(s) not placed on either, \
    and one may be an intact GBA1 copy, so the number of GBA1 copies is not settled";

fn summary() -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-12-11 12:00 UTC",
 "run": {{"started_utc": "2026-12-11 10:00 UTC", "declared_sex": "female"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "paralogs": {{"title": "Paralog genes (Paraphase)", "state": "ok", "step": "35b",
               "source": "paralogs/S1_paraphase_copy_number.tsv", "file_date": "2026-12-11 11:00:00",
               "note": null,
               "data": {{"genes": [{{"gene": "GBA1", "copy_number": ".", "status": "no call",
                                     "detail": "{DETAIL}"}}],
                        "variants": {{}}}}}}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

#[test]
fn a_gba1_no_call_gives_its_reason_and_the_note_does_not_overrule_it() {
    let s = summary();
    let txt = text::report(&s).expect("the text report");
    assert!(
        txt.contains(&format!("  GBA1: . (no call); {DETAIL}\n")),
        "{txt}"
    );
    let page = html::report(&s).expect("the HTML report");
    assert!(
        page.contains("the number of GBA1 copies is not settled"),
        "{page}"
    );
    for report in [&txt, &page] {
        assert!(
            report.contains("did not settle that copy") && report.contains("the row says why"),
            "{report}"
        );
        assert!(!report.contains("means it saw one haplotype"), "{report}");
    }
}
