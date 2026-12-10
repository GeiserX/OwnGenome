//! A contaminating mitochondrial lineage shows up as heteroplasmy: its
//! haplogroup alleles sit at about the contamination level (that is how
//! Haplocheck finds it). When Haplocheck has not shown the chrM calls to be
//! free of a second lineage (it said YES, could not tell, or has not checked
//! the current calls), both reports put a caveat in front of the
//! heteroplasmy count. On YES the collector flags every heteroplasmic row
//! `possible_contamination`, and the reports name the flag.

use og_render::model::Summary;
use og_render::sections::mito::{HETEROPLASMY_CAVEAT, POSSIBLE_CONTAMINATION};
use og_render::{html, text};

const YES: &str = "Haplocheck found evidence of mixed mitochondrial lineages. The origin of disease-associated variants is unresolved.";

fn summary(note: Option<&str>, flagged: bool) -> Summary {
    let note = note.map_or(String::new(), |n| {
        format!(r#""contamination_note": "{n}","#)
    });
    let flag = if flagged {
        r#", "possible_contamination": true"#
    } else {
        ""
    };
    Summary::parse(&format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{"mito": {{"state": "ok", "source": "mito/TEST_chrM_filtered.vcf.gz", "data": {{
    {note}
    "pass": 30, "heteroplasmic": 1, "heteroplasmy_floor": 0.05,
    "heteroplasmic_origin_edge": 0, "heteroplasmic_low_af": 0,
    "origin_edge_regions": ["m.1-500", "m.16000-16569"], "low_af_ceiling": 0.1,
    "polyc_heteroplasmic": [], "polyc_tracts": ["m.303-315", "m.16184-16193"],
    "heteroplasmic_sites": [{{"pos": 11778, "ref": "G", "alt": "A", "af": 0.12, "origin_edge": false, "low_af": false{flag}}}],
    "annotation": {{"source": "mito/TEST_chrM_annotated.tsv", "clinvar": "2026-11-01", "gnomad": "v3.1", "clinvar_plp": 0,
      "variants": [{{"pos": "11778", "ref": "G", "alt": "A", "af": "0.12", "clinvar_significance": ".", "clinvar_review": ".", "clinvar_condition": ".", "gnomad_af_hom": ".", "gnomad_af_het": ".", "polyc": false, "origin_edge": false, "low_af": false{flag}}}]}}
 }}}}}}, "not_run": [], "not_assessed": []}}"#
    ))
    .expect("summary")
}

fn html_text(s: &str) -> String {
    s.replace("&#x27;", "'")
}

#[test]
fn mixed_lineages_put_the_caveat_before_the_count_and_flag_each_row() {
    let s = summary(Some(YES), true);
    let txt = text::report(&s).expect("text report");
    let page = html_text(&html::report(&s).expect("HTML report"));
    let caveat = txt.find(HETEROPLASMY_CAVEAT).expect("text caveat");
    let count = txt
        .find("Heteroplasmic (AF 0.05 to 0.95")
        .expect("text count");
    assert!(caveat < count, "the caveat comes before the count: {txt}");
    let caveat = page.find(HETEROPLASMY_CAVEAT).expect("HTML caveat");
    let count = page
        .find("Heteroplasmic (AF 0.05 to 0.95")
        .expect("HTML count");
    assert!(caveat < count, "the caveat comes before the count: {page}");
    assert!(
        txt.contains("chrM:11778 G>A  AF 0.12") && txt.contains(POSSIBLE_CONTAMINATION),
        "{txt}"
    );
    assert!(page.contains(POSSIBLE_CONTAMINATION), "{page}");
}

#[test]
fn an_unchecked_lineage_gets_the_caveat_and_a_clean_check_none() {
    let unchecked = "Haplocheck has not checked these chrM calls (no mito/<id>_haplocheck.txt; run step 12 after step 20). The origin of disease-associated variants is unresolved.";
    let s = summary(Some(unchecked), false);
    let txt = text::report(&s).expect("text report");
    let page = html_text(&html::report(&s).expect("HTML report"));
    assert!(txt.contains(HETEROPLASMY_CAVEAT), "{txt}");
    assert!(page.contains(HETEROPLASMY_CAVEAT), "{page}");
    assert!(
        !txt.contains(POSSIBLE_CONTAMINATION),
        "no row flag without YES: {txt}"
    );
    // Haplocheck NO: no contamination_note, no caveat.
    let s = summary(None, false);
    let txt = text::report(&s).expect("text report");
    let page = html_text(&html::report(&s).expect("HTML report"));
    assert!(!txt.contains(HETEROPLASMY_CAVEAT), "{txt}");
    assert!(!page.contains(HETEROPLASMY_CAVEAT), "{page}");
}
