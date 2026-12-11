//! A CFTR carrier assessment that holds R117H, in both reports: the rows
//! keep the observed copies but say that R117H depends on its poly-T
//! tract, which the assessment does not read, so they never read as plain
//! cystic fibrosis. Another gene's pair keeps the plain wording.

use og_render::escape::e;
use og_render::model::Summary;
use og_render::{html, text};
use og_summary::collect::phase::{TWO, TWO_R117H};

fn summary(sections: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{"schema_version": 2, "sample": "TEST", "generated_utc": "2026-12-01 12:00 UTC",
 "run": {{"started_utc": null, "declared_sex": "male"}},
 "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [], "sections": {{{sections}}}, "not_run": [], "not_assessed": []}}"#
    ))
    .expect("summary")
}

#[test]
fn both_reports_name_the_poly_t_limit_of_a_cftr_r117h_assessment() {
    // Public CFTR R117H and F508del sites with synthetic calls and a
    // synthetic trans witness; no step 09 tract reading.
    let s = summary(
        r#""carrier": {"state": "ok", "source": "carrier/TEST_carrier.tsv", "data": {
            "genes_on_list": 3, "set_aside": [], "uncertain": [], "two_hits": [],
            "carriers": [
              {"gene": "CFTR", "condition": "Cystic fibrosis", "inheritance": "AR",
               "variant": "chr7:117530975 G>A", "genotype": "het", "significance": "Pathogenic",
               "clinical_assessment": {"version": 7, "outcome": "trans",
                   "witness": ["chr7:117530975 G>A", "chr7:117559590 ATCT>A"]}},
              {"gene": "DEMO", "condition": "Demo condition", "inheritance": "AR",
               "variant": "chr1:110 A>G", "genotype": "het", "significance": "Pathogenic",
               "clinical_assessment": {"version": 7, "outcome": "trans",
                   "witness": ["chr1:110 A>G", "chr1:111 C>T"]}}
            ],
            "hom_or_hemizygous": [
              {"gene": "CFTR", "condition": "Cystic fibrosis", "inheritance": "AR",
               "variant": "chr7:117530975 G>A", "genotype": "hom", "significance": "Pathogenic",
               "clinical_assessment": {"version": 4, "outcome": "hom",
                   "witness": ["chr7:117530975 G>A"]}}
            ]
        }}"#,
    );
    let txt = text::report(&s).expect("text report");
    let page = html::report(&s).expect("HTML report");
    let pair = format!("; {TWO_R117H} (chr7:117530975 G>A and chr7:117559590 ATCT>A)");
    let hom = format!("; {TWO_R117H} (chr7:117530975 G>A)");
    let demo = format!("; {TWO} (chr1:110 A>G and chr1:111 C>T)");
    for (out, escape) in [(&txt, false), (&page, true)] {
        let shown = |t: &str| {
            if escape {
                e(t).into_owned()
            } else {
                t.to_owned()
            }
        };
        for want in [&pair, &hom, &demo] {
            assert!(out.contains(&shown(want)), "missing {want} in {out}");
        }
        // The R117H rows never carry the plain wording.
        assert!(
            !out.contains(&shown(&format!("; {TWO} (chr7:"))),
            "plain wording on an R117H row in {out}"
        );
    }
}
