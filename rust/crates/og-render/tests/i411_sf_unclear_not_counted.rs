//! A secondary-findings row whose own assessment says "result unclear" is
//! never counted, whatever the gene's rule.
//!
//! A single-allele rule ("All P and LP", or GLA's and OTC's "All hemi,
//! het, homozygous P and LP") used to count a ClinVar P/LP row even when
//! the genotype check had rated it unclear, so the reports and the live
//! page said the rule counts it beside "result unclear; confirm with
//! clinical testing". Every row here is synthetic.

use og_render::sections::acmg_sf::{clinvar_count, counted};
use og_render::sections::clinvar::D;

const UNCLEAR: &str = "result unclear; confirm with clinical testing";

fn row(gene: &str, variant: &str, genotype: &str, outcome: Option<&str>) -> String {
    let assessed = outcome.map_or(String::new(), |o| {
        format!(
            r#","interpretation":"{UNCLEAR}","clinical_assessment":{{"version":5,"outcome":"{o}","witness":[]}}"#
        )
    });
    format!(
        r#"{{"gene":"{gene}","variant":"{variant}","genotype":"{genotype}","clinvar_sig":"Pathogenic","rule":"All hemi, het, homozygous P and LP"{assessed}}}"#
    )
}

#[test]
fn red_first_an_unclear_single_allele_row_is_not_counted() {
    let rows = [
        // A GLA het the genotype check rated unclear.
        row("GLA", "chrX:101398000 A>T", "het", Some("unclear")),
        // The same with no assessment: counted, as before.
        row("OTC", "chrX:38400000 G>A", "het", None),
        // An unknown genotype was already held for review.
        row("GLA", "chrX:101399000 C>T", "unknown", Some("unclear")),
    ];
    let sf = pycompat::json::loads(&format!(
        r#"{{"clinvar_hits":[{}],"high_impact":[]}}"#,
        rows.join(",")
    ))
    .unwrap();
    let d = D::new(&sf, "acmg_sf");
    assert_eq!(counted(&d).unwrap(), [false, true, false]);
    let (reported, suffix) = clinvar_count(&d).unwrap();
    assert_eq!(reported, 1);
    assert_eq!(suffix, ", 2 findings need review");
}
