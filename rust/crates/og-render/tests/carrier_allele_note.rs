//! A CFTR 5T row on the carrier list says what the ClinVar card says: its
//! effect depends on the TG repeat on the same copy. Both reports and the
//! live carrier card read these lines.

use og_render::sections::carrier::lines;
use og_render::sections::clinvar::D;
use og_summary::collect::clinvar::CFTR_5T_NOTE;

fn list(extra: &str) -> Vec<String> {
    let v = pycompat::json::loads(&format!(
        r#"{{"genes_on_list": 2, "set_aside": [], "two_hits": null,
            "carriers": [
              {{"gene": "CFTR", "condition": "Cystic fibrosis", "inheritance": "AR",
                "variant": "chr7:117548628 ATT>A", "genotype": "het",
                "significance": "Pathogenic", "low_confidence": false{extra}}},
              {{"gene": "GENEB", "condition": "Synthetic condition", "inheritance": "AR",
                "variant": "chr1:100 C>T", "genotype": "het",
                "significance": "Pathogenic", "low_confidence": false}}],
            "uncertain": [
              {{"gene": "CFTR", "condition": "Cystic fibrosis", "inheritance": "AR",
                "variant": "chr7:117548700 C>T", "genotype": "het",
                "significance": "Pathogenic", "call_evidence": "Confirm the synthetic call"{extra}}}]}}"#
    ))
    .unwrap();
    lines(&D::new(&v, "carrier")).unwrap()
}

#[test]
fn a_cftr_5t_carrier_row_carries_the_tg_repeat_note() {
    let note = format!(r#", "allele_note": "{CFTR_5T_NOTE}""#);
    let out = list(&note);
    let rows: Vec<_> = out.iter().filter(|l| l.starts_with("CFTR ")).collect();
    assert_eq!(rows.len(), 2, "{out:?}");
    for row in rows {
        assert!(row.ends_with(&format!(". {CFTR_5T_NOTE}")), "{row}");
    }
    assert!(
        out.iter()
            .filter(|l| l.starts_with("GENEB "))
            .all(|l| !l.contains("5T")),
        "{out:?}"
    );
}

#[test]
fn a_row_without_the_note_is_unchanged() {
    assert!(list("").iter().all(|l| !l.contains("5T")));
}
