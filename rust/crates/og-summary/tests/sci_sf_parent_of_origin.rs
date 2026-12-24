//! SDHD and SDHAF2 findings say that tumor risk depends on which parent
//! passed the variant on.
//!
//! Paraganglioma and pheochromocytoma follow mainly a variant inherited
//! from the father in these two genes; one from the mother rarely causes
//! tumors, and the international SDHx surveillance consensus applies its
//! routine screening to paternal carriers. The pipeline cannot tell which
//! parent passed a variant on, so the finding says both. The rule note
//! comes from the shipped `assets/acmg_sf.tsv`.

use og_summary::collect::acmg::{Inputs, acmg_sf};
use og_summary::collect::clinvar::{Floor, HitRecords};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

/// One step 06 hit in `gene`: Pathogenic, 2 stars, a sound het call.
fn hit(chrom: &str, pos: i128, gene: &str) -> Vec<String> {
    [
        chrom,
        &pos.to_string(),
        ".",
        "C",
        "T",
        ".",
        "PASS",
        &format!(
            "GENEINFO={gene}:1;CLNSIG=Pathogenic;\
             CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
        ),
        "GT:GQ:DP:AD",
        "0/1:50:30:15,15",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

/// The `rule_note` of the one ClinVar finding in `gene`.
fn rule_note(chrom: &str, pos: i128, gene: &str) -> Value {
    let h: Result<HitRecords, String> = Ok((Floor::default(), vec![hit(chrom, pos, gene)]));
    let d = DeletionInputs {
        annotsv: Ok(None),
        annotsv_unclassified: None,
        annotsv_doubt: None,
        step35: Ok(None),
    };
    let v = acmg_sf(&Inputs {
        assets: ASSETS,
        hits: Some(&h),
        clinical: None,
        deletions: &d,
    })
    .unwrap();
    let Value::Object(m) = &v else {
        panic!("{v:?}")
    };
    let Some(Value::Array(a)) = m.get("clinvar_hits") else {
        panic!("{v:?}")
    };
    let rows: Vec<_> = a
        .iter()
        .filter_map(|x| match x {
            Value::Object(o) if o.get("gene") == Some(&Value::Str(gene.into())) => Some(o),
            _ => None,
        })
        .collect();
    assert_eq!(rows.len(), 1, "{v:?}");
    rows[0].get("rule_note").cloned().unwrap_or(Value::Null)
}

#[test]
fn sdhd_and_sdhaf2_findings_say_the_risk_depends_on_the_parent_of_origin() {
    // GRCh38, inside each gene.
    for (chrom, pos, gene) in [
        ("chr11", 112_088_900, "SDHD"),
        ("chr11", 61_437_000, "SDHAF2"),
    ] {
        let note = rule_note(chrom, pos, gene);
        let Value::Str(note) = &note else {
            panic!("{gene}: no rule note: {note:?}")
        };
        assert!(note.contains("from the father"), "{gene}: {note}");
        assert!(note.contains("cannot tell which parent"), "{gene}: {note}");
    }
    // SDHB has no parent-of-origin effect and keeps no note.
    assert_eq!(rule_note("chr1", 17_030_000, "SDHB"), Value::Null);
}
