//! A duplication with one breakpoint in an ACMG gene leaves a whole copy
//! of the gene, and one with both breakpoints inside is no evidence of loss
//! of function without more. Only a deletion of coding bases is counted;
//! every DUP, INV, INS or BND is listed for review.
use indexmap::IndexMap;
use og_summary::collect::{
    acmg::{Inputs, acmg_sf},
    two_hits::{DeletionInputs, SvRow},
};
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

fn object(v: &Value) -> &IndexMap<String, Value> {
    let Value::Object(v) = v else { panic!("{v:?}") };
    v
}

fn card(sv_type: &str, intragenic: Option<Vec<String>>) -> Value {
    let sv = SvRow {
        sv: "chr19:11100000-11400000".into(),
        sv_type: Some(sv_type.into()),
        gt: Some("0/1".into()),
        ps: None,
        acmg_class: Some("5".into()),
        genes: vec!["LDLR".into(), "SMARCA4".into()],
        filter_passed: Some(true),
        disrupted_genes: vec!["LDLR".into()],
        intragenic_genes: intragenic,
        caller: Some("manta".into()),
        support: None,
        common: false,
        clinical_common: Some("no".into()),
    };
    acmg_sf(&Inputs {
        assets: ASSETS,
        hits: None,
        clinical: None,
        deletions: &DeletionInputs {
            annotsv: Ok(Some(vec![sv])),
            annotsv_unclassified: None,
            annotsv_doubt: None,
            step35: Ok(None),
        },
    })
    .unwrap()
}

fn counted(card: &Value) -> usize {
    let Value::Array(rows) = &object(card)["structural"] else {
        panic!("{card:?}")
    };
    rows.len()
}

fn reasons(card: &Value) -> Vec<String> {
    let Value::Array(rows) = &object(card)["not_reported"] else {
        panic!("{card:?}")
    };
    rows.iter()
        .filter_map(|row| match object(row).get("reason") {
            Some(Value::Str(reason)) => Some(reason.clone()),
            _ => None,
        })
        .collect()
}

#[test]
fn a_duplication_with_one_breakpoint_in_ldlr_is_reviewed_not_counted() {
    for sv_type in ["DUP", "INV"] {
        let one_breakpoint = card(sv_type, Some(Vec::new()));
        assert_eq!(counted(&one_breakpoint), 0, "{sv_type}: {one_breakpoint:?}");
        let why = reasons(&one_breakpoint);
        assert!(
            why.len() == 1
                && why[0].contains("No single transcript of LDLR contains both breakpoints")
                && !why[0].contains("outside it"),
            "{sv_type}: {why:?}"
        );
    }
    // An INS or BND row has one resolved breakpoint: review, whatever the
    // column says.
    for sv_type in ["INS", "BND"] {
        for intragenic in [Some(Vec::new()), Some(vec!["LDLR".to_owned()])] {
            let one_end = card(sv_type, intragenic);
            assert_eq!(counted(&one_end), 0, "{sv_type}: {one_end:?}");
            let why = reasons(&one_end);
            assert!(
                why.len() == 1 && why[0].contains("Only one breakpoint"),
                "{sv_type}: {why:?}"
            );
        }
    }
    // A table from before the check: no proof either way, so review.
    let old = card("DUP", None);
    assert_eq!(counted(&old), 0, "{old:?}");
    assert!(reasons(&old)[0].contains("Rerun step 5"), "{old:?}");
}

#[test]
fn a_duplication_inside_ldlr_is_reviewed_without_evidence_of_disruption() {
    // Both breakpoints inside LDLR, coding sequence possibly intact: the
    // call alone does not show loss of function, so it is reviewed.
    for sv_type in ["DUP", "INV"] {
        let inside = card(sv_type, Some(vec!["LDLR".into()]));
        assert_eq!(counted(&inside), 0, "{sv_type}: {inside:?}");
        let why = reasons(&inside);
        assert!(
            why.len() == 1
                && why[0].contains("Both breakpoints")
                && why[0].contains("is not established"),
            "{sv_type}: {why:?}"
        );
    }
    // A deletion of LDLR's coding bases still counts.
    let deletion = card("DEL", None);
    assert_eq!(counted(&deletion), 1, "{deletion:?}");
    assert!(reasons(&deletion).is_empty(), "{deletion:?}");
}
