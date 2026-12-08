//! A ClinVar allele classified pathogenic with low penetrance is marked.
//!
//! ClinVar writes `Pathogenic,_low_penetrance` and
//! `Likely_pathogenic,_low_penetrance` for alleles whose risk is well below
//! the gene's classic condition. The ACMG tier and the carrier list accept
//! them like any P/LP allele; until the reporting policy is settled they
//! keep their count but carry `low_penetrance`, so the reports can say so.
//! These cases run the collectors on synthetic hits with the shipped
//! `assets/`.

use indexmap::IndexMap;
use og_summary::collect::acmg::{Inputs, acmg_sf};
use og_summary::collect::carrier::Carrier;
use og_summary::collect::clinvar::{Floor, HitRecords};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

/// One step 06 hit: `gene` in GENEINFO, `clnsig` as ClinVar's class, two
/// stars and a confident heterozygous call.
fn hit(chrom: &str, pos: i128, gene: &str, clnsig: &str) -> Vec<String> {
    let info = format!(
        "GENEINFO={gene}:1;CLNSIG={clnsig};\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
    );
    [
        chrom,
        &pos.to_string(),
        ".",
        "C",
        "T",
        ".",
        "PASS",
        &info,
        "GT:GQ:DP",
        "0/1:60:35",
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect()
}

fn no_deletions() -> DeletionInputs {
    DeletionInputs {
        annotsv: Ok(None),
        step35: Ok(None),
    }
}

type Row = IndexMap<String, Value>;

/// Every row of every list in `v`, with the variant at `pos`.
fn row_at(v: &Value, pos: i128) -> Row {
    let Value::Object(m) = v else { panic!("{v:?}") };
    let at = format!(":{pos} ");
    let found: Vec<Row> = m
        .values()
        .filter_map(|x| match x {
            Value::Array(a) => Some(a),
            _ => None,
        })
        .flatten()
        .filter_map(|x| match x {
            Value::Object(o) => Some(o.clone()),
            _ => None,
        })
        .filter(|o| matches!(o.get("variant"), Some(Value::Str(s)) if s.contains(&at)))
        .collect();
    assert_eq!(found.len(), 1, "one row at {pos}: {v:?}");
    found[0].clone()
}

#[test]
fn an_acmg_hit_classified_low_penetrance_is_marked() {
    let h: Result<HitRecords, String> = Ok((
        Floor::default(),
        vec![
            hit("chr5", 112_839_000, "APC", "Pathogenic,_low_penetrance"),
            hit(
                "chr17",
                43_057_100,
                "BRCA1",
                "Likely_pathogenic,_low_penetrance",
            ),
            hit("chr13", 32_340_000, "BRCA2", "Pathogenic"),
            // One submitter's plain P/LP keeps the allele unmarked.
            hit(
                "chr17",
                7_675_000,
                "TP53",
                "Pathogenic/Likely_pathogenic,_low_penetrance",
            ),
        ],
    ));
    let d = no_deletions();
    let v = acmg_sf(&Inputs {
        assets: ASSETS,
        hits: Some(&h),
        clinical: None,
        deletions: &d,
    })
    .unwrap();
    for pos in [112_839_000, 43_057_100] {
        let m = row_at(&v, pos);
        assert_eq!(m.get("low_penetrance"), Some(&Value::Bool(true)), "{m:?}");
    }
    for pos in [32_340_000, 7_675_000] {
        let m = row_at(&v, pos);
        assert!(!m.contains_key("low_penetrance"), "{m:?}");
    }
}

#[test]
fn a_carrier_row_classified_low_penetrance_is_marked() {
    let h: Result<HitRecords, String> = Ok((
        Floor::default(),
        vec![
            hit("chr7", 117_559_590, "CFTR", "Pathogenic,_low_penetrance"),
            hit("chr15", 72_346_580, "HEXA", "Pathogenic"),
        ],
    ));
    let c = Carrier::read(ASSETS, &h, &no_deletions())
        .unwrap()
        .to_json();
    let m = row_at(&c, 117_559_590);
    assert_eq!(m.get("low_penetrance"), Some(&Value::Bool(true)), "{m:?}");
    let m = row_at(&c, 72_346_580);
    assert!(!m.contains_key("low_penetrance"), "{m:?}");
}
