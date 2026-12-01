//! One variant is one finding on the live site, and level counts count distinct
//! variants or events rather than per-source records.

use og_live::results::build;
use pycompat::json::{Value, loads};
use std::path::PathBuf;

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(map) => map.get(key).unwrap_or(&Value::Null),
        _ => &Value::Null,
    }
}

fn list(v: &Value) -> &[Value] {
    match v {
        Value::Array(items) => items,
        _ => &[],
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        _ => "",
    }
}

fn int_val(v: &Value) -> i128 {
    match v {
        Value::Int(n) => *n,
        _ => panic!("expected integer, got {v:?}"),
    }
}

fn evidence_pairs(f: &Value) -> Vec<(String, String)> {
    list(field(f, "evidence"))
        .iter()
        .filter_map(|row| {
            let items = list(row);
            Some((
                text(items.first()?).to_owned(),
                text(items.get(1)?).to_owned(),
            ))
        })
        .collect()
}

fn golden_all() -> Value {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/golden/summary-collect/all/all.json");
    let raw =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    loads(&raw).expect("valid summary-collect/all/all.json")
}

#[test]
fn brca1_variant_is_one_act_finding_with_all_four_sources() {
    let summary = golden_all();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));

    let brca1: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            let detail = text(field(f, "detail"));
            let id = text(field(f, "id"));
            let gene = text(field(f, "gene"));
            detail.contains("43057100") || id.contains("43057100") || gene.contains("BRCA1")
        })
        .collect();
    assert_eq!(
        brca1.len(),
        1,
        "expected one finding for BRCA1 chr17:43057100 C>T, got {}: {:?}",
        brca1.len(),
        brca1
            .iter()
            .map(|f| (
                text(field(f, "id")),
                text(field(f, "level")),
                text(field(f, "title"))
            ))
            .collect::<Vec<_>>()
    );

    let f = brca1[0];
    assert_eq!(text(field(f, "level")), "act");
    assert!(
        !text(field(f, "text")).contains("not affected"),
        "dominant/act finding must not say 'not affected': {}",
        text(field(f, "text"))
    );

    let ev = evidence_pairs(f);
    let has_sf = ev
        .iter()
        .any(|(k, v)| k == "Reporting list" || v.contains("ACMG SF"));
    let has_cpsr = ev.iter().any(|(k, _)| k.contains("CPSR"));
    let has_clinvar = ev
        .iter()
        .any(|(k, v)| k.contains("ClinVar review") || (k.contains("ClinVar") && v.contains("★★★")));
    let has_carrier = ev
        .iter()
        .any(|(k, v)| k.contains("Carrier") || v.contains("Fanconi anemia"));
    assert!(has_sf, "missing SF evidence in {ev:?}");
    assert!(has_cpsr, "missing CPSR evidence in {ev:?}");
    assert!(has_clinvar, "missing ClinVar evidence in {ev:?}");
    assert!(has_carrier, "missing carrier evidence in {ev:?}");

    // MUTYH chr1:45331556 C>T and GLA chrX:101398000 C>T also collapse to one finding each.
    let mutyh_45331556: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            text(field(f, "detail")).contains("45331556")
                || text(field(f, "id")).contains("45331556")
        })
        .collect();
    assert_eq!(
        mutyh_45331556.len(),
        1,
        "MUTYH chr1:45331556 should be one finding"
    );
    assert_eq!(text(field(mutyh_45331556[0], "level")), "act");
    assert!(!text(field(mutyh_45331556[0], "text")).contains("not affected"));

    let gla: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            text(field(f, "detail")).contains("101398000")
                || text(field(f, "id")).contains("101398000")
        })
        .collect();
    assert_eq!(gla.len(), 1, "GLA chrX:101398000 should be one finding");
    assert_eq!(text(field(gla[0], "level")), "act");

    // The act count equals the number of distinct act findings (no duplicate variants).
    let act_findings: Vec<&Value> = findings
        .iter()
        .filter(|f| text(field(f, "level")) == "act")
        .collect();
    assert_eq!(
        int_val(field(field(&doc, "levels"), "act")) as usize,
        act_findings.len()
    );
    // On all.json: 6 SF (MUTYH x2, BRCA1, GLA, MYBPC3, MSH2) + 1 CPSR-only (BRCA2)
    // + 1 two-hits (SMN1) + any non-variant act findings (SV/STR/MUC1), with zero
    // duplicates between SF, CPSR and carrier.
    let act_cpsr_brca1 = act_findings
        .iter()
        .filter(|f| text(field(f, "id")).starts_with("cpsr-brca1"))
        .count();
    assert_eq!(
        act_cpsr_brca1, 0,
        "duplicate CPSR BRCA1 act finding must not exist"
    );
}

#[test]
fn ar_only_carrier_with_no_other_source_keeps_one_carrier_finding() {
    let summary = loads(
        r#"{
          "sections": {
            "carrier": {
              "state": "ok",
              "data": {
                "genes_on_list": 1,
                "carriers": [{
                  "gene": "CFTR",
                  "variant": "chr7:117559590 ATCT>A",
                  "genotype": "het",
                  "zygosity": "het",
                  "significance": "Pathogenic",
                  "stars": 4,
                  "gq": 50,
                  "dp": 30,
                  "low_confidence": false,
                  "inheritance": "AR",
                  "condition": "Cystic fibrosis"
                }],
                "hom_or_hemizygous": [],
                "set_aside": []
              }
            }
          }
        }"#,
    )
    .unwrap();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1);
    assert_eq!(text(field(&findings[0], "level")), "carrier");
    assert!(text(field(&findings[0], "text")).contains("a carrier, not affected"));
    assert_eq!(int_val(field(field(&doc, "levels"), "carrier")), 1);
}

#[test]
fn dominant_carrier_gene_never_emits_not_affected_finding() {
    for dom in ["AD", "SD"] {
        let summary = loads(&format!(
            r#"{{
              "sections": {{
                "carrier": {{
                  "state": "ok",
                  "data": {{
                    "genes_on_list": 1,
                    "carriers": [{{
                      "gene": "BRCA1",
                      "variant": "chr17:43057100 C>T",
                      "genotype": "het",
                      "zygosity": "het",
                      "significance": "Pathogenic",
                      "stars": 3,
                      "gq": 60,
                      "dp": 35,
                      "low_confidence": false,
                      "inheritance": "AR",
                      "condition": "Fanconi anemia",
                      "dominant": "{dom}"
                    }}],
                    "hom_or_hemizygous": [],
                    "set_aside": []
                  }}
                }}
              }}
            }}"#
        ))
        .unwrap();
        let doc = build("S", &summary, None).expect("build results");
        let findings = list(field(&doc, "findings"));
        assert!(
            findings.is_empty(),
            "dominant={dom} carrier-only row should not emit a 'not affected' finding: {findings:?}"
        );
        assert_eq!(int_val(field(field(&doc, "levels"), "carrier")), 0);
    }
}

#[test]
fn comma_joined_clinvar_gene_is_excluded_when_any_member_is_in_sf_or_carrier() {
    let summary = loads(
        r#"{
          "sections": {
            "clinical": {
              "state": "ok",
              "data": {
                "acmg_sf": {
                  "version": "ACMG SF v3.3",
                  "genes_on_list": 84,
                  "high_impact_checked": false,
                  "high_impact": [],
                  "clinvar_hits": [{
                    "gene": "BRCA1",
                    "variant": "chr17:43057100 C>T",
                    "genotype": "het",
                    "significance": "Pathogenic",
                    "stars": 3,
                    "low_confidence": false,
                    "rule": "All P and LP"
                  }]
                }
              }
            },
            "clinvar": {
              "state": "ok",
              "data": {
                "count": 1,
                "hits": [{
                  "chrom": "chr17",
                  "pos": 43099999,
                  "ref": "A",
                  "alt": "G",
                  "genotype": "het",
                  "gene": "BRCA1,NBR2",
                  "significance": "Pathogenic",
                  "stars": 2,
                  "low_confidence": false
                }]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));
    assert_eq!(
        findings.len(),
        1,
        "BRCA1,NBR2 ClinVar hit should be guarded by excluded gene BRCA1: {findings:?}"
    );
    assert_eq!(int_val(field(field(&doc, "levels"), "review")), 0);
    assert_eq!(int_val(field(field(&doc, "levels"), "act")), 1);
}

#[test]
fn collision_across_chr_prefix_keeps_highest_level_and_merges_evidence() {
    let summary = loads(
        r#"{
          "sections": {
            "cpsr": {
              "state": "ok",
              "data": {
                "plp": [{
                  "gene": "BRCA2",
                  "variant": "13:32338000 G>A",
                  "final": "Likely_Pathogenic",
                  "clinvar": "Likely_pathogenic",
                  "low_confidence": false
                }]
              }
            },
            "clinvar": {
              "state": "ok",
              "data": {
                "count": 1,
                "hits": [{
                  "chrom": "chr13",
                  "pos": 32338000,
                  "ref": "G",
                  "alt": "A",
                  "genotype": "het",
                  "gene": "BRCA2",
                  "significance": "Likely pathogenic",
                  "stars": 2,
                  "low_confidence": false
                }]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let doc = build("S", &summary, None).expect("build results");
    let findings = list(field(&doc, "findings"));
    assert_eq!(
        findings.len(),
        1,
        "13:32338000 and chr13:32338000 must merge"
    );
    assert_eq!(text(field(&findings[0], "level")), "act");
    assert_eq!(int_val(field(field(&doc, "levels"), "act")), 1);
    assert_eq!(int_val(field(field(&doc, "levels"), "review")), 0);
    let ev = evidence_pairs(&findings[0]);
    assert!(
        ev.iter()
            .any(|(k, v)| k == "Class" && v == "Likely_Pathogenic"),
        "{ev:?}"
    );
    assert!(
        ev.iter().any(|(k, v)| k == "ClinVar review" && v == "★★"),
        "{ev:?}"
    );
}
