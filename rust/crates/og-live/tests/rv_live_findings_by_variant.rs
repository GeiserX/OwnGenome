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

fn build_from(json: &str) -> Value {
    build("S", &loads(json).expect("valid summary"), None).expect("build results")
}

fn ids(doc: &Value) -> Vec<(String, String, String)> {
    list(field(doc, "findings"))
        .iter()
        .map(|f| {
            (
                text(field(f, "id")).to_owned(),
                text(field(f, "level")).to_owned(),
                text(field(f, "card")).to_owned(),
            )
        })
        .collect()
}

fn level(doc: &Value, name: &str) -> i128 {
    int_val(field(field(doc, "levels"), name))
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
fn different_multigene_allele_remains_visible() {
    // A ClinVar row under a comma-joined gene list ("BRCA1,NBR2", with
    // spaces and an empty member) at another allele of an SF gene is a
    // finding of its own; the same allele folds into the SF finding.
    for gene in ["BRCA1,NBR2", " BRCA1 , ,NBR2 "] {
        let doc = build_from(&format!(
            r#"{{"sections": {{
              "clinical": {{"state": "ok", "data": {{"acmg_sf": {{
                "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
                "high_impact": [], "clinvar_hits": [{{"gene": "BRCA1", "variant": "chr17:43057100 C>T",
                  "genotype": "het", "significance": "Pathogenic", "stars": 3,
                  "low_confidence": false, "rule": "All P and LP"}}]}}}}}},
              "clinvar": {{"state": "ok", "data": {{"count": 2, "hits": [
                {{"chrom": "chr17", "pos": 43099999, "ref": "A", "alt": "G", "genotype": "het",
                  "gene": "{gene}", "significance": "Pathogenic", "stars": 2, "low_confidence": false}},
                {{"chrom": "chr17", "pos": 43057100, "ref": "C", "alt": "T", "genotype": "het",
                  "gene": "{gene}", "significance": "Pathogenic", "stars": 3, "low_confidence": false}}
              ]}}}}
            }}}}"#
        ));
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 2, "{gene:?}: {:?}", ids(&doc));
        assert_eq!(int_val(field(field(&doc, "levels"), "act")), 1);
        assert_eq!(int_val(field(field(&doc, "levels"), "review")), 1);
        let review = findings
            .iter()
            .find(|f| text(field(f, "level")) == "review")
            .unwrap();
        assert!(text(field(review, "id")).contains("43099999"), "{review:?}");
        let act = findings
            .iter()
            .find(|f| text(field(f, "level")) == "act")
            .unwrap();
        assert!(
            evidence_pairs(act)
                .iter()
                .any(|(k, v)| k == "ClinVar review" && v == "★★★"),
            "{act:?}"
        );
    }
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

const CPSR_BRCA1: &str = r#""cpsr": {"state": "ok", "data": {"plp": [{"gene": "BRCA1",
    "variant": "17:43057100 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
    "low_confidence": false}]}}"#;

#[test]
fn public_clinvar_record_survives_unrelated_sf_allele() {
    // Public ClinVar records: 37618 (BRCA1 chr17:43070927 C>A) is the SF
    // finding; 91623 (chr17:43091437 A>C, GENEINFO BRCA1 and LOC126862571)
    // is another allele and stays a ClinVar finding.
    let doc = build_from(
        r#"{"sections": {
          "clinical": {"state": "ok", "data": {"acmg_sf": {
            "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
            "high_impact": [], "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43070927 C>A",
              "genotype": "het", "significance": "Pathogenic", "stars": 3,
              "low_confidence": false, "rule": "All P and LP"}]}}},
          "clinvar": {"state": "ok", "data": {"count": 2, "hits": [
            {"chrom": "chr17", "pos": 43070927, "ref": "C", "alt": "A", "genotype": "het",
             "gene": "BRCA1", "significance": "Pathogenic", "stars": 3, "low_confidence": false},
            {"chrom": "chr17", "pos": 43091437, "ref": "A", "alt": "C", "genotype": "het",
             "gene": "BRCA1,LOC126862571", "significance": "Pathogenic", "stars": 2,
             "low_confidence": false}]}}
        }}"#,
    );
    let got = ids(&doc);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(
        got.iter()
            .any(|(id, lv, _)| id.starts_with("sf-brca1-chr17-43070927") && lv == "act"),
        "{got:?}"
    );
    assert!(
        got.iter()
            .any(|(id, lv, _)| id.contains("43091437") && lv == "review"),
        "{got:?}"
    );
}

#[test]
fn a_carrier_row_keeps_its_level_over_the_same_clinvar_record() {
    // The carrier list is the ClinVar record read with the gene's
    // inheritance, so a plain AR carrier stays a carrier finding with the
    // ClinVar evidence; a dominant gene's single carrier row sets no level,
    // so the ClinVar finding stands at review with the list's context.
    let hit = |gene: &str, pos: u64, r: &str, a: &str| {
        format!(
            r#"{{"chrom": "chr7", "pos": {pos}, "ref": "{r}", "alt": "{a}", "genotype": "het",
               "gene": "{gene}", "significance": "Pathogenic", "stars": 4, "low_confidence": false}}"#
        )
    };
    let row = |gene: &str, variant: &str, dominant: &str| {
        format!(
            r#"{{"gene": "{gene}", "variant": "{variant}", "genotype": "het", "zygosity": "het",
               "significance": "Pathogenic", "stars": 4, "low_confidence": false,
               "inheritance": "AR", "condition": "Cond {gene}"{dominant}}}"#
        )
    };
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 2, "hits": [{}, {}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 2, "carriers": [{}, {}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#,
        hit("CFTR", 117559590, "ATCT", "A"),
        hit("DOMG", 100, "C", "T"),
        row("CFTR", "chr7:117559590 ATCT>A", ""),
        row("DOMG", "chr7:100 C>T", r#", "dominant": "AD""#),
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 2, "{:?}", ids(&doc));
    let cftr = findings
        .iter()
        .find(|f| text(field(f, "gene")) == "CFTR")
        .unwrap();
    assert_eq!(text(field(cftr, "level")), "carrier");
    assert!(
        evidence_pairs(cftr)
            .iter()
            .any(|(k, _)| k == "ClinVar review"),
        "{cftr:?}"
    );
    let dom = findings
        .iter()
        .find(|f| text(field(f, "gene")) == "DOMG")
        .unwrap();
    assert_eq!(text(field(dom, "level")), "review");
    assert!(!text(field(dom, "text")).contains("not affected"));
    assert!(
        evidence_pairs(dom)
            .iter()
            .any(|(k, v)| k == "Carrier list" && v.contains("dominant AD")),
        "{dom:?}"
    );
}

#[test]
fn two_hit_gene_clinvar_row_folds_into_the_two_hits() {
    let doc = build_from(
        r#"{"sections": {
          "clinvar": {"state": "ok", "data": {"count": 1, "hits": [
            {"chrom": "chr5", "pos": 70951946, "ref": "C", "alt": "T", "genotype": "hom",
             "gene": "SMN1", "significance": "Pathogenic", "stars": 2, "low_confidence": false}]}},
          "carrier": {"state": "ok", "data": {"genes_on_list": 1, "carriers": [],
            "hom_or_hemizygous": [{"gene": "SMN1", "variant": "chr5:70951946 C>T",
              "genotype": "hemizygous", "zygosity": "hemizygous", "significance": "Pathogenic",
              "stars": 2, "low_confidence": false, "inheritance": "AR",
              "condition": "Spinal muscular atrophy"}],
            "set_aside": [], "two_hits": {"genes": [{"gene": "SMN1", "verdict": "biallelic",
              "variant": "chr5:70951946 C>T", "genotype": "hemizygous"}]}}}
        }}"#,
    );
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    assert_eq!(text(field(&findings[0], "id")), "two-hits-smn1");
    assert!(
        evidence_pairs(&findings[0])
            .iter()
            .any(|(k, _)| k == "ClinVar review"),
        "{:?}",
        findings[0]
    );
}

#[test]
fn completed_cpsr_has_a_visible_card_for_merged_result() {
    // Step 06's SF card (sections.acmg_sf) and CPSR report one allele while
    // step 23 has not written its card: the merged finding is filed under the
    // CPSR card, which the page shows, with the SF evidence folded in.
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "acmg_sf": {{"state": "ok", "data": {{"version": "ACMG SF v3.3", "genes_on_list": 84,
            "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
              {{"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het",
                "significance": "Pathogenic", "stars": 3, "low_confidence": false,
                "rule": "All P and LP"}}]}}}},
          {CPSR_BRCA1}
        }}}}"#
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    let f = &findings[0];
    assert_eq!(text(field(f, "card")), "cpsr");
    assert_eq!(text(field(f, "level")), "act");
    assert_eq!(list(field(f, "steps")), [Value::Str("17".into())]);
    assert!(
        evidence_pairs(f).iter().any(|(k, _)| k == "Reporting list"),
        "{f:?}"
    );
    // Both on: the SF card presents, as before.
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "clinical": {{"state": "ok", "data": {{"acmg_sf": {{"version": "ACMG SF v3.3",
            "genes_on_list": 84, "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
              {{"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het",
                "significance": "Pathogenic", "stars": 3, "low_confidence": false,
                "rule": "All P and LP"}}]}}}}}},
          {CPSR_BRCA1}
        }}}}"#
    ));
    assert_eq!(
        ids(&doc),
        [(
            "sf-brca1-chr17-43057100-c-t".to_owned(),
            "act".to_owned(),
            "clinical-filter".to_owned()
        )]
    );
}

fn gla(genotype: &str, list_key: &str, inheritance: &str, dominant: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "chrX", "pos": 101398000, "ref": "C", "alt": "T", "genotype": "het",
             "gene": "GLA", "significance": "Pathogenic", "stars": 2, "low_confidence": false}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [], "hom_or_hemizygous": [],
            "{list_key}": [{{"gene": "GLA", "variant": "chrX:101398000 C>T", "genotype": "{genotype}",
              "zygosity": "{genotype}", "significance": "Pathogenic", "stars": 2,
              "low_confidence": false, "inheritance": "{inheritance}", "condition": "Fabry disease"{dominant}}}],
            "set_aside": []}}}}
        }}}}"#
    ))
}

#[test]
fn heterozygous_xld_does_not_claim_unaffected() {
    for (inheritance, dominant) in [("XL", r#", "dominant": "XLD""#), ("XLD", "")] {
        let doc = gla("het", "carriers", inheritance, dominant);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
        let f = &findings[0];
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert_eq!(text(field(f, "card")), "carrier-list");
        assert!(!text(field(f, "text")).contains("not affected"), "{f:?}");
        assert!(!text(field(f, "title")).contains("carrier"), "{f:?}");
        assert_eq!(level(&doc, "carrier"), 0);
    }
}

#[test]
fn male_hemizygous_xld_is_still_an_act_finding() {
    let doc = gla(
        "hemizygous",
        "hom_or_hemizygous",
        "XL",
        r#", "dominant": "XLD""#,
    );
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    assert_eq!(text(field(&findings[0], "level")), "act");
    assert!(text(field(&findings[0], "text")).contains("no unchanged copy"));
}

fn cpsr_and_clinvar(cpsr_variant: &str, hits: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "cpsr": {{"state": "ok", "data": {{"plp": [{{"gene": "DEMO", "variant": "{cpsr_variant}",
            "final": "Pathogenic", "clinvar": "Pathogenic", "low_confidence": false}}]}}}},
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [{hits}]}}}}
        }}}}"#
    ))
}

fn hit13(chrom: &str, r: &str, a: &str, af: &str) -> String {
    format!(
        r#"{{"chrom": "{chrom}", "pos": 200, "ref": "{r}", "alt": "{a}", "genotype": "het",
            "gene": "DEMO", "significance": "Pathogenic", "stars": 1, "low_confidence": false, "af": {af}}}"#
    )
}

#[test]
fn indel_padding_does_not_create_another_finding() {
    let doc = cpsr_and_clinvar("13:200 AGT>AT", &hit13("chr13", "AG", "A", "null"));
    assert_eq!(ids(&doc).len(), 1, "{:?}", ids(&doc));
    assert_eq!(level(&doc, "act"), 1);
    assert_eq!(level(&doc, "review"), 0);
}

#[test]
fn mixed_case_chromosome_prefix_normalizes() {
    for cpsr in ["cHr13:200 a>g", "CHR13:200 A>G", "13:200 A>G"] {
        let doc = cpsr_and_clinvar(cpsr, &hit13("chr13", "A", "G", "null"));
        assert_eq!(ids(&doc).len(), 1, "{cpsr}: {:?}", ids(&doc));
        assert_eq!(level(&doc, "review"), 0);
    }
    // A different ALT at the same place is another variant.
    let doc = cpsr_and_clinvar("cHr13:200 A>G", &hit13("chr13", "A", "T", "null"));
    assert_eq!(ids(&doc).len(), 2, "{:?}", ids(&doc));
}

#[test]
fn merged_carrier_keeps_below_floor_warning() {
    let doc = build_from(&format!(
        r#"{{"sections": {{
          {CPSR_BRCA1},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het", "zygosity": "het",
              "significance": "Pathogenic", "stars": 3, "low_confidence": true, "inheritance": "AR",
              "condition": "Fanconi anemia", "dominant": "AD"}}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    let ev = evidence_pairs(&findings[0]);
    assert!(
        ev.iter()
            .any(|(k, v)| k == "Carrier call" && v == "low confidence: check the reads"),
        "{ev:?}"
    );
    assert!(
        ev.iter()
            .any(|(k, v)| k == "Carrier list" && v.contains("Fanconi anemia")),
        "{ev:?}"
    );
}

#[test]
fn same_structural_event_counts_once_and_small_variant_at_start_survives() {
    let doc = build_from(&format!(
        r#"{{"sections": {{
          "clinical": {{"state": "ok", "data": {{"acmg_sf": {{"version": "ACMG SF v3.3",
            "genes_on_list": 84, "high_impact_checked": false, "high_impact": [], "clinvar_hits": [],
            "structural": [{{"gene": "BRCA1", "variant": "DEL chr17:43057100-43060000",
              "acmg_class": "5", "caller": null, "support": 2, "via": null}}]}}}}}},
          "annotsv": {{"state": "ok", "data": {{"count": 1, "rows": [{{"type": "DEL",
            "sv": "17:43057100-43060000", "gt": "0/1", "length": "-2900", "acmg_class": "5",
            "genes": ["BRCA1"], "caller": "manta", "support": null, "support_callers": [],
            "exon_edge": "yes", "exon_edge_detail": "exon 2", "population_af": 0.001,
            "population_source": "gnomAD", "common": false, "annotsv_class": "5", "rule": "",
            "rule_detail": ""}}]}}}},
          {CPSR_BRCA1}
        }}}}"#
    ));
    let got = ids(&doc);
    assert_eq!(level(&doc, "act"), 2, "{got:?}");
    assert_eq!(
        got.iter().filter(|(_, lv, _)| lv == "act").count(),
        2,
        "{got:?}"
    );
    assert!(
        got.iter().any(|(id, _, _)| id.starts_with("cpsr-brca1")),
        "{got:?}"
    );
    let sv = list(field(&doc, "findings"))
        .iter()
        .find(|f| text(field(f, "id")).starts_with("sf-brca1-del"))
        .unwrap_or_else(|| panic!("{got:?}"));
    assert!(
        evidence_pairs(sv)
            .iter()
            .any(|(k, v)| k == "AnnotSV class" && v == "5"),
        "{sv:?}"
    );
}

#[test]
fn duplicate_clinvar_order_does_not_change_displayed_af() {
    let a = hit13("13", "A", "G", "0.002");
    let b = hit13("chr13", "A", "G", "0.0001");
    let pick = |hits: String| {
        let doc = cpsr_and_clinvar("13:200 A>G", &hits);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
        (
            field(&findings[0], "af").clone(),
            text(field(&findings[0], "viewer")).to_owned(),
        )
    };
    let forward = pick(format!("{a}, {b}"));
    let backward = pick(format!("{b}, {a}"));
    assert_eq!(forward, backward);
    // The highest known frequency, and the viewer spelling with chr.
    assert_eq!(forward, (Value::Float(0.002), "chr13:200".to_owned()));
}

fn gjb2(hit_condition: &str, row_condition: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "chr13", "pos": 20189359, "ref": "G", "alt": "A", "genotype": "het",
             "gene": "GJB2", "significance": "Pathogenic", "stars": 2, "low_confidence": false{hit_condition}}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "GJB2", "variant": "chr13:20189359 G>A", "genotype": "het", "zygosity": "het",
              "significance": "Pathogenic", "stars": 2, "gq": 60, "dp": 35, "low_confidence": false,
              "inheritance": "AR", "condition": "Nonsyndromic hearing loss, recessive (DFNB1A)"{row_condition}}}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#
    ))
}

#[test]
fn allele_with_a_dominant_clinvar_condition_is_not_a_carrier_result() {
    // Public ClinVar 17011 (GJB2 13:20189359 G>A, two stars) names autosomal
    // dominant hearing loss beside the recessive one.
    let cond = r#", "clinvar_condition": "Autosomal recessive nonsyndromic hearing loss 1A / Autosomal dominant nonsyndromic hearing loss 3A""#;
    for (hit, row) in [(cond, cond), (cond, "")] {
        let doc = gjb2(hit, row);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
        let f = &findings[0];
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert!(!text(field(f, "text")).contains("not affected"), "{f:?}");
        assert!(
            evidence_pairs(f)
                .iter()
                .any(|(k, v)| k == "ClinVar condition" && v.contains("dominant")),
            "{f:?}"
        );
        assert_eq!(level(&doc, "carrier"), 0);
    }
    // A recessive condition only: one carrier finding, as before.
    let rec = r#", "clinvar_condition": "Autosomal recessive nonsyndromic hearing loss 1A""#;
    let doc = gjb2(rec, rec);
    assert_eq!(
        ids(&doc),
        [(
            "carrier-gjb2-chr13-20189359-g-a".to_owned(),
            "carrier".to_owned(),
            "carrier-list".to_owned()
        )]
    );
}

#[test]
fn failed_or_stale_step_23_card_does_not_hide_the_cpsr_result() {
    let sf = r#"{"acmg_sf": {"version": "ACMG SF v3.3", "genes_on_list": 84,
        "high_impact_checked": false, "high_impact": [], "clinvar_hits": [
          {"gene": "BRCA1", "variant": "chr17:43057100 C>T", "genotype": "het",
           "significance": "Pathogenic", "stars": 3, "low_confidence": false,
           "rule": "All P and LP"}]}}"#;
    let step6 = format!(
        r#""acmg_sf": {{"state": "ok", "data": {}}}"#,
        &sf[11..sf.len() - 1]
    );
    for clinical in [
        r#""clinical": {"state": "failed"}"#.to_owned(),
        format!(r#""clinical": {{"state": "stale", "data": {sf}}}"#),
    ] {
        let doc = build_from(&format!(
            r#"{{"sections": {{ {clinical}, {step6}, {CPSR_BRCA1} }}}}"#
        ));
        assert_eq!(
            ids(&doc),
            [(
                "cpsr-brca1-17-43057100-c-t".to_owned(),
                "act".to_owned(),
                "cpsr".to_owned()
            )],
            "{clinical}"
        );
        let f = &list(field(&doc, "findings"))[0];
        assert!(
            evidence_pairs(f).iter().any(|(k, _)| k == "Reporting list"),
            "{f:?}"
        );
    }
}

#[test]
fn unsplit_alt_lists_are_not_trimmed_into_another_variant() {
    let doc = cpsr_and_clinvar("13:200 AC>T,GC", &hit13("chr13", "A", "T,G", "null"));
    assert_eq!(ids(&doc).len(), 2, "{:?}", ids(&doc));
}
