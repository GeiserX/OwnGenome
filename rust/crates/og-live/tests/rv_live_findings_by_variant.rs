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

#[test]
fn dmd_x_linked_finding_has_a_clinical_follow_up_instead_of_a_carrier_plan() {
    let fixture = r#"{"sections":{
        "carrier":{"state":"ok","data":{"carriers":[{
            "gene":"DMD","variant":"chrX:32000001 A>C","genotype":"het","inheritance":"XL",
            "significance":"Pathogenic","condition":"Duchenne and Becker muscular dystrophy",
            "clinvar_condition":"Duchenne muscular dystrophy"
        }],"hom_or_hemizygous":[],"set_aside":[]}},
        "clinvar":{"state":"ok","data":{"count":1,"hits":[{
            "chrom":"chrX","pos":32000001,"ref":"A","alt":"C","genotype":"het",
            "gene":"DMD","significance":"Pathogenic","stars":2,"low_confidence":false
        }]}}
    }}"#;
    let doc = build_from(fixture);
    let findings = list(field(&doc, "findings"));
    let [dmd] = findings else {
        panic!("{findings:?}")
    };
    assert_eq!(text(field(dmd, "level")), "review");
    let lede = text(field(dmd, "text"));
    assert!(
        lede.contains("can have signs") && lede.contains("cardiac assessment"),
        "{dmd:?}"
    );
    // X-linked transmission does not depend on a partner.
    assert!(lede.contains("each son a 1 in 2 chance"), "{lede}");
    let plan = format!("{:?}", field(dmd, "plan"));
    assert!(
        !plan.contains("not affected") && !plan.contains("partner"),
        "{plan}"
    );
    let overview = og_live::results::overview(&loads(fixture).unwrap()).unwrap();
    let lead = text(field(&overview, "lead"));
    assert!(lead.contains("DMD"), "{overview:?}");
    assert!(
        !lead.contains("partner") && !lead.contains("not affected"),
        "{lead}"
    );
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
fn brca1_variant_is_one_review_finding_with_all_four_sources() {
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
    // The combined allele is unphased, and CPSR reports disagreement and
    // flagged reads. The merged finding keeps those reasons for review.
    assert_eq!(text(field(f, "level")), "review");
    assert!(
        !text(field(f, "text")).contains("not affected"),
        "the BRCA1 review must not say 'not affected': {}",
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
    assert_eq!(text(field(mutyh_45331556[0], "level")), "review");
    assert!(!text(field(mutyh_45331556[0], "text")).contains("not affected"));

    let gla: Vec<&Value> = findings
        .iter()
        .filter(|f| {
            text(field(f, "detail")).contains("101398000")
                || text(field(f, "id")).contains("101398000")
        })
        .collect();
    assert_eq!(gla.len(), 1, "GLA chrX:101398000 should be one finding");
    // This saved row has unknown genotype and an unclear phase assessment.
    assert_eq!(text(field(gla[0], "level")), "review");
    assert!(text(field(gla[0], "text")).contains("Confirm with clinical testing"));

    // The act count equals the number of distinct act findings (no duplicate variants).
    let act_findings: Vec<&Value> = findings
        .iter()
        .filter(|f| text(field(f, "level")) == "act")
        .collect();
    assert_eq!(
        int_val(field(field(&doc, "levels"), "act")) as usize,
        act_findings.len()
    );
    let act_brca1 = act_findings
        .iter()
        .filter(|f| {
            text(field(f, "id")) == "variant-17-43057100-c-t"
                || list(field(f, "aliases"))
                    .iter()
                    .any(|a| text(a).starts_with("cpsr-brca1"))
        })
        .count();
    assert_eq!(
        act_brca1, 0,
        "the unresolved BRCA1 variant must have no separate Act finding"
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
    assert!(text(field(&findings[0], "text")).contains("heterozygous carrier finding in CFTR"));
    assert_eq!(int_val(field(field(&doc, "levels"), "carrier")), 1);
}

#[test]
fn one_changed_copy_of_a_dominant_gene_is_worth_a_look_and_no_carrier_result() {
    // A summary older than the marks has none: the page knows the gene.
    for (group, gene, dominant, level) in [
        ("uncertain", "PTPN11", r#","dominant":"AD""#, "review"),
        ("carriers", "PTPN11", r#","dominant":"SD""#, "review"),
        ("carriers", "PTPN11", "", "review"),
        ("carriers", "DEMO", "", "carrier"),
    ] {
        let fixture = format!(
            r#"{{"sections":{{
            "carrier":{{"state":"ok","data":{{"hom_or_hemizygous":[],"set_aside":[],"{group}":[{{
                "gene":"{gene}","variant":"chr12:112450004 A>C","genotype":"het","inheritance":"AR",
                "significance":"Pathogenic","stars":2,"condition":"Noonan syndrome"{dominant}}}]}}}},
            "clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
                "chrom":"chr12","pos":112450004,"ref":"A","alt":"C","genotype":"het","gene":"{gene}",
                "significance":"Pathogenic","stars":2,"low_confidence":false}}]}}}}}}}}"#
        );
        let doc = build_from(&fixture);
        let [f] = list(field(&doc, "findings")) else {
            panic!("{doc:?}")
        };
        assert_eq!(
            text(field(f, "level")),
            level,
            "{gene} {group} {dominant}: {f:?}"
        );
        let overview = og_live::results::overview(&loads(&fixture).unwrap()).unwrap();
        let lead = text(field(&overview, "lead"));
        let said = format!("{lead} {f:?}");
        assert_eq!(said.contains("not affected"), level == "carrier", "{said}");
        assert_eq!(lead.contains("A carrier of"), level == "carrier", "{lead}");
        assert!(!lead.contains("carrier:"), "a doubled word: {lead}");
    }
}

/// The page lists the 50 best-reviewed ClinVar hits. The carrier row of a
/// dominant gene past them has no ClinVar finding that stands for it, so it
/// shows on its own, and so does one of a gene that overlaps a dominant one.
#[test]
fn a_dominant_genes_call_past_the_listed_hits_still_shows() {
    let hits: Vec<String> = (0..52)
        .map(|i| {
            format!(
                r#"{{"chrom":"chr7","pos":{},"ref":"A","alt":"C","genotype":"het","gene":"DEMO{i}",
                "significance":"Pathogenic","stars":2,"low_confidence":false}}"#,
                1000 + i
            )
        })
        .collect();
    let row = |i: usize, mark: &str| {
        format!(
            r#"{{"gene":"DEMO{i}","variant":"chr7:{} A>C","genotype":"het","inheritance":"AR",
            "significance":"Pathogenic","stars":2,"condition":"Demo condition",{mark}}}"#,
            1000 + i
        )
    };
    let doc = build_from(&format!(
        r#"{{"sections":{{
        "clinvar":{{"state":"ok","data":{{"count":52,"hits":[{}]}}}},
        "carrier":{{"state":"ok","data":{{"carriers":[],"hom_or_hemizygous":[],"set_aside":[],
            "uncertain":[{},{},{}]}}}}}}}}"#,
        hits.join(","),
        row(0, r#""dominant":"AD""#),
        row(50, r#""dominant":"AD""#),
        row(51, r#""dominant_gene":"DEMOD""#),
    ));
    let of = |gene: &str| -> Vec<(String, String)> {
        list(field(&doc, "findings"))
            .iter()
            .filter(|f| text(field(f, "gene")) == gene)
            .map(|f| {
                (
                    text(field(f, "level")).into(),
                    text(field(f, "text")).into(),
                )
            })
            .collect()
    };
    for (gene, words) in [
        ("DEMO0", "ClinVar lists this change"),
        (
            "DEMO50",
            "DEMO50 also has a dominant or semidominant condition",
        ),
        (
            "DEMO51",
            "ClinVar gives the change to DEMOD too, which has a dominant",
        ),
    ] {
        let [(level, said)] = &of(gene)[..] else {
            panic!("{gene}: {:?}", of(gene))
        };
        assert_eq!(level, "review", "{gene}");
        assert!(said.contains(words), "{gene}: {said}");
        assert!(!said.contains("not affected"), "{gene}: {said}");
    }
}

#[test]
fn one_smn1_copy_says_what_was_not_assessed_and_never_not_affected() {
    let fixture = r#"{"sections":{
        "paralogs":{"state":"ok","data":{"genes":[{"gene":"SMN1","copy_number":1,"status":"called"}]}}}}"#;
    let doc = build_from(fixture);
    let [f] = list(field(&doc, "findings")) else {
        panic!("{doc:?}")
    };
    let words = text(field(f, "text"));
    assert!(
        words.contains("suggests a carrier")
            && words.contains("Small variants in the remaining copy are not assessed"),
        "{words}"
    );
    let overview = og_live::results::overview(&loads(fixture).unwrap()).unwrap();
    let said = format!("{f:?} {overview:?}");
    assert!(!said.contains("not affected"), "{said}");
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
        let [f] = findings else {
            panic!("dominant={dom}: the row has no ClinVar finding, so it is shown: {findings:?}")
        };
        assert_eq!(text(field(f, "level")), "review", "dominant={dom}");
        assert!(
            !format!("{f:?}").contains("not affected"),
            "dominant={dom} carrier-only row should not emit a 'not affected' finding: {f:?}"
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
            .any(|(id, lv, _)| id.starts_with("variant-17-43070927") && lv == "act"),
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
          "clinvar": {{"state": "ok", "data": {{"count": 3, "hits": [{}, {}, {}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 3, "carriers": [{}, {}, {}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#,
        hit("CFTR", 117559590, "ATCT", "A"),
        hit("DOMG", 100, "C", "T"),
        hit("DEMOA, DEMOB", 200, "C", "T"),
        row("CFTR", "chr7:117559590 ATCT>A", ""),
        row("DOMG", "chr7:100 C>T", r#", "dominant": "AD""#),
        row("DEMOA", "chr7:200 C>T", ""),
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 3, "{:?}", ids(&doc));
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
    let multi_gene = findings
        .iter()
        .find(|f| text(field(f, "gene")) == "DEMOA, DEMOB")
        .unwrap();
    assert_eq!(text(field(multi_gene, "level")), "review");
    assert_eq!(text(field(multi_gene, "card")), "clinvar");
}

#[test]
fn a_saved_dominant_carrier_row_with_held_evidence_stays_in_review() {
    let summary = r#"{"sections": {
      "carrier": {"state": "ok", "data": {"genes_on_list": 1, "carriers": [{
        "gene": "DEMOA", "variant": "chr7:150 C>T", "genotype": "het", "zygosity": "het",
        "condition": "Synthetic condition", "inheritance": "AR", "dominant": "AD",
        "significance": "Pathogenic", "stars": 3, "low_confidence": true,
        "call_evidence": "Genotyping array call. Confirm with clinical testing"
      }], "hom_or_hemizygous": [], "set_aside": []}}}
    }"#;
    let doc = build_from(summary);
    assert_eq!(
        ids(&doc),
        [(
            "variant-7-150-c-t".into(),
            "review".into(),
            "carrier-list".into()
        )]
    );
    let finding = &list(field(&doc, "findings"))[0];
    assert!(text(field(finding, "title")).starts_with("Unconfirmed variant"));
    assert!(text(field(finding, "text")).contains("Confirm with clinical testing"));

    let measured = summary.replace(
        r#", "low_confidence": true,
        "call_evidence": "Genotyping array call. Confirm with clinical testing""#,
        r#", "low_confidence": false"#,
    );
    // No ClinVar finding stands for a sound call either, so it is shown too.
    let doc = build_from(&measured);
    assert_eq!(
        ids(&doc),
        [(
            "variant-7-150-c-t".into(),
            "review".into(),
            "carrier-list".into()
        )]
    );
    let finding = &list(field(&doc, "findings"))[0];
    assert!(text(field(finding, "text")).contains("not read as a carrier result"));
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
    assert_eq!(text(field(&findings[0], "level")), "review");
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
            "variant-17-43057100-c-t".to_owned(),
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
    assert_eq!(text(field(&findings[0], "level")), "review");
    assert!(text(field(&findings[0], "text")).contains("confirm with clinical testing"));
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
    // The event is one finding for a doctor. The small variant at its start
    // stays a finding of its own; CPSR is its only source and its row names
    // no condition, so it is worth a look.
    assert_eq!(level(&doc, "act"), 1, "{got:?}");
    assert_eq!(
        got.iter().filter(|(_, lv, _)| lv == "act").count(),
        1,
        "{got:?}"
    );
    assert!(
        got.iter()
            .any(|(id, lv, _)| id.starts_with("variant-17-") && lv == "review"),
        "{got:?}"
    );
    let sv = list(field(&doc, "findings"))
        .iter()
        .find(|f| text(field(f, "id")).starts_with("event-17-"))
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

fn one_hit(gene: &str, hit_condition: &str, row_condition: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "chr13", "pos": 20189359, "ref": "G", "alt": "A", "genotype": "het",
             "gene": "{gene}", "significance": "Pathogenic", "stars": 2, "low_confidence": false{hit_condition}}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "{gene}", "variant": "chr13:20189359 G>A", "genotype": "het", "zygosity": "het",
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
        let doc = one_hit("DEMO", hit, row);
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
    // A recessive condition only: one carrier finding, in a gene no list
    // marks. In GJB2 one changed copy can cause a dominant condition.
    let rec = r#", "clinvar_condition": "Autosomal recessive nonsyndromic hearing loss 1A""#;
    assert_eq!(level(&one_hit("GJB2", rec, rec), "carrier"), 0);
    let doc = one_hit("DEMO", rec, rec);
    assert_eq!(
        ids(&doc),
        [(
            "variant-13-20189359-g-a".to_owned(),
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
                "variant-17-43057100-c-t".to_owned(),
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

/// A CPSR P/LP row and a ClinVar P/LP record of one allele. The CPSR row
/// names no condition for its class; the ClinVar record names its own
/// condition and has its own review status. The gap in the CPSR row does not
/// lower what the ClinVar record supports: the finding stays for a doctor,
/// titled with the ClinVar condition.
#[test]
fn a_cpsr_call_without_a_condition_keeps_the_level_of_the_clinvar_record() {
    const CPSR: &str = r#""cpsr": {"state": "ok", "data": {"plp": [{"gene": "DEMO",
        "variant": "13:200 A>G", "final": "Pathogenic", "authority": "ClinVar",
        "clinvar": "Pathogenic", "cpsr": "Pathogenic", "genotype": "heterozygous",
        "inheritance": "AD", "low_confidence": false}]}}"#;
    let clinvar = |low_confidence: bool| {
        format!(
            r#""clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [{{"chrom": "chr13",
                "pos": 200, "ref": "A", "alt": "G", "genotype": "het", "gene": "DEMO",
                "significance": "Pathogenic", "stars": 2, "low_confidence": {low_confidence},
                "clinvar_condition": "Demo syndrome 1"}}]}}}}"#
        )
    };
    let doc = build_from(&format!(
        r#"{{"sections": {{ {CPSR}, {} }}}}"#,
        clinvar(false)
    ));
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 1, "{:?}", ids(&doc));
    let f = &findings[0];
    assert_eq!(text(field(f, "level")), "act", "{f:?}");
    assert_eq!(text(field(f, "card")), "cpsr", "{f:?}");
    assert_eq!(text(field(f, "title")), "Demo syndrome 1 (DEMO)", "{f:?}");
    let said = text(field(f, "text"));
    assert!(
        said.contains("ClinVar classifies this allele as pathogenic for Demo syndrome 1."),
        "{said}"
    );
    assert!(!said.contains("does not say which condition"), "{said}");
    assert_eq!((level(&doc, "act"), level(&doc, "review")), (1, 0));
    assert!(
        evidence_pairs(f)
            .iter()
            .any(|(k, v)| k == "ClinVar condition" && v == "Demo syndrome 1"),
        "{f:?}"
    );

    // Control: the CPSR row alone names no condition, so it stays worth a
    // look under its own title.
    let alone = build_from(&format!(r#"{{"sections": {{ {CPSR} }}}}"#));
    let f = &list(field(&alone, "findings"))[0];
    assert_eq!(text(field(f, "level")), "review", "{f:?}");
    assert_eq!(text(field(f, "title")), "CPSR P/LP variant (DEMO)");
    assert_eq!(level(&alone, "act"), 0);

    // Control: a ClinVar record whose call needs confirmation does not lift
    // the CPSR row.
    let held = build_from(&format!(
        r#"{{"sections": {{ {CPSR}, {} }}}}"#,
        clinvar(true)
    ));
    assert_eq!(ids(&held).len(), 1, "{:?}", ids(&held));
    assert_eq!(level(&held, "act"), 0, "{:?}", ids(&held));

    // Control: a confident ClinVar call whose read check flagged it (possible
    // cDNA or lab-construct contamination) needs confirmation too: it does
    // not lift the CPSR row or name its condition.
    let flagged = build_from(&format!(
        r#"{{"sections": {{ {CPSR}, {} }}}}"#,
        clinvar(false).replace(
            r#""clinvar_condition": "Demo syndrome 1""#,
            r#""clinvar_condition": "Demo syndrome 1",
                "cdna": {"check": "flagged", "note": "possible cDNA/transgene contamination: check the reads",
                  "alt_reads": "12", "alt_clipped": "9", "ref_reads": "30", "ref_clipped": "1", "construct": null}"#
        )
    ));
    assert_eq!(ids(&flagged).len(), 1, "{:?}", ids(&flagged));
    assert_eq!(level(&flagged, "act"), 0, "{:?}", ids(&flagged));
    let f = &list(field(&flagged, "findings"))[0];
    assert_eq!(text(field(f, "title")), "CPSR P/LP variant (DEMO)", "{f:?}");
    // The same record with a read check that passed still lifts it.
    let passed = build_from(&format!(
        r#"{{"sections": {{ {CPSR}, {} }}}}"#,
        clinvar(false).replace(
            r#""clinvar_condition": "Demo syndrome 1""#,
            r#""clinvar_condition": "Demo syndrome 1", "cdna": {"check": "clear", "note": "",
                  "alt_reads": "12", "alt_clipped": "0", "ref_reads": "30", "ref_clipped": "0", "construct": null}"#
        )
    ));
    assert_eq!(level(&passed, "act"), 1, "{:?}", ids(&passed));

    // Control: a ClinVar record of another allele does not lift it either.
    let other = build_from(&format!(
        r#"{{"sections": {{ {CPSR}, {} }}}}"#,
        clinvar(false).replace(r#""alt": "G""#, r#""alt": "T""#)
    ));
    assert_eq!(ids(&other).len(), 2, "{:?}", ids(&other));
    assert_eq!(level(&other, "act"), 0, "{:?}", ids(&other));
}

#[test]
fn unsplit_alt_lists_are_not_trimmed_into_another_variant() {
    let doc = cpsr_and_clinvar("13:200 AC>T,GC", &hit13("chr13", "A", "T,G", "null"));
    assert_eq!(ids(&doc).len(), 2, "{:?}", ids(&doc));
}

fn one_copy(gene: &str, chrom: &str, pos: u64, r: &str, a: &str, condition: &str) -> Value {
    build_from(&format!(
        r#"{{"sections": {{
          "clinvar": {{"state": "ok", "data": {{"count": 1, "hits": [
            {{"chrom": "{chrom}", "pos": {pos}, "ref": "{r}", "alt": "{a}", "genotype": "het",
             "gene": "{gene}", "significance": "Pathogenic", "stars": 1, "low_confidence": false,
             "clinvar_condition": "{condition}"}}]}}}},
          "carrier": {{"state": "ok", "data": {{"genes_on_list": 1, "carriers": [
            {{"gene": "{gene}", "variant": "{chrom}:{pos} {r}>{a}", "genotype": "het", "zygosity": "het",
              "significance": "Pathogenic", "stars": 1, "gq": 60, "dp": 35, "low_confidence": false,
              "inheritance": "AR", "condition": "Cond {gene}", "clinvar_condition": "{condition}"}}],
            "hom_or_hemizygous": [], "set_aside": []}}}}
        }}}}"#
    ))
}

#[test]
fn semidominant_clinvar_condition_is_not_a_carrier_result() {
    // Public ClinVar 13675 (ALPL chr1:21563219 G>A) and 4852199 (COL4A3
    // chr2:227259852 GC>G) name semidominant conditions.
    for (gene, chrom, pos, r, a, condition) in [
        (
            "ALPL",
            "chr1",
            21563219,
            "G",
            "A",
            "Semidominant ALPL-related disorders",
        ),
        (
            "COL4A3",
            "chr2",
            227259852,
            "GC",
            "G",
            "Autosomal semidominant COL4A3-related disorders",
        ),
        ("DEMO", "chr3", 100, "C", "T", "Semi-dominant demo disorder"),
    ] {
        let doc = one_copy(gene, chrom, pos, r, a, condition);
        let findings = list(field(&doc, "findings"));
        assert_eq!(findings.len(), 1, "{gene}: {:?}", ids(&doc));
        let f = &findings[0];
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert!(!text(field(f, "text")).contains("not affected"), "{f:?}");
        assert!(
            evidence_pairs(f)
                .iter()
                .any(|(k, v)| k == "ClinVar condition" && v == condition),
            "{f:?}"
        );
    }
    let doc = one_copy(
        "DEMO",
        "chr3",
        100,
        "C",
        "T",
        "Autosomal recessive demo disorder",
    );
    assert_eq!(
        text(field(&list(field(&doc, "findings"))[0], "level")),
        "carrier"
    );
}

mod util;

const CPSR_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:17:30Z", "trace": {"task_id": 31, "name": "CLINICAL:CPSR (DEMO-001)", "process": "CLINICAL:CPSR", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348960000, "complete": 1767349050000}}"#;
const CLINVAR_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:06:30Z", "trace": {"task_id": 9, "name": "CLINICAL:CLINVAR_SCREEN (DEMO-001)", "process": "CLINICAL:CLINVAR_SCREEN", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767348360000, "complete": 1767348390000}}"#;
const FILTER_SUBMITTED: &str = r#"{"event": "process_submitted", "utcTime": "2026-01-02T10:18:00Z", "trace": {"task_id": 32, "name": "CLINICAL:CLINICAL_FILTER (DEMO-001)", "process": "CLINICAL:CLINICAL_FILTER", "tag": "DEMO-001", "status": "SUBMITTED"}}"#;
const FILTER_DONE: &str = r#"{"event": "process_completed", "utcTime": "2026-01-02T10:19:00Z", "trace": {"task_id": 32, "name": "CLINICAL:CLINICAL_FILTER (DEMO-001)", "process": "CLINICAL:CLINICAL_FILTER", "tag": "DEMO-001", "status": "COMPLETED", "exit": 0, "start": 1767349080000, "complete": 1767349140000}}"#;

/// `gate` and `findingsNow` of assets/live/person.js, on a state and the
/// results the server sends.
fn findings_now(state: &Value, results: &Value) -> Vec<(String, String, String)> {
    let steps: std::collections::HashMap<String, String> = list(field(state, "steps"))
        .iter()
        .map(|s| {
            (
                text(field(s, "step")).to_owned(),
                text(field(s, "state")).to_owned(),
            )
        })
        .collect();
    let cards: Vec<&Value> = list(field(results, "chapters"))
        .iter()
        .flat_map(|ch| list(field(ch, "sections")).iter())
        .collect();
    let shows = |c: &Value| {
        let known: Vec<&str> = list(field(c, "steps"))
            .iter()
            .filter_map(|s| steps.get(text(s)).map(String::as_str))
            .collect();
        let missing = text(field(c, "state")) == "missing";
        if known.contains(&"done") {
            !missing
        } else if known
            .iter()
            .any(|s| matches!(*s, "running" | "waiting" | "failed"))
        {
            false
        } else {
            known.is_empty() && !missing
        }
    };
    list(field(results, "findings"))
        .iter()
        .filter(|f| {
            cards
                .iter()
                .find(|c| text(field(c, "id")) == text(field(f, "card")))
                .is_some_and(|c| shows(c))
        })
        .map(|f| {
            (
                text(field(f, "id")).to_owned(),
                text(field(f, "level")).to_owned(),
                text(field(f, "card")).to_owned(),
            )
        })
        .collect()
}

const CPSR_SUBMITTED: &str = r#"{"event": "process_submitted", "utcTime": "2026-01-02T10:16:00Z", "trace": {"task_id": 31, "name": "CLINICAL:CPSR (DEMO-001)", "process": "CLINICAL:CPSR", "tag": "DEMO-001", "status": "SUBMITTED"}}"#;

/// One live server on a run with `summary` and the fixture events plus
/// `extra`: its state.json and results.json, and the server.
struct LiveRun {
    srv: og_live::server::Server,
    state: Value,
    results: Value,
    _w: util::Work,
}

impl LiveRun {
    fn new(name: &str, summary: &str, extra: &[&str]) -> Self {
        let w = util::Work::new(name);
        util::make_root(&w);
        util::write(&w.root().join(util::RUN).join("summary.json"), summary);
        let ev = util::fixture_events();
        util::store(
            &w,
            util::RUN,
            &ev.iter().map(String::as_str).collect::<Vec<_>>(),
        );
        util::store(&w, util::RUN, extra);
        let mut c = util::config(&w);
        c.results = Some(og_live::results::FNS);
        let srv = util::start(c);
        let p = srv.port();
        let state = util::get(p, &format!("/runs/{}/state.json", util::RUN)).json();
        let results = util::get(p, &format!("/runs/{}/results.json", util::RUN)).json();
        LiveRun {
            srv,
            state,
            results,
            _w: w,
        }
    }

    fn step(&self, n: &str) -> String {
        list(field(&self.state, "steps"))
            .iter()
            .find(|s| text(field(s, "step")) == n)
            .map(|s| text(field(s, "state")).to_owned())
            .unwrap_or_default()
    }

    fn finding(&self, id: &str) -> &Value {
        list(field(&self.results, "findings"))
            .iter()
            .find(|f| text(field(f, "id")) == id)
            .unwrap_or_else(|| panic!("no {id}: {:?}", ids(&self.results)))
    }

    fn page(&self, id: &str) -> u16 {
        util::get(
            self.srv.port(),
            &format!("/runs/{}/finding/{id}/", util::RUN),
        )
        .status
    }
}

// An older clinical summary still reads ok while the run's step 23 is
// submitted but not done; steps 06 and 17 are done.
const BRCA1_RERUN: &str = r#"{"databases": {}, "sections": {
  "clinical": {"state": "ok", "step": "23", "data": {"variants": 1, "acmg_sf": {
    "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
    "high_impact": [], "clinvar_hits": [{"gene": "BRCA1", "variant": "chr17:43057100 C>T",
      "genotype": "het", "significance": "Pathogenic", "stars": 3, "low_confidence": false,
      "rule": "All P and LP"}]}}},
  "cpsr": {"state": "ok", "step": "17", "data": {"plp": [{"gene": "BRCA1",
    "variant": "17:43057100 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
    "low_confidence": false}]}}}}"#;

const BRCA1_ID: &str = "variant-17-43057100-c-t";

#[test]
fn a_finished_cpsr_finding_shows_while_step_23_waits_in_a_live_rerun() {
    for (extra, card) in [
        (vec![CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED], "cpsr"),
        (
            vec![CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED, FILTER_DONE],
            "clinical-filter",
        ),
    ] {
        let run = LiveRun::new(&format!("rv-steps-{card}"), BRCA1_RERUN, &extra);
        assert_eq!(
            (run.step("06"), run.step("17")),
            ("done".to_owned(), "done".to_owned())
        );
        assert_eq!(
            run.step("23") == "done",
            card == "clinical-filter",
            "step 23: {}",
            run.step("23")
        );
        let shown: Vec<_> = findings_now(&run.state, &run.results)
            .into_iter()
            .filter(|(_, lv, _)| lv == "act")
            .collect();
        assert_eq!(
            shown,
            [(BRCA1_ID.to_owned(), "act".to_owned(), card.to_owned())],
            "{card}"
        );
        let ev = evidence_pairs(run.finding(BRCA1_ID));
        assert!(ev.iter().any(|(k, _)| k == "Reporting list"), "{ev:?}");
        assert!(
            ev.iter().any(|(k, _)| k.contains("CPSR") || k == "Class"),
            "{ev:?}"
        );
    }
}

#[test]
fn a_finding_link_holds_while_the_run_finishes_step_23() {
    // The link the page gives while step 23 waits, the one it gives once
    // step 23 is done, and the per-source ids of before all open the one
    // finding in both states; a guessed id does not.
    let waiting = LiveRun::new(
        "rv-link-waiting",
        BRCA1_RERUN,
        &[CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED],
    );
    let done = LiveRun::new(
        "rv-link-done",
        BRCA1_RERUN,
        &[CLINVAR_DONE, CPSR_DONE, FILTER_SUBMITTED, FILTER_DONE],
    );
    let act = |run: &LiveRun| {
        findings_now(&run.state, &run.results)
            .into_iter()
            .filter(|(_, lv, _)| lv == "act")
            .map(|(id, _, card)| (id, card))
            .collect::<Vec<_>>()
    };
    let (before, after) = (act(&waiting), act(&done));
    assert_eq!(before.len(), 1, "{before:?}");
    assert_eq!(after.len(), 1, "{after:?}");
    assert_ne!(before[0].1, after[0].1, "the presenting card changes");
    assert_eq!(before[0].0, after[0].0, "the link stays");
    for run in [&waiting, &done] {
        let f = run.finding(&before[0].0);
        let aliases: Vec<&str> = list(field(f, "aliases")).iter().map(text).collect();
        for old in ["cpsr-brca1-17-43057100-c-t", "sf-brca1-chr17-43057100-c-t"] {
            assert!(aliases.contains(&old), "{aliases:?}");
        }
        for id in [
            before[0].0.as_str(),
            "cpsr-brca1-17-43057100-c-t",
            "sf-brca1-chr17-43057100-c-t",
        ] {
            assert_eq!(run.page(id), 200, "{id}");
        }
        // Control: an id no finding has or had stays 404 for an adult.
        assert_eq!(run.page("variant-17-43057101-c-t"), 404);
        assert_eq!(run.page("cpsr-brca1-17-1-c-t"), 404);
    }
}

#[test]
fn a_held_act_never_hides_the_finished_review_of_the_same_allele() {
    // Step 06 is done and step 17 is submitted; CPSR's older result names
    // the same CHEK2 allele as the current ClinVar screen. No SF or carrier
    // result reads it.
    let summary = r#"{"databases": {}, "sections": {
      "clinvar": {"state": "ok", "step": "06", "data": {"count": 1, "hits": [
        {"chrom": "chr22", "pos": 28695869, "ref": "AG", "alt": "A", "genotype": "het",
         "gene": "CHEK2", "significance": "Pathogenic", "stars": 3, "low_confidence": false}]}},
      "cpsr": {"state": "ok", "step": "17", "data": {"plp": [{"gene": "CHEK2",
        "variant": "22:28695869 AG>A", "final": "Pathogenic", "clinvar": "Pathogenic",
        "low_confidence": false}]}}}}"#;
    let id = "variant-22-28695869-ag-a";
    let held = LiveRun::new("rv-held-act", summary, &[CLINVAR_DONE, CPSR_SUBMITTED]);
    assert_eq!(
        (held.step("06"), held.step("17")),
        ("done".to_owned(), "waiting".to_owned())
    );
    assert_eq!(
        findings_now(&held.state, &held.results),
        [(id.to_owned(), "review".to_owned(), "clinvar".to_owned())]
    );
    // The held CPSR call is not shown as a current call.
    let ev = evidence_pairs(held.finding(id));
    assert!(!ev.iter().any(|(k, _)| k.starts_with("CPSR")), "{ev:?}");
    assert_eq!(held.page("cpsr-chek2-22-28695869-ag-a"), 200);
    // Once step 17 is done, CPSR's act presents it, under the same id.
    let done = LiveRun::new(
        "rv-held-act-done",
        summary,
        &[CLINVAR_DONE, CPSR_SUBMITTED, CPSR_DONE],
    );
    assert_eq!(done.step("17"), "done");
    assert_eq!(
        findings_now(&done.state, &done.results),
        [(id.to_owned(), "act".to_owned(), "cpsr".to_owned())]
    );
    assert!(
        evidence_pairs(done.finding(id))
            .iter()
            .any(|(k, _)| k == "ClinVar review"),
        "{:?}",
        done.finding(id)
    );
    // Without step states (og live results), the act presents, as before.
    let doc = build_from(summary);
    assert_eq!(
        ids(&doc),
        [(id.to_owned(), "act".to_owned(), "cpsr".to_owned())]
    );
}

// A deletion and a duplication AnnotSV reads over one BRCA1 interval share
// the old AnnotSV id (it has no SV type); the SF row reads the duplication.
// Two ClinVar breakends at one locus share an old id the same way.
const SHARED_OLD_IDS: &str = r#"{"databases": {}, "sections": {
  "clinical": {"state": "ok", "step": "23", "data": {"acmg_sf": {"version": "ACMG SF v3.3",
    "genes_on_list": 84, "high_impact_checked": false, "high_impact": [], "clinvar_hits": [],
    "structural": [{"gene": "BRCA1", "variant": "DUP chr17:43057100-43060000",
      "acmg_class": "5", "caller": null, "support": 2, "via": null}]}}},
  "annotsv": {"state": "ok", "step": "46", "data": {"count": 2, "rows": [
    {"type": "DEL", "sv": "chr17:43057100-43060000", "gt": "0/1", "length": "-2900",
     "acmg_class": "5", "genes": ["BRCA1"], "caller": "manta", "support": null,
     "support_callers": [], "exon_edge": "yes", "exon_edge_detail": "exon 2",
     "population_af": 0.001, "population_source": "gnomAD", "common": false,
     "annotsv_class": "5", "rule": "", "rule_detail": ""},
    {"type": "DUP", "sv": "chr17:43057100-43060000", "gt": "0/1", "length": "2900",
     "acmg_class": "5", "genes": ["BRCA1"], "caller": "manta", "support": null,
     "support_callers": [], "exon_edge": "yes", "exon_edge_detail": "exon 2",
     "population_af": 0.001, "population_source": "gnomAD", "common": false,
     "annotsv_class": "5", "rule": "", "rule_detail": ""}]}},
  "clinvar": {"state": "ok", "step": "06", "data": {"count": 2, "hits": [
    {"chrom": "chr1", "pos": 120, "ref": "A", "alt": "A]chr2:100]", "genotype": "het",
     "gene": "GENEA", "significance": "Pathogenic", "stars": 2, "low_confidence": false},
    {"chrom": "chr1", "pos": 120, "ref": "A", "alt": "A[chr2:100[", "genotype": "het",
     "gene": "GENEA", "significance": "Pathogenic", "stars": 2, "low_confidence": false}]}}}}"#;

fn aliases(f: &Value) -> Vec<&str> {
    list(field(f, "aliases")).iter().map(text).collect()
}

#[test]
fn an_old_id_two_findings_shared_opens_neither() {
    let run = LiveRun::new("rv-shared-old-ids", SHARED_OLD_IDS, &[]);
    let findings = list(field(&run.results, "findings"));
    let del = run.finding("event-17-43057100-43060000-del");
    let dup = run.finding("event-17-43057100-43060000-dup");
    let ends: Vec<&Value> = findings
        .iter()
        .filter(|f| text(field(f, "id")).starts_with("variant-1-120-"))
        .collect();
    assert_eq!(ends.len(), 2, "{:?}", ids(&run.results));
    assert_ne!(field(ends[0], "id"), field(ends[1], "id"));
    for old in [
        "sv-chr17-43057100-43060000",
        "clinvar-genea-chr1-120-a-a-chr2-100",
    ] {
        for f in findings {
            assert!(!aliases(f).contains(&old), "{old} on {f:?}");
        }
        // The normal not-found answer, never another finding.
        assert_eq!(run.page(old), 404, "{old}");
    }
    // An old id only one finding had still opens it; the new ids open too.
    assert!(
        aliases(dup).contains(&"sf-brca1-dup-chr17-43057100-43060000"),
        "{dup:?}"
    );
    assert!(aliases(del).is_empty(), "{del:?}");
    for id in [
        "sf-brca1-dup-chr17-43057100-43060000",
        "event-17-43057100-43060000-del",
        "event-17-43057100-43060000-dup",
        text(field(ends[0], "id")),
        text(field(ends[1], "id")),
    ] {
        assert_eq!(run.page(id), 200, "{id}");
    }
}

#[test]
fn two_long_alleles_that_share_a_32_bit_digest_stay_two_findings() {
    // These two keys give the same 32-bit SHA-1 prefix once cut to an id.
    let alts = [
        format!("{}AGAATCAAC", "C".repeat(90)),
        format!("{}ATTACTAGT", "C".repeat(90)),
    ];
    let hit = |alt: &str| {
        format!(
            r#"{{"chrom": "chr1", "pos": 100, "ref": "A", "alt": "{alt}", "genotype": "het",
              "gene": "GENEA", "significance": "Pathogenic", "stars": 2, "low_confidence": false}}"#
        )
    };
    let mut seen = Vec::new();
    for (a, b) in [(&alts[0], &alts[1]), (&alts[1], &alts[0])] {
        let doc = build_from(&format!(
            r#"{{"sections": {{"clinvar": {{"state": "ok", "data": {{"count": 2, "hits": [{}, {}]}}}}}}}}"#,
            hit(a),
            hit(b)
        ));
        let mut got: Vec<String> = ids(&doc).into_iter().map(|(id, _, _)| id).collect();
        assert_eq!(got.len(), 2, "{got:?}");
        assert_ne!(got[0], got[1]);
        for id in &got {
            assert!(og_live::plugins::valid_finding_id(id), "{id}");
        }
        got.sort();
        seen.push(got);
    }
    // The ids do not depend on the order of the rows.
    assert_eq!(seen[0], seen[1]);
}

#[test]
fn a_held_cpsr_match_keeps_the_supported_heterozygote_under_review() {
    // Synthetic recessive gene: one sound het call and one held array call.
    let doc = build_from(
        r#"{"sections": {"cpsr": {"state": "ok", "data": {"plp": [
          {"gene": "DEMO", "variant": "13:200 A>G", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false},
          {"gene": "DEMO", "variant": "13:300 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false,
           "call_evidence": "Genotyping array call"}]}}}}"#,
    );
    let findings = list(field(&doc, "findings"));
    assert_eq!(findings.len(), 2, "{findings:?}");
    for (title, level) in [
        ("CPSR recessive finding (DEMO)", "review"),
        ("Unconfirmed CPSR match in DEMO", "review"),
    ] {
        let finding = findings
            .iter()
            .find(|f| text(field(f, "title")) == title)
            .unwrap_or_else(|| panic!("{title}: {findings:?}"));
        assert_eq!(text(field(finding, "level")), level, "{finding:?}");
    }
    let supported = findings
        .iter()
        .find(|f| text(field(f, "title")) == "CPSR recessive finding (DEMO)")
        .unwrap();
    assert!(
        text(field(supported, "text")).contains("needs confirmation"),
        "{supported:?}"
    );

    let single = build_from(
        r#"{"sections": {"cpsr": {"state": "ok", "data": {"plp": [
          {"gene": "BLM", "variant": "15:200 A>G", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false}]}}}}"#,
    );
    let findings = list(field(&single, "findings"));
    assert_eq!(findings.len(), 1, "{findings:?}");
    assert_eq!(text(field(&findings[0], "level")), "carrier");
    assert_eq!(
        text(field(&findings[0], "title")),
        "Possible carrier finding (BLM)"
    );

    // Two sound calls still need phase review.
    let doc = build_from(
        r#"{"sections": {"cpsr": {"state": "ok", "data": {"plp": [
          {"gene": "DEMO", "variant": "13:200 A>G", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false},
          {"gene": "DEMO", "variant": "13:300 C>T", "final": "Pathogenic", "clinvar": "Pathogenic",
           "genotype": "het", "inheritance": "AR", "low_confidence": false,
           "call_evidence": null}]}}}}"#,
    );
    let findings = list(field(&doc, "findings"));
    assert!(
        findings
            .iter()
            .all(|f| !text(field(f, "title")).starts_with("Possible carrier")),
        "{findings:?}"
    );
}

#[test]
fn a_held_call_stays_visible_beside_a_rule_or_mismatch_reason() {
    // Held synthetic calls with a review condition, an exclusion with a
    // condition mismatch, and an exclusion with no other evidence fields.
    let doc = build_from(
        r#"{"sections": {"clinical": {"state": "ok", "data": {"acmg_sf": {
          "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
          "high_impact": [], "clinvar_hits": [], "not_reported": [
            {"gene": "GENEA", "variant": "chr1:100 C>T", "genotype": "unknown",
             "source": "ClinVar", "rule_condition": "Needs case evidence",
             "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
             "reason": "Needs case evidence"},
            {"gene": "GENEB", "variant": "chr2:200 G>A", "genotype": "unknown",
             "source": "ClinVar", "condition_not_acmg": true,
             "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
             "reason": "Outside the counted regions"},
            {"gene": "GENEC", "variant": "chr3:300 A>G", "genotype": "unknown",
             "source": "ClinVar",
             "call_evidence": "No genotype quality or read depth. Confirm with clinical testing",
             "reason": "Outside the counted transcript segment"}]}}}}}"#,
    );
    let findings = list(field(&doc, "findings"));
    for (gene, lead) in [
        ("GENEA", "Needs case evidence"),
        ("GENEB", "Outside the counted regions"),
        ("GENEC", "Outside the counted transcript segment"),
    ] {
        let f = findings
            .iter()
            .find(|f| text(field(f, "title")).starts_with(gene))
            .unwrap_or_else(|| panic!("{gene}: {findings:?}"));
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        let body = text(field(f, "text"));
        assert!(body.contains(lead), "{body}");
        assert_eq!(
            body.matches("Confirm with clinical testing").count(),
            1,
            "{body}"
        );
        assert!(
            evidence_pairs(f)
                .iter()
                .any(|(k, v)| k == "Call" && v.contains("No genotype quality")),
            "{f:?}"
        );
    }
}

#[test]
fn a_saved_mismatch_row_whose_reason_is_the_hold_says_it_once() {
    let hold = "No genotype quality or read depth. Confirm with clinical testing";
    let doc = build_from(&format!(
        r#"{{"sections": {{"clinical": {{"state": "ok", "data": {{"acmg_sf": {{
          "version": "ACMG SF v3.3", "genes_on_list": 84, "high_impact_checked": false,
          "high_impact": [], "clinvar_hits": [], "not_reported": [
            {{"gene": "GENEA", "variant": "chr1:100 C>T", "genotype": "unknown",
             "source": "ClinVar", "condition_not_acmg": true,
             "call_evidence": "{hold}", "reason": "{hold}"}}]}}}}}}}}}}"#
    ));
    let findings = list(field(&doc, "findings"));
    let f = findings
        .iter()
        .find(|f| text(field(f, "title")).contains("GENEA"))
        .unwrap_or_else(|| panic!("{findings:?}"));
    // The list shows the title and the text: the hold appears once in all.
    assert_eq!(text(field(f, "title")), "Unconfirmed variant in GENEA");
    let shown = format!("{} {}", text(field(f, "title")), text(field(f, "text")));
    assert_eq!(
        shown.matches("Confirm with clinical testing").count(),
        1,
        "{shown}"
    );
    assert!(evidence_pairs(f).iter().any(|(k, _)| k == "Call"), "{f:?}");
}

/// One heterozygous CPSR row reads as a carrier's only in one gene the list
/// gives a recessive condition alone, however the symbol is spelled.
#[test]
fn a_cpsr_row_is_a_carrier_finding_only_in_a_recessive_gene() {
    let one = |gene: &str, call: &str| {
        let doc = build_from(&format!(
            r#"{{"sections": {{"cpsr": {{"state": "ok", "data": {{"plp": [
              {{"gene": "{gene}", "variant": "16:2046000 G>A", "final": "Pathogenic",
               "clinvar": "Pathogenic", "genotype": "het", "inheritance": "AR", {call}}}]}}}}}}}}"#
        ));
        let [f] = list(field(&doc, "findings")) else {
            panic!("{gene}: {doc:?}")
        };
        (text(field(f, "level")).to_owned(), format!("{f:?}"))
    };
    let sound = r#""low_confidence": false"#;
    for gene in ["NTHL1", "nthl1", "NTHL1 "] {
        let (level, said) = one(gene, sound);
        assert_eq!(level, "carrier", "{gene:?}: {said}");
        assert!(said.contains("compatible with carrier status"), "{said}");
    }
    for (gene, why) in [
        ("MUTYH", "can cause a dominant condition"),
        ("mutyh", "can cause a dominant condition"),
        ("MUTYH ", "can cause a dominant condition"),
        ("BRIP1", "can cause a dominant condition"),
        ("TOE1,MUTYH", "can cause a dominant condition"),
        ("NTHL1&TSC2", "can cause a dominant condition"),
        ("CASQ2", "has been linked to a health risk of its own"),
        ("nbn", "has been linked to a health risk of its own"),
        ("MBD4", "has been linked to a health risk of its own"),
        ("CFTR,PAH", "The gene is not one that is known"),
        ("DEMO", "The gene is not one that is known"),
    ] {
        let (level, said) = one(gene, sound);
        assert_eq!(level, "review", "{gene:?}: {said}");
        assert!(said.contains(why), "{gene:?}: {said}");
        assert!(!said.contains("carrier status"), "{gene:?}: {said}");
        assert!(!said.contains("Possible carrier"), "{gene:?}: {said}");
    }
    // The reason of a doubted call, in the text and beside it.
    let doubt = "15.0% of the reads have the change";
    let (level, said) = one(
        "NTHL1",
        &format!(r#""low_confidence": true, "gq": 60, "dp": 40, "call_doubt": "{doubt}""#),
    );
    assert_eq!(level, "review");
    assert!(said.contains(&format!("Reason: {doubt}.")), "{said}");
    assert!(said.contains(&format!("low confidence: {doubt}")), "{said}");
}

/// G6PD shares the change with IKBKG, whose one changed copy causes a
/// condition in a female: neither gene's row reads as a carrier's. NBN has no
/// mark in an older summary.
#[test]
fn a_shared_or_unmarked_one_copy_risk_is_worth_a_look() {
    // Past the hits the page lists, a row shows on its own.
    let hits: Vec<String> = (0..52)
        .map(|i| {
            format!(
                r#"{{"chrom":"chr7","pos":{},"ref":"A","alt":"C","genotype":"het","gene":"DEMO{i}",
                "significance":"Pathogenic","stars":2,"low_confidence":false}}"#,
                1000 + i
            )
        })
        .collect();
    for (gene, fields, says) in [
        (
            "G6PD",
            r#""inheritance":"XL","dominant_gene":"IKBKG""#,
            "ClinVar gives the change to IKBKG too",
        ),
        (
            "NBN",
            r#""inheritance":"AR""#,
            "One changed copy of NBN has been linked to a health risk of its own",
        ),
    ] {
        let doc = build_from(&format!(
            r#"{{"sections":{{
            "clinvar":{{"state":"ok","data":{{"count":52,"hits":[{}]}}}},
            "carrier":{{"state":"ok","data":{{"hom_or_hemizygous":[],"set_aside":[],
            "carriers":[{{"gene":"{gene}","variant":"chr7:1051 A>C","genotype":"het",
            "significance":"Pathogenic","stars":2,"condition":"Demo condition",{fields}}}]}}}}}}}}"#,
            hits.join(",")
        ));
        let found: Vec<_> = list(field(&doc, "findings"))
            .iter()
            .filter(|f| text(field(f, "gene")) == gene)
            .collect();
        let [f] = found[..] else { panic!("{found:?}") };
        assert_eq!(text(field(f, "level")), "review", "{f:?}");
        assert!(text(field(f, "text")).contains(says), "{f:?}");
        assert!(!format!("{f:?}").contains("not affected"), "{f:?}");
    }
}

/// The text report and the HTML report of one section.
fn reports(
    json: &str,
    text: fn(&og_render::model::Summary) -> Result<Vec<String>, og_render::model::Malformed>,
    html: fn(
        &og_render::model::Summary,
    ) -> Result<og_render::model::HtmlPart, og_render::model::Malformed>,
) -> [String; 2] {
    let summary = og_render::model::Summary::parse(json).expect("valid summary");
    [
        text(&summary).expect("the text report").join("\n"),
        format!("{:?}", html(&summary).expect("the HTML report")),
    ]
}

/// What step 06's hit of the NTHL1 allele can say: a name, the hit's genes, its
/// other fields, and why the allele is no carrier result.
fn nthl1_hits() -> Vec<(&'static str, &'static str, String, Option<&'static str>)> {
    const TWO_GENES: &str = "one changed copy of TSC2";
    const DOMINANT: &str = "ClinVar names a dominant or semidominant condition for this change";
    let sound = |more: &str| format!(r#""low_confidence":false{more}"#);
    let named = |condition: &str| sound(&format!(r#","clinvar_condition":"{condition}""#));
    let parts = r#","combined_allele":"combined allele of chr16:2046000 G>A + chr16:2046002 C>T""#;
    vec![
        ("own", "NTHL1", sound(""), None),
        // ClinVar names only the recessive condition of NTHL1.
        (
            "own condition",
            "NTHL1,TSC2",
            named("NTHL1-related polyposis"),
            None,
        ),
        ("two genes", "NTHL1,TSC2", sound(""), Some(TWO_GENES)),
        (
            "both conditions",
            "NTHL1,TSC2",
            named("NTHL1-related polyposis / Tuberous sclerosis 2"),
            Some(TWO_GENES),
        ),
        (
            "dominant",
            "NTHL1",
            named("Autosomal dominant condition of NTHL1"),
            Some(DOMINANT),
        ),
        (
            "semidominant",
            "NTHL1",
            named("NTHL1-related polyposis / Autosomal semidominant condition of NTHL1"),
            Some(DOMINANT),
        ),
        (
            "unphased",
            "NTHL1",
            sound(&format!(r#","phase_unresolved":true{parts}"#)),
            Some("separate calls that are not phased"),
        ),
        (
            "joined",
            "NTHL1",
            sound(parts),
            Some("no read count of its own supports it"),
        ),
        (
            "doubted",
            "NTHL1",
            r#""low_confidence":true,"call_doubt":"15.0% of the reads have the change""#.to_owned(),
            Some("low-confidence (15.0% of the reads have the change)"),
        ),
    ]
}

/// The ClinVar section with a hit of the NTHL1 allele, at place 51 or alone.
fn nthl1_section(gene: &str, fields: &str, past: bool) -> String {
    let own = format!(
        r#"{{"chrom":"chr16","pos":2046000,"ref":"G","alt":"A","genotype":"het","gene":"{gene}",
        "significance":"Pathogenic","stars":1,{fields}}}"#
    );
    let before = (0..if past { 50 } else { 0 }).map(|i| {
        format!(
            r#"{{"chrom":"chr7","pos":{},"ref":"A","alt":"C","genotype":"het","gene":"DEMO{i}",
            "significance":"Pathogenic","stars":3,"low_confidence":false}}"#,
            1000 + i
        )
    });
    let hits: Vec<String> = before.chain([own]).collect();
    format!(
        r#""clinvar":{{"state":"ok","data":{{"count":{},"hits":[{}]}}}}"#,
        hits.len(),
        hits.join(",")
    )
}

const NTHL1_CPSR: &str = r#","cpsr":{"state":"ok","data":{"call_floor_dp":10,"low_confidence":0,"plp":[
    {"gene":"NTHL1","variant":"16:2046000 G>A","final":"Pathogenic","clinvar":"Pathogenic",
     "genotype":"het","inheritance":"AR","dp":30,"low_confidence":false}]}}"#;

/// The one finding of the NTHL1 allele.
fn nthl1_finding<'a>(doc: &'a Value, case: &str) -> &'a Value {
    let found: Vec<_> = list(field(doc, "findings"))
        .iter()
        .filter(|f| format!("{f:?}").contains("NTHL1"))
        .collect();
    let [f] = found[..] else {
        panic!("{case}: {found:?}")
    };
    f
}

/// CPSR's table names one gene for an allele. What ClinVar's record and step
/// 06 say of the same allele counts too, in the live page and in both reports,
/// also for a hit past the 50 the page lists and with no carrier list.
#[test]
fn a_cpsr_row_takes_what_step_06_says_of_its_allele() {
    use og_render::sections::cpsr;

    for (name, gene, fields, why) in nthl1_hits() {
        for past in [true, false] {
            let case = format!("{name}, past the list {past}");
            let json = format!(
                r#"{{"databases":{{}},"sections":{{{}{NTHL1_CPSR}}}}}"#,
                nthl1_section(gene, &fields, past)
            );
            let doc = build_from(&json);
            let f = nthl1_finding(&doc, &case);
            let said = format!("{f:?}");
            // A listed hit of the allele can present the finding instead.
            let want = if why.is_none() && past {
                "carrier"
            } else {
                "review"
            };
            assert_eq!(text(field(f, "level")), want, "{case}: {said}");
            assert_eq!(
                said.contains("not affected"),
                want == "carrier",
                "{case}: {said}"
            );
            if past && let Some(why) = why {
                // The page names the other gene in a sentence of its own.
                let why = why.replace("one changed copy of TSC2", "change to TSC2 too");
                assert!(said.contains(&why), "{case}: {said}");
            }
            for report in reports(&json, cpsr::text, cpsr::html) {
                assert_eq!(
                    report.contains("compatible with carrier status"),
                    why.is_none(),
                    "{case}: {report}"
                );
                if let Some(why) = why {
                    assert!(
                        report.contains("not read as a carrier result: ") && report.contains(why),
                        "{case}: {report}"
                    );
                }
            }
        }
    }
}

/// A carrier row saved by an older version names neither the other gene nor
/// the condition of its allele. The hit of the same allele does, so the live
/// page and both reports read it before they sort, count and show the row,
/// also past the 50 hits the page lists, with and without a CPSR row.
#[test]
fn an_older_carrier_row_takes_what_step_06_says_of_its_allele() {
    use og_render::sections::carrier;

    for (name, gene, fields, why) in nthl1_hits() {
        for (past, cpsr) in [
            (true, ""),
            (false, ""),
            (true, NTHL1_CPSR),
            (false, NTHL1_CPSR),
        ] {
            let case = format!("{name}, past the list {past}, CPSR {}", !cpsr.is_empty());
            let json = format!(
                r#"{{"databases":{{}},"sections":{{{}{cpsr},
                "carrier":{{"state":"ok","data":{{"genes_on_list":3,"carriers":[
                  {{"gene":"NTHL1","variant":"chr16:2046000 G>A","genotype":"het","inheritance":"AR",
                   "significance":"Pathogenic","stars":1,"condition":"NTHL1-related polyposis",
                   "low_confidence":false}}],"hom_or_hemizygous":[],"set_aside":[]}}}}}}}}"#,
                nthl1_section(gene, &fields, past)
            );
            let doc = build_from(&json);
            assert_eq!(
                carrier_count(&doc),
                if why.is_none() { "1" } else { "0" },
                "{case}"
            );
            let f = nthl1_finding(&doc, &case);
            let said = format!("{f:?}");
            // A listed hit of two genes keeps its own level.
            let want = if why.is_none() && (past || gene == "NTHL1") {
                "carrier"
            } else {
                "review"
            };
            assert_eq!(text(field(f, "level")), want, "{case}: {said}");
            assert_eq!(
                said.contains("not affected"),
                want == "carrier",
                "{case}: {said}"
            );
            if past && let Some(why) = why {
                // The page names the other gene in a sentence of its own.
                let why = why.replace("one changed copy of TSC2", "change to TSC2 too");
                assert!(said.contains(&why), "{case}: {said}");
            }
            let summary = loads(&json).unwrap();
            let overview = format!("{:?}", og_live::results::overview(&summary).unwrap());
            assert!(
                why.is_none() || !overview.contains("not affected"),
                "{case}: {overview}"
            );
            for report in reports(&json, carrier::text, carrier::html) {
                let head = if why.is_none() {
                    "Carrier list (3 genes): 1 finding(s)"
                } else {
                    "Carrier list (3 genes): 0 finding(s), 1 requiring confirmation"
                };
                assert!(report.contains(head), "{case}: {report}");
                assert_eq!(
                    report.contains("not a carrier finding: "),
                    why.is_some(),
                    "{case}: {report}"
                );
                assert!(
                    why.is_none_or(|why| report.contains(why)),
                    "{case}: {report}"
                );
            }
        }
    }
}

/// The marks of the row's own call count too, when no ClinVar section is there.
#[test]
fn an_older_carrier_row_that_marks_its_call_is_no_carrier_finding() {
    use og_render::sections::carrier;

    for (mark, says) in [
        (r#""low_confidence":false"#, None),
        (
            r#""low_confidence":true"#,
            Some("low-confidence call: check the reads"),
        ),
        (
            r#""low_confidence":false,"phase_unresolved":true"#,
            Some("separate calls that are not phased"),
        ),
    ] {
        let json = format!(
            r#"{{"sections":{{"carrier":{{"state":"ok","data":{{"genes_on_list":3,"carriers":[
              {{"gene":"NTHL1","variant":"chr16:2046000 G>A","genotype":"het","inheritance":"AR",
               "significance":"Pathogenic","stars":1,"condition":"NTHL1-related polyposis",{mark}}}],
              "hom_or_hemizygous":[],"set_aside":[]}}}}}}}}"#
        );
        let doc = build_from(&json);
        assert_eq!(
            carrier_count(&doc),
            if says.is_none() { "1" } else { "0" },
            "{mark}"
        );
        let f = nthl1_finding(&doc, mark);
        let want = if says.is_none() { "carrier" } else { "review" };
        assert_eq!(text(field(f, "level")), want, "{mark}: {f:?}");
        assert_eq!(
            format!("{f:?}").contains("not affected"),
            says.is_none(),
            "{mark}: {f:?}"
        );
        for report in reports(&json, carrier::text, carrier::html) {
            assert_eq!(
                report.contains("1 requiring confirmation"),
                says.is_some(),
                "{mark}: {report}"
            );
            assert!(
                says.is_none_or(|says| report.contains(says)),
                "{mark}: {report}"
            );
        }
    }
}

/// The number of carrier findings on the carrier list's card.
fn carrier_count(doc: &Value) -> &str {
    let card = list(field(doc, "chapters"))
        .iter()
        .flat_map(|chapter| list(field(chapter, "sections")))
        .find(|c| text(field(c, "id")) == "carrier-list")
        .expect("the carrier list's card");
    let counted = list(field(card, "facts"))
        .iter()
        .find(|f| text(&list(f)[0]) == "Carrier findings")
        .expect("the count");
    text(&list(counted)[1])
}

/// A summary saved before the collector took these rows out of `carriers`
/// counts them for review and shows each one, unless a ClinVar finding of the
/// same allele stands for it.
#[test]
fn an_older_summarys_one_copy_rows_are_counted_and_shown_for_review() {
    use og_render::sections::carrier;

    let row = |gene: &str, variant: &str, more: &str| {
        format!(
            r#"{{"gene":"{gene}","variant":"{variant}","genotype":"het","inheritance":"AR",
            "significance":"Pathogenic","stars":2,"condition":"Condition of {gene}",
            "low_confidence":false{more}}}"#
        )
    };
    let brip1 = row("BRIP1", "chr17:61716051 G>A", "");
    // No mark, but ClinVar names a dominant condition for the change itself.
    let blm = row(
        "BLM",
        "chr15:90761000 G>A",
        r#","clinvar_condition":"Autosomal dominant condition of BLM""#,
    );
    let cftr = row("CFTR", "chr7:117559590 A>G", "");
    let hit = |gene: &str, chrom: &str, pos: u32, r: &str, a: &str| {
        format!(
            r#""clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{"chrom":"{chrom}","pos":{pos},"ref":"{r}",
            "alt":"{a}","genotype":"het","gene":"{gene}","significance":"Pathogenic","stars":2,
            "low_confidence":false}}]}}}},"#
        )
    };
    for (name, section, card) in [
        ("no ClinVar section", String::new(), "carrier-list"),
        (
            "another allele",
            hit("BRIP1", "chr17", 61_716_052, "C", "T"),
            "carrier-list",
        ),
        (
            "the same allele",
            hit("BRIP1", "chr17", 61_716_051, "G", "A"),
            "clinvar",
        ),
    ] {
        let json = format!(
            r#"{{"sections":{{{section}"carrier":{{"state":"ok","data":{{"genes_on_list":3,
            "carriers":[{brip1},{blm},{cftr}],"hom_or_hemizygous":[],"set_aside":[]}}}}}}}}"#
        );
        let doc = build_from(&json);
        assert_eq!(carrier_count(&doc), "1", "{name}");
        let of = |variant: &str| -> Vec<(String, String)> {
            list(field(&doc, "findings"))
                .iter()
                .filter(|f| format!("{f:?}").contains(variant))
                .map(|f| {
                    (
                        text(field(f, "level")).to_owned(),
                        text(field(f, "card")).to_owned(),
                    )
                })
                .collect()
        };
        let one = |level: &str, card: &str| vec![(level.to_owned(), card.to_owned())];
        assert_eq!(of("chr17:61716051 G>A"), one("review", card), "{name}");
        assert_eq!(of("chr15:90761000 G>A"), one("review", "carrier-list"));
        assert_eq!(of("chr7:117559590 A>G"), one("carrier", "carrier-list"));
        for report in reports(&json, carrier::text, carrier::html) {
            assert!(
                report.contains("Carrier list (3 genes): 1 finding(s), 2 requiring confirmation"),
                "{name}: {report}"
            );
            assert!(
                report.contains("not a carrier finding: one changed copy of BRIP1 can cause")
                    && report.contains(
                        "not a carrier finding: ClinVar names a dominant or semidominant condition"
                    ),
                "{name}: {report}"
            );
        }
    }
}
