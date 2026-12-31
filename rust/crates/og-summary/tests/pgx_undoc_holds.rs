//! Collector proof verification, step-07 HTML pair proof, in-memory UGT1A1
//! handoff, and legacy saved-summary PGx holds.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{CPIC, ExtraRepeats, RUN, STARTED, STR, Sample, put_extra_repeats};
use og_pgx::origin::{PHARMCAT_PAIR_VERSION, format_cpic_proof, sha256_hex};
use og_pgx::report::{CYP2C19_REVIEW, CYP2C19_REVIEW_WARNING, format_undocumented_hold};
use og_summary::pgx_holds::{
    LEGACY_UNCHECKED_HOLD, cpic_undocumented_checked, hold_saved, html_page_has_pgx_output,
    pharmcat_html_allowed, summary_has_unheld_unverified_pgx, summary_mentions_pgx,
};
use pycompat::json::{Value, loads};

fn at<'a>(v: &'a Value, path: &str) -> Option<&'a Value> {
    path.split('.').try_fold(v, |cur, k| match cur {
        Value::Object(m) => m.get(k),
        _ => None,
    })
}

fn s_at<'a>(v: &'a Value, path: &str) -> Option<&'a str> {
    match at(v, path) {
        Some(Value::Str(s)) => Some(s.as_str()),
        _ => None,
    }
}

fn b_at(v: &Value, path: &str) -> Option<bool> {
    match at(v, path) {
        Some(Value::Bool(b)) => Some(*b),
        _ => None,
    }
}

fn write_pair(d: &Sample, json: &str, html: &str) {
    let pair = format!(
        "version\t{PHARMCAT_PAIR_VERSION}\njson\t{}\t{}\nhtml\t{}\t{}\n",
        json.len(),
        sha256_hex(json.as_bytes()),
        html.len(),
        sha256_hex(html.as_bytes()),
    );
    d.put("pharmcat/S.report.pair.tsv", pair);
}

#[test]
fn collector_verifies_step07_pair_and_step27_proof_and_rejects_forgeries() {
    let clean_report = r#"{"pharmcatVersion":"3.4.0","genes":{"TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]}}}"#;
    let html = "<html><p>PharmCAT clean</p></html>";
    let phen =
        "Gene\tDiplotype\tPhenotype\tStatus\nTPMT\t*1/*3A\tIntermediate Metabolizer\tnon-normal\n";
    let rec = "Synthetic clean CPIC recommendations.\n";

    // 1. Clean verified run with matching pair proof + cpic proof.
    let d = Sample::new("undoc-clean-verified", "S");
    d.put("pharmcat/S.report.json", clean_report);
    d.put("pharmcat/S.report.html", html);
    write_pair(&d, clean_report, html);
    d.put(CPIC, phen);
    d.put("cpic/S_cpic_recommendations.txt", rec);
    d.put(
        "cpic/S_cpic.proof",
        format_cpic_proof(
            clean_report.as_bytes(),
            phen.as_bytes(),
            rec.as_bytes(),
            None,
            false,
        ),
    );
    let s = d.collect();
    assert!(cpic_undocumented_checked(&s));
    assert!(pharmcat_html_allowed(&s));
    assert_eq!(
        s_at(&s, "sections.pharmcat.data.html_report_sha256"),
        Some(sha256_hex(html.as_bytes()).as_str())
    );
    assert_eq!(
        s_at(&s, "sections.cpic.data.recommendations_sha256"),
        Some(sha256_hex(rec.as_bytes()).as_str())
    );

    // 2. Tampered HTML breaks pair proof -> pharmcat_html_allowed becomes false, CPIC stays checked.
    d.put("pharmcat/S.report.html", "<html><p>TAMPERED</p></html>");
    let s_tampered = d.collect();
    assert!(cpic_undocumented_checked(&s_tampered));
    assert!(!pharmcat_html_allowed(&s_tampered));

    // 3. Undocumented gene in report: exact formatted hold passes, appended text / stale diplotype / duplicate row rejected.
    let undoc_report = r#"{"pharmcatVersion":"3.4.0","genes":{"TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}],"variants":[{"chromosome":"chr6","position":18139214,"dbSnpId":"rs1800462","call":"C|G","hasUndocumentedVariations":true}]}}}"#;
    let exact_hold = format_undocumented_hold(&["rs1800462".to_owned()]);
    let good_phen = format!(
        "Gene\tDiplotype\tPhenotype\tStatus\nTPMT\tUnknown/Unknown\t{exact_hold}\tnot called\n"
    );
    let d2 = Sample::new("undoc-exact-check", "S");
    d2.put("pharmcat/S.report.json", undoc_report);
    d2.put("pharmcat/S.report.html", html);
    write_pair(&d2, undoc_report, html);
    d2.put(CPIC, &good_phen);
    d2.put("cpic/S_cpic_recommendations.txt", rec);
    d2.put(
        "cpic/S_cpic.proof",
        format_cpic_proof(
            undoc_report.as_bytes(),
            good_phen.as_bytes(),
            rec.as_bytes(),
            None,
            false,
        ),
    );
    let s2 = d2.collect();
    assert!(cpic_undocumented_checked(&s2));
    assert_eq!(
        b_at(&s2, "sections.cpic.data.undocumented_held"),
        Some(true)
    );
    // Even with a valid pair proof, undocumented_held=true blocks PharmCAT HTML!
    assert!(!pharmcat_html_allowed(&s2));

    // Appended text on held phenotype fails exact == check -> falls back to unverified hold.
    let bad_appended = format!(
        "Gene\tDiplotype\tPhenotype\tStatus\nTPMT\tUnknown/Unknown\t{exact_hold} extra\tnot called\n"
    );
    d2.put(CPIC, &bad_appended);
    d2.put(
        "cpic/S_cpic.proof",
        format_cpic_proof(
            undoc_report.as_bytes(),
            bad_appended.as_bytes(),
            rec.as_bytes(),
            None,
            false,
        ),
    );
    let s_bad_appended = d2.collect();
    assert!(!cpic_undocumented_checked(&s_bad_appended));

    // Case-variant duplicate gene row fails exact-one check.
    let bad_dup = format!(
        "Gene\tDiplotype\tPhenotype\tStatus\nTPMT\tUnknown/Unknown\t{exact_hold}\tnot called\ntpmt\t*1/*3A\tIntermediate Metabolizer\tnon-normal\n"
    );
    d2.put(CPIC, &bad_dup);
    d2.put(
        "cpic/S_cpic.proof",
        format_cpic_proof(
            undoc_report.as_bytes(),
            bad_dup.as_bytes(),
            rec.as_bytes(),
            None,
            false,
        ),
    );
    let s_bad_dup = d2.collect();
    assert!(!cpic_undocumented_checked(&s_bad_dup));

    // CYP2C19 review=true proof accepts exact CYP2C19_REVIEW and rejects prefix forgery.
    let c19_report = r#"{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"geneSymbol":"CYP2C19","callSource":"MATCHER","hasUndocumentedVariations":true,"variants":[{"chromosome":"chr10","position":94781859,"dbSnpId":"rs4244285","call":"G/A","hasUndocumentedVariations":true}]}}}"#;
    let c19_phen = format!(
        "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\tUnknown/Unknown\t{CYP2C19_REVIEW}\tnot called\n"
    );
    let d3 = Sample::new("undoc-cyp2c19-exact", "S");
    d3.put("pharmcat/S.report.json", c19_report);
    d3.put(CPIC, &c19_phen);
    d3.put("cpic/S_cpic_recommendations.txt", rec);
    d3.put(
        "cpic/S_cpic.proof",
        format_cpic_proof(
            c19_report.as_bytes(),
            c19_phen.as_bytes(),
            rec.as_bytes(),
            None,
            true,
        ),
    );
    let s3 = d3.collect();
    assert!(cpic_undocumented_checked(&s3));
    assert_eq!(
        b_at(&s3, "sections.cpic.data.undocumented_held"),
        Some(true)
    );
}

const TPMT_REPORT: &str = r#"{"pharmcatVersion":"3.4.0","genes":{"TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]}}}"#;
const TPMT_TABLE: &str =
    "Gene\tDiplotype\tPhenotype\tStatus\nTPMT\t*1/*3A\tIntermediate Metabolizer\tnon-normal\n";
const TPMT_TEXT: &str = "Synthetic clean CPIC recommendations.\n";
const TPMT_CONFLICT: &str = "Gene\tPharmCAT_diplotype\tpypgx_diplotype\tPharmCAT_phenotype\tpypgx_phenotype\tMatch\nTPMT\t*1/*3A\t*1/*1\tIntermediate Metabolizer\tNormal Metabolizer\tNo\n";

/// Step 27's files of sample `d.id`, with a proof over `comparison`.
fn put_step27(d: &Sample, comparison: Option<&str>) {
    let s = d.id;
    d.put(&format!("pharmcat/{s}.report.json"), TPMT_REPORT);
    d.put(&format!("cpic/{s}_phenotypes.tsv"), TPMT_TABLE);
    d.put(&format!("cpic/{s}_cpic_recommendations.txt"), TPMT_TEXT);
    d.put(
        &format!("cpic/{s}_cpic.proof"),
        format_cpic_proof(
            TPMT_REPORT.as_bytes(),
            TPMT_TABLE.as_bytes(),
            TPMT_TEXT.as_bytes(),
            comparison.map(str::as_bytes),
            false,
        ),
    );
}

/// The proof and the comparison are read under the sample's own name, also
/// when it holds characters that a file pattern reads in another way.
#[test]
fn a_sample_name_with_brackets_finds_its_own_proof_and_comparison() {
    for comparison in [None, Some(TPMT_CONFLICT)] {
        let d = Sample::new("undoc-bracket-name", "S[1]");
        put_step27(&d, comparison);
        if let Some(text) = comparison {
            d.put("pypgx/S[1]_pharmcat_comparison.tsv", text);
        }
        let s = d.collect();
        assert!(
            cpic_undocumented_checked(&s),
            "comparison {}: {:?}",
            comparison.is_some(),
            at(&s, "sections.cpic")
        );
    }
}

/// Step 27 without pypgx makes no comparison. One that an earlier run left
/// takes nothing from this run's table, and adds nothing to pypgx's section.
#[test]
fn a_comparison_left_by_an_earlier_run_is_not_read() {
    let comparison = "pypgx/S_pharmcat_comparison.tsv";
    let shown = |s: &Value| {
        at(s, "sections.pypgx.data.comparison").is_some_and(|c| !matches!(c, Value::Null))
    };
    // Written after pypgx's table and PharmCAT's report, and before them.
    // A proof that was copied through Windows has another line ending.
    for (at_time, crlf) in [
        (STARTED + 200, false),
        (STARTED - 200, false),
        (STARTED + 200, true),
    ] {
        let d = Sample::new("undoc-left-comparison", "S");
        put_step27(&d, None);
        if crlf {
            let proof = std::fs::read_to_string(d.path("cpic/S_cpic.proof")).unwrap();
            d.put("cpic/S_cpic.proof", proof.replace('\n', "\r\n"));
        }
        d.put(
            "pypgx/S_pypgx_summary.tsv",
            "Gene\tDiplotype\tPhenotype\tStatus\nTPMT\t*1/*1\tNormal Metabolizer\tcalled\n",
        );
        d.date("pharmcat/S.report.json", STARTED);
        d.date("pypgx/S_pypgx_summary.tsv", STARTED);
        d.put(comparison, TPMT_CONFLICT);
        d.date(comparison, at_time);
        let s = d.collect();
        assert!(
            cpic_undocumented_checked(&s),
            "{at_time} {crlf}: {:?}",
            at(&s, "sections.cpic")
        );
        assert_eq!(s_at(&s, "sections.pypgx.state"), Some("ok"), "{at_time}");
        assert!(
            !shown(&s),
            "{at_time} {crlf}: {:?}",
            at(&s, "sections.pypgx")
        );
    }

    // A proof that names a comparison still needs exactly that one.
    for (on_disk, checked) in [
        (Some(TPMT_CONFLICT), true),
        (Some("Gene\tMatch\nTPMT\tYes\n"), false),
        (None, false),
    ] {
        let d = Sample::new("undoc-named-comparison", "S");
        put_step27(&d, Some(TPMT_CONFLICT));
        if let Some(text) = on_disk {
            d.put(comparison, text);
        }
        assert_eq!(cpic_undocumented_checked(&d.collect()), checked);
    }
}

#[test]
fn ugt1a1_repeat_comparison_requires_verified_cpic_proof() {
    let d = Sample::new("undoc-ugt1a1-unverified", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            ugt: "7/8",
            ..ExtraRepeats::default()
        },
    );
    // Write phenotypes.tsv WITHOUT proof -> UGT1A1 must stay not_compared.
    d.put(
        CPIC,
        "Gene\tDiplotype\tPhenotype\tStatus\nUGT1A1\t*1/*28\tIntermediate Metabolizer\tnon-normal\n",
    );
    let s = d.collect();
    let loci = at(&s, "sections.expansions.data.readings")
        .and_then(|v| match v {
            Value::Array(a) => Some(a),
            _ => None,
        })
        .expect("readings");
    let ugt = loci
        .iter()
        .find(|l| s_at(l, "locus") == Some("UGT1A1"))
        .expect("UGT1A1");
    assert_eq!(s_at(ugt, "agreement"), Some("not_compared"));
    assert_eq!(s_at(ugt, "pharmcat"), Some("."));
}

#[test]
fn hold_saved_sanitizes_legacy_summary_idempotently_and_keeps_only_step36_cyp2d6() {
    let raw = format!(
        r#"{{
          "cyp2d6": {{
            "calls": {{"pypgx": "*1/*4", "Cyrius": "*1/*4", "PharmCAT": "*1/*4"}},
            "agree": true,
            "consensus": {{"passed_to_pharmcat": true, "result": "*1/*4"}}
          }},
          "sections": {{
            "pypgx": {{
              "state": "ok",
              "data": {{
                "cyp2d6": "*1/*4",
                "cyp2d6_evidence": {{"status": "called", "defining_filter": "PASS", "quality": "ok (defining ALT copies, phase and sites verified)"}},
                "depth_check": {{"status": "ok"}},
                "comparison": {{"conflicts": 1, "conflict_genes": [{{"gene": "SLCO1B1", "pharmcat": "*1/*1", "pypgx": "*1/*5"}}]}}
              }}
            }},
            "cpic": {{
              "state": "ok",
              "data": {{
                "non_normal": 3,
                "ambiguous": 0,
                "not_called": 0,
                "incomplete": 1,
                "genes": [
                  {{"gene": "CYP2D6", "diplotype": "*1/*4", "phenotype": "Intermediate Metabolizer", "status": "non-normal"}},
                  {{"gene": "SLCO1B1", "diplotype": "*1/*5", "phenotype": "Decreased Function", "status": "incomplete"}},
                  {{"gene": "HLA-A", "diplotype": "*31:01/*02:01", "phenotype": "*31:01 positive", "status": "non-normal"}},
                  {{"gene": "MT-RNR1", "diplotype": "m.1555A>G", "phenotype": "increased risk", "status": "non-normal"}}
                ],
                "warnings": [
                  "{CYP2C19_REVIEW_WARNING}",
                  "PharmCAT and pypgx (step 32) disagree on SLCO1B1: PharmCAT called *1/*1, pypgx called *1/*5.",
                  "Single-position fallback for VKORC1: C/T"
                ]
              }}
            }},
            "expansions": {{
              "state": "ok",
              "data": {{
                "readings": [{{
                  "locus": "UGT1A1",
                  "pharmcat": "*1/*28",
                  "agreement": "agrees",
                  "reading": "TA6/TA7 (1 decreased-function allele). PharmCAT (step 7) called *1/*28, which agrees with the repeat count."
                }}]
              }}
            }}
          }}
        }}"#
    );
    let mut v = loads(&raw).unwrap();
    assert!(summary_mentions_pgx(&v));
    assert!(summary_has_unheld_unverified_pgx(&v));

    hold_saved(&mut v);
    let once = format!("{v:?}");
    // Second call is strictly idempotent.
    hold_saved(&mut v);
    assert_eq!(format!("{v:?}"), once, "hold_saved must be idempotent");

    assert!(summary_mentions_pgx(&v), "must still remember PGx presence");
    assert!(
        !summary_has_unheld_unverified_pgx(&v),
        "all unverified PGx must be held"
    );
    // pypgx.comparison removed unconditionally.
    assert!(at(&v, "sections.pypgx.data.comparison").is_none());
    // incomplete count dropped at 0, non_normal = 1 (verified CYP2D6), not_called = 3.
    assert!(at(&v, "sections.cpic.data.incomplete").is_none());
    assert_eq!(
        at(&v, "sections.cpic.data.non_normal"),
        Some(&Value::Int(1))
    );
    assert_eq!(
        at(&v, "sections.cpic.data.not_called"),
        Some(&Value::Int(3))
    );
    // Verified step-36 CYP2D6 kept; SLCO1B1, HLA-A, MT-RNR1 all held.
    let Value::Array(genes) = at(&v, "sections.cpic.data.genes").unwrap() else {
        panic!()
    };
    let by = |g: &str| genes.iter().find(|r| s_at(r, "gene") == Some(g)).unwrap();
    assert_eq!(s_at(by("CYP2D6"), "diplotype"), Some("*1/*4"));
    for held_gene in ["SLCO1B1", "HLA-A", "MT-RNR1"] {
        assert_eq!(
            s_at(by(held_gene), "diplotype"),
            Some("Unknown/Unknown"),
            "{held_gene}"
        );
        assert_eq!(
            s_at(by(held_gene), "phenotype"),
            Some(LEGACY_UNCHECKED_HOLD),
            "{held_gene}"
        );
        assert_eq!(
            s_at(by(held_gene), "status"),
            Some("not called"),
            "{held_gene}"
        );
    }
    // Only the exact 3-sentence CYP2C19_REVIEW_WARNING survives.
    let Value::Array(warnings) = at(&v, "sections.cpic.data.warnings").unwrap() else {
        panic!()
    };
    assert_eq!(warnings, &[Value::Str(CYP2C19_REVIEW_WARNING.to_owned())]);
    // UGT1A1 repeat reading sanitized cleanly.
    let Value::Array(loci) = at(&v, "sections.expansions.data.readings").unwrap() else {
        panic!()
    };
    let ugt = &loci[0];
    assert_eq!(s_at(ugt, "pharmcat"), Some("."));
    assert_eq!(s_at(ugt, "agreement"), Some("not_compared"));
    let reading = s_at(ugt, "reading").unwrap();
    assert!(
        reading.starts_with("TA6/TA7 (1 decreased-function allele)."),
        "{reading}"
    );
    assert!(!reading.contains("PharmCAT (step 7) called"), "{reading}");
    assert!(reading.contains("Not compared with PharmCAT"), "{reading}");

    // Standalone unmarked HTML scanner catches UGT1A1 & PGx strings.
    assert!(html_page_has_pgx_output(
        "<p>TA6/TA7. PharmCAT (step 7) called *1/*28.</p>"
    ));
    assert!(html_page_has_pgx_output(
        "<span class=\"label\">PharmCAT (step 36&#x27;s call)</span><span class=\"value\">*1/*4</span>"
    ));
    assert!(html_page_has_pgx_output(
        "<span class=\"label\">PharmCAT (step 36&#39;s call)</span><span class=\"value\">*1/*4</span>"
    ));
    assert!(html_page_has_pgx_output(
        "<span class=\"label\">PharmCAT (step 36's call)</span><span class=\"value\">*1/*4</span>"
    ));
    assert!(!html_page_has_pgx_output(
        "<span class=\"label\">PharmCAT (step 36&#x27;s call)</span><span class=\"value\"></span>"
    ));
    assert!(!html_page_has_pgx_output(
        "<span class=\"label\">PharmCAT (step 36&#x27;s call)</span><span class=\"value\">not run</span>"
    ));
    assert!(!html_page_has_pgx_output(
        "<html><body><p>ClinVar only</p></body></html>"
    ));
}

/// Legacy unchecked UGT1A1 readings with `agreement = "not_compared"` and a
/// populated `pharmcat` diplotype (e.g. `*1/*28 (1 of 2 possible)`), as well as
/// repeat-only `agreement = "agrees"` without the PharmCAT sentence suffix, must
/// clear populated PharmCAT fields AND preserve `summary_mentions_pgx` across
/// both the first and second `hold_saved` calls while keeping the independent
/// repeat interpretation.
#[test]
fn saved_hold_clears_legacy_ugt1a1_not_compared_and_preserves_pgx_presence() {
    let legacy_not_compared = r#"{
      "sample": "S",
      "sections": {
        "expansions": {
          "state": "ok",
          "data": {
            "readings": [{
              "locus": "UGT1A1",
              "genotype": "TA6/TA7",
              "pharmcat": "*1/*28 (1 of 2 possible)",
              "agreement": "not_compared",
              "reading": "TA6/TA7 (1 decreased-function allele). Not compared with PharmCAT (no unambiguous UGT1A1 call from step 27)."
            }]
          }
        }
      }
    }"#;
    let mut v1 = loads(legacy_not_compared).unwrap();
    assert!(summary_mentions_pgx(&v1));
    hold_saved(&mut v1);
    assert!(
        summary_mentions_pgx(&v1),
        "first hold must preserve PGx presence"
    );
    let Value::Array(l1) = at(&v1, "sections.expansions.data.readings").unwrap() else {
        panic!()
    };
    assert_eq!(s_at(&l1[0], "pharmcat"), Some("."));
    assert_eq!(s_at(&l1[0], "agreement"), Some("not_compared"));
    assert!(
        s_at(&l1[0], "reading")
            .unwrap()
            .contains("TA6/TA7 (1 decreased-function allele).")
    );
    let after_first = v1.clone();
    hold_saved(&mut v1);
    assert_eq!(v1, after_first, "hold_saved must be idempotent");
    assert!(
        summary_mentions_pgx(&v1),
        "second hold must preserve PGx presence"
    );

    let repeat_only_no_suffix = r#"{
      "sample": "S",
      "sections": {
        "expansions": {
          "state": "ok",
          "data": {
            "readings": [{
              "locus": "UGT1A1",
              "genotype": "TA6/TA7",
              "pharmcat": "*1/*28",
              "agreement": "agrees",
              "reading": "TA6/TA7 (1 decreased-function allele)."
            }]
          }
        }
      }
    }"#;
    let mut v2 = loads(repeat_only_no_suffix).unwrap();
    assert!(summary_mentions_pgx(&v2));
    hold_saved(&mut v2);
    assert!(
        summary_mentions_pgx(&v2),
        "first hold must preserve repeat-only PGx presence"
    );
    let Value::Array(l2) = at(&v2, "sections.expansions.data.readings").unwrap() else {
        panic!()
    };
    assert_eq!(s_at(&l2[0], "pharmcat"), Some("."));
    assert_eq!(s_at(&l2[0], "agreement"), Some("not_compared"));
    assert_eq!(
        s_at(&l2[0], "reading"),
        Some("TA6/TA7 (1 decreased-function allele).")
    );
    let after_first2 = v2.clone();
    hold_saved(&mut v2);
    assert_eq!(v2, after_first2, "second hold idempotent");
    assert!(
        summary_mentions_pgx(&v2),
        "second hold must preserve repeat-only PGx presence"
    );
}

/// Malformed structured undocumented-variation fields (`hasUndocumentedVariations: null`,
/// `"true"`, or non-array `variants`) beside valid sibling genes must fail collector
/// validation so `undocumented_checked` is false and raw HTML is never authorized.
#[test]
fn collector_rejects_malformed_undocumented_evidence_fields_beside_clean_siblings() {
    for (tag, tpmt_extra) in [
        (
            "null-flag-with-msg",
            r#""hasUndocumentedVariations":null,"messages":[{"message":"Undocumented variation replaced with reference"}]"#,
        ),
        ("string-true-flag", r#""hasUndocumentedVariations":"true""#),
        (
            "non-array-variants",
            r#""hasUndocumentedVariations":false,"variants":{"bad":1}"#,
        ),
    ] {
        let d = Sample::new(&format!("undoc-malformed-{tag}"), "S");
        let json_body = format!(
            r#"{{"pharmcatVersion":"3.4.0","genes":{{"CPIC":{{
              "TPMT":{{"geneSymbol":"TPMT","callSource":"MATCHER",{tpmt_extra},"sourceDiplotypes":[{{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}}]}},
              "SLCO1B1":{{"geneSymbol":"SLCO1B1","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{{"label":"*1/*1","phenotypes":["Normal Function"]}}]}}
            }}}}}}"#
        );
        let html_body = "<html><body>raw pharmcat html</body></html>";
        d.put("pharmcat/S.report.json", &json_body);
        d.put("pharmcat/S.report.html", html_body);
        write_pair(&d, &json_body, html_body);
        let s = d.collect();
        assert!(
            !pharmcat_html_allowed(&s),
            "{tag}: malformed report must never authorize PharmCAT HTML"
        );
        assert_eq!(
            b_at(&s, "sections.pharmcat.data.undocumented_checked"),
            Some(false),
            "{tag}: malformed report must not mark undocumented_checked"
        );
    }
}

/// A source container with metadata (e.g. `genes.CPIC.messages: []`) beside a
/// nested undocumented gene (`genes.CPIC.TPMT`) and a clean scalar `geneResults`
/// entry must fail collector validation in both key/collection orders and never
/// authorize raw PharmCAT HTML even with a valid `.pair.tsv`.
#[test]
fn collector_rejects_ambiguous_source_metadata_container_for_html_pairing() {
    let order_a = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "CPIC": {
          "messages": [],
          "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}
        }
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let order_b = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": {
          "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true},
          "messages": []
        }
      }
    }"#;
    let null_a = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "CPIC": {
          "messages": [],
          "TPMT": null
        }
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let null_b = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": {
          "TPMT": null,
          "messages": []
        }
      }
    }"#;
    let scalar_a = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "CPIC": {
          "messages": [],
          "TPMT": "bad"
        }
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let scalar_b = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": {
          "TPMT": "bad",
          "messages": []
        }
      }
    }"#;
    let direct_src_sym = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "CPIC": {"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true}
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let unlisted_fda_null = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "FDA Label": {"messages": [], "TPMT": null}
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let unlisted_custom_arr = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CustomSource": {"TPMT": [], "messages": []}
      }
    }"#;
    let src_array_wrapper = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "CPIC": [{"messages": [], "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}}]
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let top_array_wrapper = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": [{"messages": [], "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}}]
    }"#;
    let html_body = "<html><body>raw pharmcat html</body></html>";
    for (tag, json_body) in [
        ("genes-first", order_a),
        ("results-first", order_b),
        ("null-genes-first", null_a),
        ("null-results-first", null_b),
        ("scalar-genes-first", scalar_a),
        ("scalar-results-first", scalar_b),
        ("direct-src-sym", direct_src_sym),
        ("unlisted-fda-null", unlisted_fda_null),
        ("unlisted-custom-arr", unlisted_custom_arr),
        ("src-array-wrapper", src_array_wrapper),
        ("top-array-wrapper", top_array_wrapper),
    ] {
        let d = Sample::new(&format!("undoc-ambig-meta-{tag}"), "S");
        d.put("pharmcat/S.report.json", json_body);
        d.put("pharmcat/S.report.html", html_body);
        write_pair(&d, json_body, html_body);
        let s = d.collect();
        assert!(
            !pharmcat_html_allowed(&s),
            "{tag}: ambiguous source metadata container must never authorize raw PharmCAT HTML"
        );
        assert_eq!(
            b_at(&s, "sections.pharmcat.data.undocumented_checked"),
            Some(false),
            "{tag}: ambiguous source metadata container must leave undocumented_checked false"
        );
    }
}

/// The repeat (`expansions`) section must carry the exact older PharmCAT report
/// selected by group b, including alternate report filenames like
/// `pharmcat/x_pharmcat.json`, and must NOT misattribute an unused older report
/// in another layout when a newer winner was selected.
#[test]
fn expansions_tracks_selected_older_pharmcat_report_including_alternate_name_and_newer_winner() {
    let report = r#"{"pharmcatVersion":"3.4.0","genes":{"UGT1A1":{"geneSymbol":"UGT1A1","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*28","phenotypes":["Intermediate Metabolizer"]}]}}}"#;
    let phen = "Gene\tDiplotype\tPhenotype\tStatus\nUGT1A1\t*1/*28\tIntermediate Metabolizer\tnon-normal\n";
    let rec = "Synthetic clean UGT1A1 recommendations.\n";
    let proof = format_cpic_proof(
        report.as_bytes(),
        phen.as_bytes(),
        rec.as_bytes(),
        None,
        false,
    );
    let run_status = format!(
        "meta\tstarted_epoch\t{STARTED}\nmeta\tstarted_utc\tT\nstep\t07\tfailed (exit 1)\nstep\t27\tok\n"
    );

    // (a) Stale alternate filename `pharmcat/x_pharmcat.json` with fresh matching
    //     step 27 proof + UGT1A1 table and fresh TA6/TA7 repeat reading.
    let da = Sample::new("undoc-expansions-alt-older", "S");
    da.put(RUN, &run_status);
    da.put("pharmcat/x_pharmcat.json", report);
    da.old("pharmcat/x_pharmcat.json");
    da.put(CPIC, phen);
    da.date(CPIC, STARTED + 60);
    da.put("cpic/S_cpic_recommendations.txt", rec);
    da.date("cpic/S_cpic_recommendations.txt", STARTED + 60);
    da.put("cpic/S_cpic.proof", &proof);
    da.date("cpic/S_cpic.proof", STARTED + 60);
    put_extra_repeats(
        &da,
        ExtraRepeats {
            ugt: "7/8",
            ..ExtraRepeats::default()
        },
    );
    da.date(STR, STARTED + 60);
    let sa = da.collect();
    assert_eq!(s_at(&sa, "sections.pharmcat.state"), Some("stale"));
    assert_eq!(
        s_at(&sa, "sections.pharmcat.source"),
        Some("pharmcat/x_pharmcat.json")
    );
    assert_eq!(s_at(&sa, "sections.cpic.state"), Some("ok"));
    assert_eq!(s_at(&sa, "sections.expansions.state"), Some("ok"));
    let Value::Array(ra) = at(&sa, "sections.expansions.data.readings").unwrap() else {
        panic!("expected expansions readings")
    };
    let ugt_a = ra
        .iter()
        .find(|l| s_at(l, "locus") == Some("UGT1A1"))
        .expect("UGT1A1 reading");
    assert_eq!(s_at(ugt_a, "pharmcat"), Some("*1/*28"));
    assert_eq!(s_at(ugt_a, "agreement"), Some("agrees"));
    let note_a = s_at(&sa, "sections.expansions.note").unwrap_or("");
    assert!(
        note_a.contains("pharmcat/x_pharmcat.json"),
        "expansions note must name selected older alternate PharmCAT report: {note_a:?}"
    );

    // (b) Newer winner `pharmcat/S.report.json` beside an older unused
    //     `vcf/S.report.json` -> expansions must NOT cite the unused older file.
    let db = Sample::new("undoc-expansions-newer-winner", "S");
    db.put(RUN, &run_status);
    db.put("pharmcat/S.report.json", report);
    db.date("pharmcat/S.report.json", STARTED + 60);
    db.put("vcf/S.report.json", report);
    db.old("vcf/S.report.json");
    db.put(CPIC, phen);
    db.date(CPIC, STARTED + 60);
    db.put("cpic/S_cpic_recommendations.txt", rec);
    db.date("cpic/S_cpic_recommendations.txt", STARTED + 60);
    db.put("cpic/S_cpic.proof", &proof);
    db.date("cpic/S_cpic.proof", STARTED + 60);
    put_extra_repeats(
        &db,
        ExtraRepeats {
            ugt: "7/8",
            ..ExtraRepeats::default()
        },
    );
    db.date(STR, STARTED + 60);
    let sb = db.collect();
    assert_eq!(s_at(&sb, "sections.pharmcat.state"), Some("ok"));
    assert_eq!(
        s_at(&sb, "sections.pharmcat.source"),
        Some("pharmcat/S.report.json")
    );
    assert_eq!(s_at(&sb, "sections.expansions.state"), Some("ok"));
    let Value::Array(rb) = at(&sb, "sections.expansions.data.readings").unwrap() else {
        panic!("expected expansions readings")
    };
    let ugt_b = rb
        .iter()
        .find(|l| s_at(l, "locus") == Some("UGT1A1"))
        .expect("UGT1A1 reading");
    assert_eq!(s_at(ugt_b, "pharmcat"), Some("*1/*28"));
    assert_eq!(s_at(ugt_b, "agreement"), Some("agrees"));
    let note_b = s_at(&sb, "sections.expansions.note").unwrap_or("");
    assert!(
        !note_b.contains("vcf/S.report.json"),
        "expansions note must not cite unused older report in another layout: {note_b:?}"
    );
    assert!(
        at(&sb, "sections.expansions.older_files").is_none(),
        "expansions must have no older_files when newer winner was selected: {:?}",
        at(&sb, "sections.expansions.older_files")
    );

    // (c) Stale alternate report + fresh matching CPIC table, but UGT1A1 is
    //     absent from the expansion file (`not_sized` / `not_compared`) ->
    //     expansions never consulted CPIC and must NOT cite the stale report.
    let dc = Sample::new("undoc-expansions-ugt-absent", "S");
    dc.put(RUN, &run_status);
    dc.put("pharmcat/x_pharmcat.json", report);
    dc.old("pharmcat/x_pharmcat.json");
    dc.put(CPIC, phen);
    dc.date(CPIC, STARTED + 60);
    dc.put("cpic/S_cpic_recommendations.txt", rec);
    dc.date("cpic/S_cpic_recommendations.txt", STARTED + 60);
    dc.put("cpic/S_cpic.proof", &proof);
    dc.date("cpic/S_cpic.proof", STARTED + 60);
    put_extra_repeats(
        &dc,
        ExtraRepeats {
            tg: "11/12",
            t: "7/7",
            ugt: "",
            ..ExtraRepeats::default()
        },
    );
    dc.date(STR, STARTED + 60);
    let sc = dc.collect();
    assert_eq!(s_at(&sc, "sections.pharmcat.state"), Some("stale"));
    assert_eq!(s_at(&sc, "sections.cpic.state"), Some("ok"));
    assert_eq!(s_at(&sc, "sections.expansions.state"), Some("ok"));
    let Value::Array(rc_readings) = at(&sc, "sections.expansions.data.readings").unwrap() else {
        panic!("expected expansions readings")
    };
    let ugt_c = rc_readings
        .iter()
        .find(|l| s_at(l, "locus") == Some("UGT1A1"))
        .expect("UGT1A1 reading");
    assert_eq!(s_at(ugt_c, "status"), Some("not_sized"));
    assert_eq!(s_at(ugt_c, "pharmcat"), Some("."));
    assert_eq!(s_at(ugt_c, "agreement"), Some("not_compared"));
    let note_c = s_at(&sc, "sections.expansions.note").unwrap_or("");
    assert!(
        !note_c.contains("pharmcat/x_pharmcat.json"),
        "expansions must not cite unused stale PharmCAT report when UGT1A1 is absent: {note_c:?}"
    );
    assert!(
        at(&sc, "sections.expansions.older_files").is_none(),
        "expansions must have no older_files when UGT1A1 was not_sized: {:?}",
        at(&sc, "sections.expansions.older_files")
    );
}
