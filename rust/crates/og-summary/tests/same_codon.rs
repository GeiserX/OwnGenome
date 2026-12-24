//! Step 31's same-codon table in the summary: the codons that read
//! differently on one copy, the ones a report must not miss first, and the
//! common ones only counted.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{Sample, put_comphet};
use pycompat::json::{Value, dumps};

const TABLE: &str = "slivar/S_same_codon.tsv";

/// GENE, PROTEIN_TOGETHER, EFFECT, COPIES, PHASE, FREQ_TIER
type Row<'a> = [&'a str; 6];

const ROWS: [Row; 7] = [
    ["GA", "p.Ser9Thr", "other_amino_acid", "one", "cis", "rare"],
    ["GB", "p.Arg9Ter", "stop_gained", ".", "unknown", "unknown"],
    ["GC", "p.Arg8Ter", "stop_gained", "one", "cis", "rare"],
    ["GD", "p.Tyr7Ser", "stop_removed", "every", "cis", "common"],
    ["GE", "p.Gly3Ala", "as_alone", "one", "cis", "rare"],
    // In trans VEP's annotation stands.
    ["GF", ".", "as_alone", ".", "trans", "rare"],
    ["BRCA2", "p.Tyr5Ser", "stop_removed", "one", "cis", "rare"],
];

fn table(sample: &str, rows: &[Row]) -> String {
    let mut out = String::from(
        "GENE\tTRANSCRIPT\tVARIANTS\tPROTEIN_ALONE\tPROTEIN_TOGETHER\tEFFECT\tCOPIES\tPHASE\tFREQ_TIER\tPGP_READ_PHASE_V2\n",
    );
    for [gene, protein, effect, copies, phase, tier] in rows {
        out.push_str(&format!(
            "{gene}\tENST1\tchr1:5 A>G + chr1:6 C>T\tp.X + p.Y\t{protein}\t{effect}\t{copies}\t{phase}\t{tier}\t{sample}\n"
        ));
    }
    out
}

fn slivar(d: &Sample) -> Value {
    get(&get(&get(&d.collect(), "sections"), "slivar"), "data")
}

fn get(v: &Value, key: &str) -> Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or_else(|| panic!("no {key}")).clone(),
        _ => panic!("no object at {key}"),
    }
}

fn json(v: &Value) -> String {
    dumps(v, &Default::default()).unwrap()
}

/// The genes shown, each with its phase, in order.
fn shown(v: &Value) -> Vec<(String, String)> {
    let Value::Array(rows) = get(v, "same_codon_shown") else {
        panic!("no list")
    };
    let text = |r: &Value, k| match get(r, k) {
        Value::Str(s) => s,
        other => panic!("{other:?}"),
    };
    rows.iter()
        .map(|r| (text(r, "gene"), text(r, "phase")))
        .collect()
}

#[test]
fn both_report_layouts_read_the_table() {
    for nextflow in [false, true] {
        let d = Sample::new(if nextflow { "codon-nf" } else { "codon-bash" }, "S");
        put_comphet(&d, nextflow);
        d.put(TABLE, table("S", &ROWS));
        let got = slivar(&d);
        assert_eq!(
            json(&get(&got, "same_codon")),
            r#"{"codons": 7, "changed": 4, "changed_if_cis": 1}"#
        );
        assert_eq!(json(&get(&got, "same_codon_common")), "1");
        assert_eq!(json(&get(&got, "same_codon_more")), "0");
        // Stops first, the proven phase before the unknown one.
        let want = [
            ("GC", "cis"),
            ("GB", "unknown"),
            ("BRCA2", "cis"),
            ("GA", "cis"),
        ];
        assert_eq!(shown(&got), want.map(|(g, p)| (g.to_owned(), p.to_owned())));
        // Only a gene of the ACMG list is marked.
        assert_eq!(json(&got).matches("\"acmg_sf\": true").count(), 1);
    }
}

#[test]
fn a_run_without_the_table_has_none_of_the_keys() {
    let d = Sample::new("codon-old", "S");
    put_comphet(&d, false);
    assert!(!json(&slivar(&d)).contains("same_codon"));
}

#[test]
fn the_phase_of_another_sample_is_unknown() {
    let d = Sample::new("codon-other", "S");
    put_comphet(&d, false);
    d.put(TABLE, table("T", &ROWS[2..3]));
    let got = slivar(&d);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 1, "changed": 0, "changed_if_cis": 1}"#
    );
    assert_eq!(shown(&got), [("GC".to_owned(), "unknown".to_owned())]);
}

#[test]
fn rows_past_the_limit_are_counted() {
    let d = Sample::new("codon-many", "S");
    put_comphet(&d, false);
    d.put(TABLE, table("S", &[ROWS[0]; 23]));
    let got = slivar(&d);
    assert_eq!(
        (shown(&got).len(), json(&get(&got, "same_codon_more"))),
        (20, "3".to_owned())
    );
}

#[test]
fn opting_out_of_secondary_findings_hides_the_listed_genes() {
    let d = Sample::new("codon-optout", "S");
    put_comphet(&d, false);
    let mut rows = ROWS.to_vec();
    rows.push(["ATP7B", "p.Arg9Ter", "stop_gained", "one", "cis", "rare"]);
    d.put(TABLE, table("S", &rows));
    let count = |changed: u8, codons: u8| {
        format!(r#"{{"codons": {codons}, "changed": {changed}, "changed_if_cis": 1}}"#)
    };
    let got = slivar(&d);
    assert!(json(&got).contains("ATP7B"));
    assert_eq!(json(&get(&got, "same_codon")), count(5, 8));
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let got = slivar(&d);
    // BRCA2 is a primary cancer gene too, so its row stays, without the mark.
    assert!(!json(&got).contains("ATP7B") && !json(&got).contains("acmg_sf"));
    assert!(json(&got).contains("BRCA2"));
    assert_eq!(json(&get(&got, "same_codon")), count(4, 7));
}
