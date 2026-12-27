//! Two different hits in one recessive gene can lie on both copies, and then
//! the person can be affected. A summary of an older release holds no answer to
//! that, and its carrier list counted each hit as a carrier finding. The report
//! holds them for review in every recessive gene, not in MUTYH only.

use og_render::model::{Malformed, Summary};
use og_render::sections::carrier;

/// One heterozygous row of the carrier list.
fn row(gene: &str, variant: &str, more: &str) -> String {
    format!(
        r#"{{"gene":"{gene}","variant":"{variant}","genotype":"het","inheritance":"AR",
        "significance":"Pathogenic","stars":2,"condition":"Condition of {gene}",
        "low_confidence":false{more}}}"#
    )
}

fn reports(rows: &[String], sections: &str) -> Result<[String; 2], Malformed> {
    let summary = Summary::parse(&format!(
        r#"{{"sections":{{{sections}"carrier":{{"state":"ok","data":{{"genes_on_list":3,
        "carriers":[{}],"hom_or_hemizygous":[],"set_aside":[]}}}}}}}}"#,
        rows.join(",")
    ))
    .expect("valid summary");
    Ok([
        carrier::text(&summary)?.join("\n"),
        format!("{:?}", carrier::html(&summary)?),
    ])
}

fn check(name: &str, rows: &[String], sections: &str, found: usize, held: usize, note: bool) {
    let head = if held == 0 {
        format!("{found} finding(s)")
    } else {
        format!("{found} finding(s), {held} requiring confirmation")
    };
    for report in reports(rows, sections).expect("the reports") {
        assert!(
            report.contains(&format!("Carrier list (3 genes): {head}")),
            "{name}: want {head}: {report}"
        );
        if held == 0 {
            assert!(
                !report.contains("requiring confirmation"),
                "{name}: {report}"
            );
        }
        assert_eq!(
            report.contains("More than one ")
                && report.contains("determine which copies carry them"),
            note,
            "{name}: {report}"
        );
    }
}

const A: &str = "chr7:117559590 A>G";
const B: &str = "chr7:117559690 C>T";

#[test]
fn two_unassessed_hits_in_a_recessive_gene_are_no_carrier_findings() {
    let pair = [row("CFTR", A, ""), row("CFTR", B, "")];
    check("a pair", &pair, "", 0, 2, true);
    let text = &reports(&pair, "").expect("the reports")[0];
    assert!(
        text.contains("More than one CFTR variant was found"),
        "{text}"
    );

    // The gene beside it with one hit stays a carrier finding.
    let mut three = pair.to_vec();
    three.push(row("GBE1", "chr3:81500000 A>G", ""));
    check("a pair and a single hit", &three, "", 1, 2, true);
}

/// The second hit can be in the ClinVar section only.
#[test]
fn a_second_hit_outside_the_carrier_list_counts() {
    let hit = |gt: &str| {
        format!(
            r#""clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{"chrom":"chr7","pos":117559690,
            "ref":"C","alt":"T","genotype":"{gt}","gene":"CFTR","significance":"Pathogenic",
            "stars":2,"low_confidence":false}}]}}}},"#
        )
    };
    let one = [row("CFTR", A, "")];
    check("a ClinVar hit", &one, &hit("het"), 0, 1, true);
    check("a reference call", &one, &hit("0/0"), 1, 0, false);
}

/// What the report already said of these rows stays.
#[test]
fn other_rows_keep_their_result() {
    check("one hit", &[row("CFTR", A, "")], "", 1, 0, false);
    check(
        "the same hit twice",
        &[row("CFTR", A, ""), row("CFTR", A, "")],
        "",
        2,
        0,
        false,
    );
    check(
        "an allele the list sets aside",
        &[
            row("BTD", "chr3:15645186 G>C", ""),
            row("BTD", "chr3:15645190 G>C", ""),
        ],
        "",
        2,
        0,
        false,
    );
    let joined = r#","combined_allele":"part of a combined allele: chr7:117559590 AC>GT""#;
    check(
        "a joined allele and its part",
        &[
            row("CFTR", "chr7:117559590 AC>GT", ""),
            row("CFTR", A, joined),
        ],
        "",
        2,
        0,
        false,
    );
}

/// The current collector saves its own answer with each row of a pair.
#[test]
fn an_assessed_pair_keeps_its_answer() {
    for outcome in ["unphased", "unclear"] {
        let saved =
            format!(r#","clinical_assessment":{{"version":8,"outcome":"{outcome}","witness":[]}}"#);
        let rows = [row("CFTR", A, &saved), row("CFTR", B, &saved)];
        for report in reports(&rows, "").expect("the reports") {
            assert!(
                !report.contains("More than one CFTR"),
                "{outcome}: {report}"
            );
        }
    }
}

/// Two hits that can pair hold each other for review. A third one that cannot,
/// here the common allele of partial deficiency, keeps the result it has alone.
#[test]
fn a_third_hit_that_cannot_pair_keeps_its_result() {
    let rows = [
        row("BTD", "chr3:15645186 G>C", ""),
        row("BTD", "chr3:15645190 G>C", ""),
        row("BTD", "chr3:15645290 G>C", ""),
    ];
    check("the pair alone", &rows[1..], "", 0, 2, true);
    check("a pair and a third hit", &rows, "", 1, 2, true);
}
