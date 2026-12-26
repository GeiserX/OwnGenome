//! The collector keeps a pair it could not phase under `carriers` and saves
//! with each row that the phase is not known. The two changes can lie on both
//! copies, so the report must not count them as carrier findings.

use og_render::model::Summary;
use og_render::sections::carrier;
use og_summary::collect::carrier::Carrier;
use og_summary::collect::clinvar::Floor;
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::{Dump, Value, dumps};

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");

type Site = (&'static str, u32, &'static str, &'static str);
const CFTR: [Site; 2] = [
    ("chr7", 117_559_590, "A", "G"),
    ("chr7", 117_559_690, "C", "T"),
];
const TET2: [Site; 2] = [
    ("chr4", 105_234_000, "T", "A"),
    ("chr4", 105_234_100, "G", "A"),
];

/// The carrier list the collector makes of heterozygous calls at `sites` that
/// no read phases.
fn collected(gene: &str, sites: &[Site]) -> String {
    collected_with(gene, sites, "")
}

/// [`collected`], with `info` in the INFO of the first call.
fn collected_with(gene: &str, sites: &[Site], info: &str) -> String {
    let hits = sites
        .iter()
        .enumerate()
        .map(|(i, (chrom, pos, r, a))| {
            [
                *chrom,
                &pos.to_string(),
                ".",
                r,
                a,
                ".",
                "PASS",
                &format!(
                    "GENEINFO={gene}:1;CLNSIG=Pathogenic;\
                     CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts{}",
                    if i == 0 { info } else { "" }
                ),
                "GT:GQ:DP:AD",
                "0/1:50:100:50,50",
            ]
            .map(str::to_owned)
            .to_vec()
        })
        .collect();
    let deletions = DeletionInputs {
        annotsv: Ok(None),
        annotsv_unclassified: None,
        annotsv_doubt: None,
        step35: Ok(None),
    };
    let card = Carrier::read(ASSETS, &Ok((Floor::default(), hits)), &deletions)
        .expect("the collector's carrier list")
        .to_json();
    let Value::Object(fields) = &card else {
        panic!("{card:?}")
    };
    // The collector files the rows under `carriers`: the reader sorts them.
    assert!(
        matches!(&fields["carriers"], Value::Array(rows) if rows.len() == sites.len()),
        "{gene}: {card:?}"
    );
    dumps(&card, &Dump::default()).expect("the list as JSON")
}

/// A saved list with the two CFTR rows filed under `list`, as the collector
/// files a pair with this `outcome`.
fn assessed(list: &str, outcome: &str, version: u8, witness: &str) -> String {
    let rows = ["chr7:117559590 A>G", "chr7:117559690 C>T"].map(|variant| {
        format!(
            r#"{{"gene":"CFTR","variant":"{variant}","genotype":"het","inheritance":"AR",
            "significance":"Pathogenic","stars":2,"condition":"Cystic fibrosis","low_confidence":false,
            "clinical_assessment":{{"version":{version},"outcome":"{outcome}","witness":{witness}}}}}"#
        )
    });
    let mut lists = [
        ("carriers", ""),
        ("hom_or_hemizygous", ""),
        ("uncertain", ""),
    ];
    let rows = rows.join(",");
    for (name, filed) in &mut lists {
        if *name == list {
            *filed = &rows;
        }
    }
    let lists = lists.map(|(name, filed)| format!(r#""{name}":[{filed}]"#));
    format!(
        r#"{{"genes_on_list":3,"set_aside":[],{}}}"#,
        lists.join(",")
    )
}

/// The same list without what the collector says of the rows, as an older
/// release saved it.
fn unassessed(gene: &str, sites: &[Site]) -> String {
    let rows: Vec<String> = sites
        .iter()
        .map(|(chrom, pos, r, a)| {
            format!(
                r#"{{"gene":"{gene}","variant":"{chrom}:{pos} {r}>{a}","genotype":"het",
                "inheritance":"AR","significance":"Pathogenic","stars":2,
                "condition":"Condition of {gene}","low_confidence":false}}"#
            )
        })
        .collect();
    format!(
        r#"{{"genes_on_list":3,"carriers":[{}],"hom_or_hemizygous":[],"set_aside":[]}}"#,
        rows.join(",")
    )
}

/// What release 1.0.1 saved for two changes that reads place on separate
/// copies: both rows under `carriers`, with an assessment whose version today's
/// reader does not take as proof. The calls are made up.
const SAVED_BY_1_0_1: &str = r#"{"genes_on_list":3292,"list":"assets/carrier_genes.tsv","carriers":[
    {"gene":"CFTR","variant":"chr7:117559590 A>T","significance":"Pathogenic","stars":0,"gq":60,"dp":40,
    "low_confidence":false,"inheritance":"AR","condition":"Cystic fibrosis",
    "clinvar_condition":"Cystic fibrosis","clinvar_condition_ids":[],"genotype":"het","zygosity":"het",
    "interpretation":"two pathogenic alleles","clinical_assessment":{"version":7,"outcome":"trans",
    "witness":["chr7:117559590 A>T","chr7:117559630 A>G"]}},
    {"gene":"CFTR","variant":"chr7:117559630 A>G","significance":"Pathogenic","stars":0,"gq":60,"dp":40,
    "low_confidence":false,"inheritance":"AR","condition":"Cystic fibrosis",
    "clinvar_condition":"Cystic fibrosis","clinvar_condition_ids":[],"genotype":"het","zygosity":"het",
    "interpretation":"two pathogenic alleles","clinical_assessment":{"version":7,"outcome":"trans",
    "witness":["chr7:117559590 A>T","chr7:117559630 A>G"]}}],
    "hom_or_hemizygous":[],"set_aside":[],"two_hits":{"genes":[],"deletions_read":[],
    "deletions_not_read":["AnnotSV (step 05): no table","step 35's copy-number tables: none"]}}"#;

/// A joined allele and one of its parts, which share their sequence: one
/// change. Nothing phases the parts, so the reader holds the joined one.
fn joined_and_part() -> String {
    collected_with(
        "CFTR",
        &[
            ("chr7", 117_559_593, "TA", "AC"),
            ("chr7", 117_559_593, "T", "A"),
        ],
        ";PGP_JOINED_FROM=chr7:117559593:T:A|chr7:117559594:A:C",
    )
}

const PAIR: &str = r#"["chr7:117559590 A>G","chr7:117559690 C>T"]"#;
const HOM: &str = r#"{"genes_on_list":3,"carriers":[],"set_aside":[],"hom_or_hemizygous":[
    {"gene":"CFTR","variant":"chr7:117559590 A>G","genotype":"hom","inheritance":"AR",
    "significance":"Pathogenic","stars":2,"condition":"Cystic fibrosis","low_confidence":false,
    "clinical_assessment":{"version":5,"outcome":"hom","witness":["chr7:117559590 A>G"]}}]}"#;

fn reports(card: &str) -> [String; 2] {
    let summary = Summary::parse(&format!(
        r#"{{"sections":{{"carrier":{{"state":"ok","data":{card}}}}}}}"#
    ))
    .expect("valid summary");
    [
        carrier::text(&summary).expect("the text report").join("\n"),
        format!("{:?}", carrier::html(&summary).expect("the HTML report")),
    ]
}

/// Both reports of `card` give the counts `head`, and say `phrase` when it is
/// given.
fn check(name: &str, card: &str, head: &str, phrase: Option<&str>) {
    for report in reports(card) {
        assert!(
            report.contains(&format!(" genes): {head}")),
            "{name}: want {head}: {report}"
        );
        assert_eq!(
            report.contains("requiring confirmation"),
            head.contains("requiring confirmation"),
            "{name}: {report}"
        );
        if let Some(phrase) = phrase {
            assert!(report.contains(phrase), "{name}: {phrase}: {report}");
        }
    }
}

const NOT_PHASED: Option<&str> =
    Some("two variants found, phase not determined; confirm with clinical testing");

#[test]
fn a_collected_pair_with_no_phase_is_no_carrier_finding() {
    let pair = collected("CFTR", &CFTR);
    check(
        "CFTR pair",
        &pair,
        "0 finding(s), 2 requiring confirmation",
        NOT_PHASED,
    );
}

#[test]
fn a_pair_that_1_0_1_put_on_separate_copies_is_no_carrier_finding() {
    check(
        "saved by 1.0.1",
        SAVED_BY_1_0_1,
        "0 finding(s), 2 requiring confirmation",
        Some("result unclear; confirm with clinical testing"),
    );
}

#[test]
fn a_joined_allele_and_its_part_keep_their_result() {
    check(
        "joined",
        &joined_and_part(),
        "1 finding(s), 1 requiring confirmation",
        None,
    );
}

#[test]
fn an_assessed_tet2_pair_is_no_carrier_finding() {
    check(
        "TET2, assessed",
        &collected("TET2", &TET2),
        "0 finding(s), 2 requiring confirmation",
        NOT_PHASED,
    );
}

/// Without a saved assessment TET2 keeps the carrier results the facts export
/// gives it.
#[test]
fn a_tet2_pair_without_an_assessment_stays_as_exported() {
    let card = unassessed("TET2", &TET2);
    check("TET2, not assessed", &card, "2 finding(s)", None);
    for report in reports(&card) {
        assert!(!report.contains("More than one TET2"), "{report}");
    }
}

#[test]
fn other_results_stay() {
    check(
        "one hit",
        &collected("CFTR", &CFTR[..1]),
        "1 finding(s)",
        None,
    );
    check(
        "separate copies",
        &assessed("hom_or_hemizygous", "trans", 8, PAIR),
        "2 result(s) with no unchanged copy (not a carrier pattern), 0 carrier finding(s)",
        Some("two pathogenic alleles"),
    );
    // The collector files a pair on one copy as unclear.
    check(
        "the same copy",
        &assessed("uncertain", "unclear", 4, "[]"),
        "0 finding(s), 2 requiring confirmation",
        Some("result unclear"),
    );
    check(
        "homozygous",
        HOM,
        "1 result(s) with no unchanged copy (not a carrier pattern), 0 carrier finding(s)",
        None,
    );
}

#[test]
fn a_mutyh_pair_stays_held() {
    let card = unassessed(
        "MUTYH",
        &[
            ("chr1", 45_331_560, "A", "T"),
            ("chr1", 45_334_000, "G", "A"),
        ],
    );
    check(
        "MUTYH",
        &card,
        "0 finding(s), 2 requiring confirmation",
        Some("More than one MUTYH variant was found"),
    );
}
