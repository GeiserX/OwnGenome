//! The collector keeps a pair it could not phase under `carriers` and saves
//! with each row that the phase is not known. The live page's carrier card must
//! not count the two as carrier findings: its own findings hold them for review.

use og_live::results::build;
use og_render::model::Summary;
use og_render::sections::carrier;
use og_summary::collect::carrier::Carrier;
use og_summary::collect::clinvar::Floor;
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::{Dump, Value, dumps, loads};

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

/// The genotype as an older row can have it.
const IN_FULL: &str = "heterozygous";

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

/// The page of a summary with the carrier list `card` and, for `sites`, the
/// ClinVar hits: the card's count, and the level of each finding.
fn page(card: &str, gene: &str, sites: &[Site]) -> (String, Vec<String>, String) {
    page_with(card, gene, sites, "het")
}

/// [`page`], with the `genotype` of the ClinVar hits.
fn page_with(
    card: &str,
    gene: &str,
    sites: &[Site],
    genotype: &str,
) -> (String, Vec<String>, String) {
    let hits: Vec<String> = sites
        .iter()
        .map(|(chrom, pos, r, a)| {
            format!(
                r#"{{"chrom":"{chrom}","pos":{pos},"ref":"{r}","alt":"{a}","genotype":"{genotype}",
                "gene":"{gene}","significance":"Pathogenic","stars":2,"low_confidence":false}}"#
            )
        })
        .collect();
    let clinvar = if hits.is_empty() {
        String::new()
    } else {
        format!(
            r#""clinvar":{{"state":"ok","data":{{"count":{},"hits":[{}]}}}},"#,
            hits.len(),
            hits.join(",")
        )
    };
    let json = format!(r#"{{"sections":{{{clinvar}"carrier":{{"state":"ok","data":{card}}}}}}}"#);
    let doc = build("S", &loads(&json).expect("valid summary"), None).expect("build results");
    let count = list(field(&doc, "chapters"))
        .iter()
        .flat_map(|chapter| list(field(chapter, "sections")))
        .find(|c| text(field(c, "id")) == "carrier-list")
        .and_then(|card| {
            list(field(card, "facts"))
                .iter()
                .find(|f| text(&list(f)[0]) == "Carrier findings")
        })
        .map(|f| text(&list(f)[1]).to_owned())
        .expect("the count");
    let found = list(field(&doc, "findings"));
    let levels = found
        .iter()
        .map(|f| text(field(f, "level")).to_owned())
        .collect();
    (count, levels, format!("{found:?}"))
}

#[test]
fn a_collected_pair_with_no_phase_is_no_carrier_finding() {
    let card = collected("CFTR", &CFTR);
    for (name, sites) in [("carrier list only", &CFTR[..0]), ("ClinVar hits", &CFTR)] {
        let (count, levels, said) = page(&card, "CFTR", sites);
        assert_eq!(count, "0", "{name}");
        assert_eq!(levels, ["review", "review"], "{name}: {said}");
        assert!(said.contains("phase not determined"), "{name}: {said}");
    }
}

#[test]
fn a_pair_that_1_0_1_put_on_separate_copies_is_no_carrier_finding() {
    let (count, levels, said) = page(SAVED_BY_1_0_1, "CFTR", &[]);
    assert_eq!(count, "0");
    assert_eq!(levels, ["review", "review"], "{said}");
    assert!(said.contains("result unclear"), "{said}");
}

#[test]
fn a_joined_allele_and_its_part_keep_their_result() {
    let (count, levels, said) = page(&joined_and_part(), "CFTR", &[]);
    assert_eq!(count, "1");
    assert_eq!(levels, ["review", "carrier"], "{said}");
}

#[test]
fn an_assessed_tet2_pair_is_no_carrier_finding() {
    let (count, levels, said) = page(&collected("TET2", &TET2), "TET2", &[]);
    assert_eq!(count, "0");
    assert_eq!(levels, ["review", "review"], "{said}");
}

/// Without a saved assessment TET2 keeps the carrier results the facts export
/// gives it.
#[test]
fn a_tet2_pair_without_an_assessment_stays_as_exported() {
    let card = unassessed("TET2", &TET2);
    let (count, levels, said) = page(&card, "TET2", &[]);
    assert_eq!(count, "2");
    assert_eq!(levels, ["carrier", "carrier"], "{said}");
    let (count, _, with_hits) = page(&card, "TET2", &TET2);
    assert_eq!(count, "2");
    for said in [said, with_hits] {
        assert!(!said.contains("More than one TET2"), "{said}");
    }
}

#[test]
fn other_results_stay() {
    let (count, levels, said) = page(&collected("CFTR", &CFTR[..1]), "CFTR", &[]);
    assert_eq!(count, "1", "one hit");
    assert_eq!(levels, ["carrier"], "one hit: {said}");

    for (name, card, level, rows) in [
        (
            "separate copies",
            assessed("hom_or_hemizygous", "trans", 8, PAIR),
            "act",
            2,
        ),
        (
            "the same copy",
            assessed("uncertain", "unclear", 4, "[]"),
            "review",
            2,
        ),
        ("homozygous", HOM.to_owned(), "act", 1),
    ] {
        let (count, levels, said) = page(&card, "CFTR", &[]);
        assert_eq!(count, "0", "{name}");
        assert_eq!(levels, vec![level; rows], "{name}: {said}");
    }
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
    let (count, levels, said) = page(&card, "MUTYH", &[]);
    assert_eq!(count, "0");
    assert_eq!(levels, ["review", "review"], "{said}");
    assert!(said.contains("More than one MUTYH"), "{said}");
}

/// A saved assessment names two variants. A third one of the gene that it does
/// not name is still not assessed, on its card and among the ClinVar hits.
#[test]
fn a_saved_pair_does_not_settle_a_third_variant() {
    const THIRD: Site = ("chr7", 117_559_790, "G", "A");
    let pair = assessed("hom_or_hemizygous", "trans", 8, PAIR);
    let card = pair.replace(
        r#""carriers":[]"#,
        r#""carriers":[{"gene":"CFTR","variant":"chr7:117559790 G>A","genotype":"het",
        "inheritance":"AR","significance":"Pathogenic","stars":2,
        "condition":"Cystic fibrosis","low_confidence":false}]"#,
    );
    assert_ne!(card, pair);
    let (count, mut levels, said) = page(&card, "CFTR", &[]);
    levels.sort();
    assert_eq!(count, "0", "{said}");
    assert_eq!(levels, ["act", "act", "review"], "{said}");
    assert_eq!(said.matches("More than one CFTR").count(), 1, "{said}");
    // The hits of the two assessed variants keep the words of the assessment.
    let (_, _, said) = page(&card, "CFTR", &[CFTR[0], CFTR[1], THIRD]);
    let held = said.matches("More than one CFTR").count();
    let (_, _, two) = page(&pair, "CFTR", &CFTR);
    assert_eq!(two.matches("More than one CFTR").count(), 0, "{two}");
    assert!((1..=2).contains(&held), "{held}: {said}");
}

/// What the page and the report say of `card`: the page's count, its levels and
/// its words, then the report. The genotype reads "het" in all of them.
fn both(card: &str) -> (String, Vec<String>, String, String) {
    let (count, levels, said) = page(card, "", &[]);
    let summary = Summary::parse(&format!(
        r#"{{"sections":{{"carrier":{{"state":"ok","data":{card}}}}}}}"#
    ))
    .expect("valid summary");
    let report = carrier::text(&summary).expect("the report").join("\n");
    (
        count,
        levels,
        said.replace(IN_FULL, "het"),
        report.replace(IN_FULL, "het"),
    )
}

fn in_full(card: &str) -> String {
    let full = card.replace(r#""genotype":"het""#, &format!(r#""genotype":"{IN_FULL}""#));
    assert_ne!(full, card);
    full
}

#[test]
fn an_unassessed_pair_in_full_words_stays_held() {
    let card = unassessed("CFTR", &CFTR);
    let full = both(&in_full(&card));
    assert_eq!(full, both(&card));
    let (count, _, said, report) = full;
    assert_eq!(count, "0");
    for text in [said, report] {
        assert!(text.contains("More than one CFTR"), "{text}");
    }
}

/// Without a carrier row the ClinVar hits speak for themselves.
#[test]
fn two_clinvar_hits_in_full_words_say_that_they_may_be_a_pair() {
    let card = unassessed("CFTR", &[]);
    for genotype in ["het", IN_FULL] {
        let (_, levels, said) = page_with(&card, "CFTR", &CFTR, genotype);
        assert_eq!(levels, ["review", "review"], "{genotype}: {said}");
        assert!(said.contains("More than one CFTR"), "{genotype}: {said}");
    }
}

/// The list gives RPE65 a dominant condition beside its recessive one.
#[test]
fn a_dominant_gene_in_full_words_is_no_carrier_finding() {
    let card = unassessed("RPE65", &[("chr1", 68_438_201, "C", "T")]);
    let full = both(&in_full(&card));
    assert_eq!(full, both(&card));
    let (count, levels, said, report) = full;
    assert_eq!(count, "0");
    assert_eq!(levels, ["review"], "{said}");
    assert!(
        report.contains("not a carrier finding: one changed copy of RPE65"),
        "{report}"
    );
}

#[test]
fn an_unclear_dmd_call_in_full_words_keeps_its_follow_up() {
    let card = unassessed("DMD", &[("chrX", 31_500_000, "C", "T")])
        .replace(r#""inheritance":"AR""#, r#""inheritance":"XL""#)
        .replace(
            r#""low_confidence":false"#,
            r#""low_confidence":false,"clinical_assessment":{"version":5,"outcome":"unclear","witness":[]}"#,
        );
    let full = both(&in_full(&card));
    assert_eq!(full, both(&card));
    assert!(full.2.contains("cardiac assessment"), "{}", full.2);
}
