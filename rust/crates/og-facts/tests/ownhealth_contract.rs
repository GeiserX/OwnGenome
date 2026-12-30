//! What the facts file says of two calls a reader can take for something else:
//! a reference call of a pharmacogene whose reference allele is not `*1`, and
//! a finding in an X-linked gene. Each file comes from a made-up run and is
//! checked against OwnHealth's schema. The PharmCAT report is PharmCAT's own
//! example, which calls CACNA1S and RYR1 `Reference/Reference`.

use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use og_facts::build::{Genome, build};
use og_facts::panels::Panels;
use pycompat::json::{Value, loads};

const SAMPLE: &str = "SYN-01";

/// A made-up genome: every odd 1-based position is A, every even one C.
struct Bases;

impl Genome for Bases {
    fn get(&mut self, _: &str, start: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((start..end)
            .map(|p| if p % 2 == 0 { b'A' } else { b'C' })
            .collect())
    }
}

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k),
        _ => None,
    })
}

fn st<'a>(v: &'a Value, path: &[&str]) -> &'a str {
    match get(v, path) {
        Some(Value::Str(t)) => t,
        _ => "",
    }
}

fn arr<'a>(v: &'a Value, key: &str) -> &'a [Value] {
    match get(v, &[key]) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

static PANELS: LazyLock<Panels> =
    LazyLock::new(|| Panels::load(&repo().join("assets")).expect("assets load"));

static SCHEMA: LazyLock<Value> = LazyLock::new(|| {
    let path = repo().join("assets/ownhealth/genome-facts.v1.json");
    loads(&std::fs::read_to_string(path).unwrap()).unwrap()
});

/// The hard-to-read genes of step 16b's catalogue, as a summary counts them.
fn hard_genes() -> usize {
    og_summary::collect::sections::read_catalog(repo().join("assets").to_str().unwrap())
        .unwrap()
        .iter()
        .filter(|r| r.reasons != "clinical_panel")
        .count()
}

/// The facts file of a whole genome read at 31.5x with these `sections`, in a
/// folder whose PharmCAT report is `report`. It meets OwnHealth's schema.
fn export(name: &str, sex: &str, sections: &str, report: &str, panels: &Panels) -> Value {
    let root =
        std::env::temp_dir().join(format!("og-facts-contract-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let dir = root.join(SAMPLE);
    for d in ["pharmcat", "annotsv"] {
        std::fs::create_dir_all(dir.join(d)).unwrap();
    }
    std::fs::write(dir.join(format!("pharmcat/{SAMPLE}.report.json")), report).unwrap();
    let sv = format!("annotsv/{SAMPLE}_sv_class4_5_checked.tsv");
    std::fs::write(dir.join(&sv), "").unwrap();
    let summary = format!(
        r#"{{"schema_version":2,"sample":"{SAMPLE}","generated_utc":"2026-10-01 09:15 UTC",
        "run":{{"declared_sex":"{sex}"}},"manifest":[],"sections":{{
        "read_count":{{"state":"ok","data":{{}}}},
        "annotsv":{{"state":"ok","source":"{sv}","data":{{"count":0,"rows":[],"downgraded":[],"consensus":null}}}},
        "coverage":{{"state":"ok","data":{{"mean_depth":31.5}}}},
        "callability":{{"state":"ok","data":{{"catalog_genes":{},"not_read":[],"not_read_owned":[]}}}},
        {sections}}}}}"#,
        hard_genes()
    );
    std::fs::write(dir.join("summary.json"), summary).unwrap();
    let doc = build(SAMPLE, &dir, panels, &mut Bases).expect("builds").doc;
    std::fs::remove_dir_all(&root).unwrap();
    let errors = og_dev::schema::validate(&SCHEMA, &doc).unwrap();
    assert!(errors.is_empty(), "{name}: {errors:?}");
    doc
}

/// The one fact of `gene` in `doc`.
fn only<'a>(doc: &'a Value, gene: &str) -> &'a Value {
    let found: Vec<&Value> = arr(doc, "facts")
        .iter()
        .filter(|f| st(f, &["gene"]) == gene)
        .collect();
    assert_eq!(found.len(), 1, "{gene}: {found:?}");
    found[0]
}

/// Whether `text` is a string anywhere in `v`.
fn holds(v: &Value, text: &str) -> bool {
    match v {
        Value::Str(t) => t == text,
        Value::Array(a) => a.iter().any(|v| holds(v, text)),
        Value::Object(m) => m.iter().any(|(_, v)| holds(v, text)),
        _ => false,
    }
}

const REFERENCE: &str = "Reference/Reference";
const UNCERTAIN: &str = "Uncertain Susceptibility";
const SUSCEPTIBLE: &str = "Malignant Hyperthermia Susceptibility";

/// The facts file of a run that calls CACNA1S and RYR1 as `calls` (a
/// diplotype and its phenotype), in the summary and in PharmCAT's report.
fn malignant_hyperthermia_genes(name: &str, calls: [(&str, &str); 2]) -> Value {
    let example = repo().join("tests/fixtures/pharmcat/pharmcat-docs-example.json");
    let mut report = std::fs::read_to_string(example).unwrap();
    let mut rows = Vec::new();
    for (gene, (diplotype, phenotype)) in ["CACNA1S", "RYR1"].into_iter().zip(calls) {
        let (first, second) = diplotype.split_once('/').unwrap();
        let call = |label: &str, phenotype: &str, first: &str, second: &str| {
            format!(
                r#"{{"gene":"{gene}","label":"{label}","phenotypes":["{phenotype}"],"activityScore":null,"outsidePhenotype":false,"allele1":{{"gene":"{gene}","name":"{first}","function":"Normal function"}},"allele2":{{"gene":"{gene}","name":"{second}","function":"Normal function"}}"#
            )
        };
        let old = call(REFERENCE, UNCERTAIN, "Reference", "Reference");
        assert!(report.contains(&old), "the example's {gene} call");
        report = report.replace(&old, &call(diplotype, phenotype, first, second));
        rows.push(format!(
            r#"{{"gene":"{gene}","diplotype":"{diplotype}","phenotype":"{phenotype}","status":"{}"}}"#,
            if diplotype == REFERENCE { "normal" } else { "non-normal" }
        ));
    }
    let sections = format!(
        r#""clinvar":{{"state":"ok","data":{{"hits":[]}}}},
        "pharmcat":{{"state":"ok","source":"pharmcat/{SAMPLE}.report.json","data":{{"version":"3.4.0"}}}},
        "cpic":{{"state":"ok","data":{{"undocumented_checked":true,"genes":[{}]}}}}"#,
        rows.join(",")
    );
    export(name, "female", &sections, &report, &PANELS)
}

/// The reference call has its own state, and nothing in it reads as a changed
/// copy: no cited site, no `alt`, no phenotype word, no clinical follow-up.
#[test]
fn a_named_reference_diplotype_is_a_reference_call() {
    let doc = malignant_hyperthermia_genes("reference", [(REFERENCE, UNCERTAIN); 2]);
    for gene in ["CACNA1S", "RYR1"] {
        let f = only(&doc, gene);
        assert_eq!(st(f, &["category"]), "pgx", "{gene}");
        assert_eq!(
            get(f, &["value"]),
            Some(&loads(r#"{"diplotype":"Reference/Reference","call_state":"ref"}"#).unwrap()),
            "{gene}"
        );
        for absent in ["variants", "condition", "confirm_clinically"] {
            assert!(get(f, &[absent]).is_none(), "{gene} {absent}: {f:?}");
        }
        assert!(!holds(f, "alt"), "{gene}: {f:?}");
        // The guidance PharmCAT ties to the call stays, and brings no
        // phenotype back that a reader could take for a changed function.
        let guidance = arr(f, "drug_guidance");
        assert!(!guidance.is_empty(), "{gene}: {f:?}");
        for row in guidance {
            assert!(get(row, &["phenotype"]).is_none(), "{gene}: {row:?}");
        }
        assert_eq!(st(f, &["confidence", "level"]), "high", "{gene}");
        assert_eq!(
            st(f, &["confidence", "basis"]),
            "PharmCAT 3.4.0 on the genome's calls",
            "{gene}"
        );
        assert_eq!(st(f, &["sensitivity", "level"]), "normal", "{gene}");
        let covered: Vec<&Value> = arr(&doc, "coverage")
            .iter()
            .filter(|c| st(c, &["id"]) == gene)
            .collect();
        assert_eq!(covered.len(), 1, "{gene}");
        assert_eq!(st(covered[0], &["state"]), "assessed", "{covered:?}");
    }
}

/// The control: one variant allele, in either place, makes the same gene
/// `alt`, and leaves the other gene's reference call as it is.
#[test]
fn a_variant_allele_of_the_same_gene_is_an_alt_call() {
    let reference = (REFERENCE, UNCERTAIN);
    for (index, (calls, changed, other)) in [
        (
            [("Reference/c.520C>T", SUSCEPTIBLE), reference],
            "CACNA1S",
            "RYR1",
        ),
        (
            [("c.520C>T/Reference", SUSCEPTIBLE), reference],
            "CACNA1S",
            "RYR1",
        ),
        (
            [reference, ("Reference/c.7300G>A", SUSCEPTIBLE)],
            "RYR1",
            "CACNA1S",
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let doc = malignant_hyperthermia_genes(&format!("variant-{index}"), calls);
        let diplotype = calls[usize::from(changed == "RYR1")].0;
        let f = only(&doc, changed);
        assert_eq!(st(f, &["category"]), "pgx");
        assert_eq!(st(f, &["value", "diplotype"]), diplotype);
        assert_eq!(st(f, &["value", "call_state"]), "alt", "{diplotype}");
        assert!(get(f, &["variants"]).is_none(), "{f:?}");
        assert_eq!(st(only(&doc, other), &["value", "call_state"]), "ref");
    }
}

/// The facts file of a run with one pathogenic ClinVar hit, A>G at `pos`.
/// `counted` puts the hit on the ACMG secondary findings card.
struct Hit {
    gene: &'static str,
    chrom: &'static str,
    pos: u64,
    condition: &'static str,
}

impl Hit {
    fn export(&self, name: &str, sex: &str, genotype: &str, counted: bool, p: &Panels) -> Value {
        let Hit {
            gene,
            chrom,
            pos,
            condition,
        } = self;
        let card = if counted {
            format!(
                r#","acmg_sf":{{"state":"ok","data":{{"clinvar_hits":[{{"gene":"{gene}","variant":"{chrom}:{pos} A>G"}}]}}}}"#
            )
        } else {
            String::new()
        };
        let sections = format!(
            r#""clinvar":{{"state":"ok","data":{{"hits":[{{"stars":2,"chrom":"{chrom}","pos":{pos},"ref":"A","alt":"G",
            "genotype":"{genotype}","gene":"{gene}","significance":"Pathogenic","dp":35,"gq":60,
            "low_confidence":false,"clinvar_condition":"{condition}"}}]}}}}{card}"#
        );
        export(&format!("{name}-{gene}"), sex, &sections, "{}", p)
    }
}

const GLA: Hit = Hit {
    gene: "GLA",
    chrom: "chrX",
    pos: 101_400_001,
    condition: "Fabry disease",
};

/// X-linked genes of the carrier list with the code of their row: GLA is `XL`
/// with a dominant mark, MECP2 `XLD`, DMD and F8 `XL` without a mark.
const X_LINKED: [(Hit, &str, Option<&str>); 4] = [
    (GLA, "XL", Some("XLD")),
    (
        Hit {
            gene: "MECP2",
            chrom: "chrX",
            pos: 154_030_001,
            condition: "Atypical Rett syndrome",
        },
        "XLD",
        None,
    ),
    (
        Hit {
            gene: "DMD",
            chrom: "chrX",
            pos: 32_000_001,
            condition: "Duchenne muscular dystrophy",
        },
        "XL",
        None,
    ),
    (
        Hit {
            gene: "F8",
            chrom: "chrX",
            pos: 154_900_001,
            condition: "Hemophilia A",
        },
        "XL",
        None,
    ),
];

/// Dominant or recessive, an X-linked condition has the one code `XL`, and one
/// changed copy is a finding about the person, never a carrier finding.
#[test]
fn an_x_linked_finding_has_one_code_and_is_never_a_carrier_finding() {
    for (hit, listed, dominant) in &X_LINKED {
        let gene = hit.gene;
        let row = PANELS.carrier_gene(gene).expect("on the carrier list");
        assert_eq!(row.inheritance, *listed, "{gene}");
        assert_eq!(row.dominant.as_deref(), *dominant, "{gene}");
        for (sex, called, zygosity, gt) in [
            ("female", "het", "het", "0/1"),
            ("female", "hom", "hom", "1/1"),
            ("male", "hom", "hemi", "1"),
        ] {
            let doc = hit.export(&format!("x-{sex}-{called}"), sex, called, false, &PANELS);
            let f = only(&doc, gene);
            let at = format!("{gene} {sex} {called}");
            assert_eq!(st(f, &["category"]), "monogenic_pathogenic", "{at}");
            assert_eq!(st(f, &["condition", "name"]), hit.condition, "{at}");
            assert_eq!(st(f, &["condition", "inheritance"]), "XL", "{at}");
            let genotype = get(&arr(f, "variants")[0], &["genotype"]).unwrap();
            assert_eq!(st(genotype, &["call_state"]), "alt", "{at}");
            assert_eq!(st(genotype, &["zygosity"]), zygosity, "{at}");
            assert_eq!(st(genotype, &["gt"]), gt, "{at}");
            assert_eq!(
                st(f, &["summary"]).contains("one changed copy of an X-linked gene can have signs"),
                called == "het",
                "{at}"
            );
        }
    }
}

/// The control: the same run with a recessive gene gives a carrier finding.
#[test]
fn an_autosomal_recessive_heterozygote_is_a_carrier_finding() {
    let cftr = Hit {
        gene: "CFTR",
        chrom: "chr7",
        pos: 117_300_001,
        condition: "Cystic fibrosis",
    };
    let doc = cftr.export("recessive", "female", "het", false, &PANELS);
    let f = only(&doc, "CFTR");
    assert_eq!(st(f, &["category"]), "carrier");
    assert_eq!(st(f, &["condition", "inheritance"]), "AR");
}

/// A row coded `XLR`, `XLD` or `XL` gives one and the same finding.
#[test]
fn every_x_linked_code_of_the_list_exports_the_same_finding() {
    let mut panels = Panels::load(&repo().join("assets")).unwrap();
    let mut findings = Vec::new();
    for code in ["XL", "XLR", "XLD"] {
        for (hit, ..) in &X_LINKED {
            let row = panels.carrier.iter_mut().find(|c| c.span.gene == hit.gene);
            row.expect("on the carrier list").inheritance = code.to_owned();
        }
        findings.push(X_LINKED.each_ref().map(|(hit, ..)| {
            let doc = hit.export(&format!("code-{code}"), "female", "het", false, &panels);
            let f = only(&doc, hit.gene).clone();
            assert_eq!(st(&f, &["condition", "inheritance"]), "XL", "{code}");
            f
        }));
    }
    assert_eq!(findings[0], findings[1]);
    assert_eq!(findings[0], findings[2]);
}

/// A gene of the ACMG list whose hit the card counts: `acmg_sf`, same code.
#[test]
fn an_x_linked_acmg_finding_has_the_same_code() {
    let doc = GLA.export("acmg", "female", "het", true, &PANELS);
    let f = only(&doc, "GLA");
    assert_eq!(st(f, &["category"]), "acmg_sf");
    assert_eq!(st(f, &["condition", "inheritance"]), "XL");
}

/// A condition the list does not hold for the gene keeps its name and gets no
/// inheritance: the list's code is not known to be that condition's.
#[test]
fn a_condition_off_the_list_has_no_inheritance() {
    let other = Hit {
        condition: "A made-up disorder",
        ..GLA
    };
    let doc = other.export("off-list", "female", "het", false, &PANELS);
    let f = only(&doc, "GLA");
    assert_eq!(st(f, &["category"]), "monogenic_pathogenic");
    assert_eq!(st(f, &["condition", "name"]), other.condition);
    assert!(get(f, &["condition", "inheritance"]).is_none(), "{f:?}");
}

/// The schema check of [`export`] can fail: OwnHealth has no `XLD` or `XLR`.
#[test]
fn the_schema_refuses_a_code_of_the_list_that_is_not_ownhealths() {
    let doc = GLA.export("refused", "female", "het", false, &PANELS);
    for code in ["XLD", "XLR"] {
        let mut bad = doc.clone();
        if let Value::Object(m) = &mut bad
            && let Some(Value::Array(facts)) = m.get_mut("facts")
            && let Value::Object(f) = &mut facts[0]
            && let Some(Value::Object(condition)) = f.get_mut("condition")
        {
            condition.insert("inheritance".to_owned(), Value::Str(code.into()));
        }
        let errors = og_dev::schema::validate(&SCHEMA, &bad).unwrap();
        assert_eq!(errors.len(), 1, "{code}: {errors:?}");
        assert!(errors[0].contains("inheritance"), "{code}: {errors:?}");
    }
}
