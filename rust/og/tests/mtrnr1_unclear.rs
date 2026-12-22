//! An increased-risk MT-RNR1 allele that passed and is held back by another
//! change at its own position is not a bare No Result: every report says why
//! it is unclear, in one sentence, and gives no drug guidance for it.
//!
//! The chain runs as steps 20, 07 and 27 leave it: invented chrM calls, `og
//! pgx mito-merge`, PharmCAT's report, `og pgx cpic-report`, the summary, the
//! text and HTML reports and the live page. The MT-RNR1 entry of PharmCAT's
//! report has the fields PharmCAT 3.4.0 writes for such an outside call.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use serde_json::json;
use std::{fs, path::PathBuf};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../..");
const FILTERED: &str = "Result unclear. m.1555A>G was called and passed the checks, but another change at the same position was filtered out. This variant raises the risk of hearing loss from aminoglycoside antibiotics. See the mitochondrial report, and have it confirmed before such an antibiotic is used.";
const PASSED: &str = "Result unclear. m.1555A>G was called and passed the checks, but another change at the same position was called too. This variant raises the risk of hearing loss from aminoglycoside antibiotics. See the mitochondrial report, and have it confirmed before such an antibiotic is used.";
const UNKNOWN: &str = "Result unclear. m.1555A>G was called and passed the checks, but it is not known whether another change at the same position passed the checks. This variant raises the risk of hearing loss from aminoglycoside antibiotics. See the mitochondrial report, and have it confirmed before such an antibiotic is used.";

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

struct Pages {
    outside: String,
    table: String,
    drugs: String,
    text: String,
    html: String,
    live: String,
    findings: Vec<(String, String, String)>,
}

/// The MT-RNR1 diplotype PharmCAT 3.4.0 writes for one line of outside calls.
fn diplotype(line: &str) -> serde_json::Value {
    let cells: Vec<&str> = line.split('\t').collect();
    assert_eq!(cells[0], "MT-RNR1");
    let (allele, phenotype, label) = match cells[..] {
        [_, "", sentence] => (json!(null), sentence, sentence),
        [_, name] => (
            json!({"gene": "MT-RNR1", "name": name, "function": "Increased risk of aminoglycoside-induced hearing loss", "reference": false}),
            "increased risk of aminoglycoside-induced hearing loss",
            name,
        ),
        _ => panic!("{line}"),
    };
    json!({"allele1": allele, "allele2": null, "gene": "MT-RNR1", "phenotypes": [phenotype],
        "outsidePhenotype": cells.len() == 3, "activityScore": null, "lookupKey": [phenotype], "label": label})
}

/// `records` as `ALTS STATUS AF`: one chrM:1555 record.
fn run(name: &str, alts: &str, status: &str, af: &str) -> Pages {
    let scratch = Scratch(
        std::env::temp_dir().join(format!("og-mtrnr1-unclear-{name}-{}", std::process::id())),
    );
    let root = scratch.0.join("S");
    for d in ["mito", "pharmcat", "cpic"] {
        fs::create_dir_all(root.join(d)).unwrap();
    }
    let path = |p: &str| root.join(p).to_str().unwrap().to_owned();
    let read = |p: &str| fs::read_to_string(root.join(p)).unwrap();
    fs::write(
        path("mito/calls.vcf"),
        format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AF\t0/1:0.999\n\
             chrM\t1555\t.\tA\t{alts}\t.\tPASS\tAS_FilterStatus={status}\tGT:AF\t0/1:{af}\n"
        ),
    )
    .unwrap();
    let args = [
        "--jar",
        &format!("{REPO}/tests/parity/inputs/pgx-mito-merge/pharmcat.jar"),
        "--mito",
        &path("mito/calls.vcf"),
        "--out",
        &path("outside.tsv"),
    ]
    .map(str::to_owned);
    assert_eq!(og_filters::mito::cli(&args), 0);
    let outside = read("outside.tsv");

    let mut report: serde_json::Value = serde_json::from_str(
        &fs::read_to_string(format!("{REPO}/tests/fixtures/pharmcat/report-3.4.0.json")).unwrap(),
    )
    .unwrap();
    if let Some(line) = outside.lines().next() {
        let gene = &mut report["genes"]["MT-RNR1"];
        gene["callSource"] = json!("OUTSIDE");
        gene["sourceDiplotypes"] = json!([diplotype(line)]);
        gene["recommendationDiplotypes"] = json!([diplotype(line)]);
    }
    fs::write(path("pharmcat/S.report.json"), report.to_string()).unwrap();
    let args = [
        "cpic-report",
        "--sample",
        "S",
        "--report",
        &path("pharmcat/S.report.json"),
        "--outdir",
        &path("cpic"),
    ]
    .map(str::to_owned);
    assert_eq!(og_pgx::main(&args), 0);

    let v = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let show = |v: &Value| dumps(v, &Dump::default()).unwrap();
    let summary = og_render::model::Summary::parse(&show(&v)).unwrap();
    Pages {
        outside,
        table: read("cpic/S_phenotypes.tsv"),
        drugs: read("cpic/S_cpic_recommendations.txt"),
        text: og_render::text::report(&summary).unwrap(),
        html: og_render::html::report(&summary).unwrap(),
        live: show(&og_live::results::build("S", &v, None).unwrap()),
        findings: og_live::results::findings(&v)
            .unwrap()
            .into_iter()
            .filter(|f| f.title.starts_with("MT-RNR1"))
            .map(|f| (f.level.to_owned(), f.title, f.text))
            .collect(),
    }
}

fn row(table: &str) -> Vec<&str> {
    table
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|r| r[0] == "MT-RNR1")
        .expect("an MT-RNR1 row")
}

#[test]
fn a_held_back_increased_risk_allele_reads_unclear_everywhere() {
    for (name, alts, status, af, sentence) in [
        ("5pc", "G,C", "SITE|weak_evidence", "0.95,0.05", FILTERED),
        ("30pc", "G,C", "SITE|weak_evidence", "0.70,0.30", FILTERED),
        ("no-af", "C,G", "weak_evidence|SITE", ".,0.98", FILTERED),
        ("passed", "G,C", "SITE|SITE", "0.70,0.30", PASSED),
        ("unknown", "G,C", "SITE|", "0.70,0.30", UNKNOWN),
        // The strongest evidence gives the reason.
        (
            "both",
            "G,C,T",
            "SITE|weak_evidence|SITE",
            "0.50,0.30,0.20",
            PASSED,
        ),
    ] {
        let p = run(name, alts, status, af);
        assert_eq!(p.outside, format!("MT-RNR1\t\t{sentence}\n"), "{name}");
        assert_eq!(
            row(&p.table),
            ["MT-RNR1", "Unknown", sentence, "unclear"],
            "{name}"
        );
        assert!(
            p.drugs.contains(&format!("\n  MT-RNR1 -- {sentence}\n")),
            "{name}: {}",
            p.drugs
        );
        // No drug is listed for it.
        assert!(!p.drugs.contains("amikacin"), "{name}: {}", p.drugs);
        assert!(p.text.contains(sentence), "{name}: {}", p.text);
        assert!(
            p.html.contains(&sentence.replace('>', "&gt;")),
            "{name}: {}",
            p.html
        );
        assert!(p.live.contains(sentence), "{name}");
        let want = (
            "medicine".to_owned(),
            "MT-RNR1: result unclear".to_owned(),
            sentence.to_owned(),
        );
        assert_eq!(p.findings, [want], "{name}");
    }
}

#[test]
fn an_allele_that_nothing_contradicts_keeps_its_drug_guidance() {
    for (name, alts, status, af) in [
        ("alone", "G", "SITE", "0.98"),
        ("1pc", "G,C", "SITE|weak_evidence", "0.98,0.01"),
    ] {
        let p = run(name, alts, status, af);
        assert_eq!(p.outside, "MT-RNR1\tm.1555A>G\n", "{name}");
        assert_eq!(row(&p.table)[3], "non-normal", "{name}");
        assert!(p.drugs.contains("amikacin"), "{name}: {}", p.drugs);
        for page in [&p.drugs, &p.text, &p.html, &p.live] {
            assert!(!page.contains("Result unclear"), "{name}: {page}");
        }
    }
}

#[test]
fn an_allele_that_did_not_pass_itself_stays_no_result() {
    for (name, status, af) in [
        ("filtered", "weak_evidence", "0.60"),
        ("low", "SITE", "0.03"),
    ] {
        let p = run(name, "G", status, af);
        assert_eq!(p.outside, "", "{name}");
        assert_eq!(row(&p.table)[3], "not called", "{name}");
        assert!(!p.text.contains("Result unclear"), "{name}");
    }
}
