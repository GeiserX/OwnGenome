//! `og pgx cpic-report --held`: a PharmCAT position step 07 left out of
//! PharmCAT's input because the VCF and the gVCF disagree there (`og pgx
//! refblock-fill --held`) reads as not read, as before, and the CPIC report
//! now says why beside it: in the phenotype's `[incomplete: ...]` mark,
//! which the summary and the text, HTML and live reports show, and in the
//! section of positions not read. Synthetic records only.

use std::fs;
use std::path::PathBuf;

/// The held file `og pgx refblock-fill --held` writes for TPMT *3B (its
/// test holds it to this fixture).
const HELD: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../../tests/fixtures/pgx/refblock_held_tpmt.tsv"
);

/// PharmCAT's report: TPMT *1/*1 with *3B's position (rs1800460) not read.
const REPORT: &str = r#"{
 "pharmcatVersion": "3.4.0",
 "genes": {
  "TPMT": {
   "geneSymbol": "TPMT",
   "chr": "chr6",
   "callSource": "MATCHER",
   "sourceDiplotypes": [
    {"allele1": {"name": "*1"}, "allele2": {"name": "*1"}, "label": "*1/*1",
     "phenotypes": ["Normal Metabolizer"]}
   ],
   "relatedDrugs": [{"name": "azathioprine"}],
   "variants": [
    {"gene": "TPMT", "chromosome": "chr6", "position": 18130687, "dbSnpId": "rs1142345", "call": "T/T", "alleles": ["*3C"], "phased": false, "referenceAllele": "T", "hasUndocumentedVariations": false, "warnings": []},
    {"gene": "TPMT", "chromosome": "chr6", "position": 18138997, "dbSnpId": "rs1800460", "call": null, "alleles": ["*3B"], "phased": false, "referenceAllele": "C", "hasUndocumentedVariations": false, "warnings": []}
   ]
  }
 }
}"#;

/// The recommendations text and the phenotypes table, with `--held` when
/// `held` is given.
fn run(name: &str, held: Option<&str>) -> (u8, String, String) {
    let d = std::env::temp_dir().join(format!("og-pgx-held-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    let rep = d.join("report.json");
    fs::write(&rep, REPORT).unwrap();
    let out: PathBuf = d.join("out");
    let mut args: Vec<String> = [
        "cpic-report",
        "--sample",
        "S",
        "--report",
        &rep.to_string_lossy(),
        "--outdir",
        &out.to_string_lossy(),
        "--date",
        "2026-01-01",
    ]
    .map(str::to_owned)
    .to_vec();
    if let Some(h) = held {
        args.extend(["--held".to_owned(), h.to_owned()]);
    }
    let rc = og_pgx::main(&args);
    let read = |f: &str| fs::read_to_string(out.join(f)).unwrap_or_default();
    let got = (
        rc,
        read("S_cpic_recommendations.txt"),
        read("S_phenotypes.tsv"),
    );
    let _ = fs::remove_dir_all(&d);
    got
}

/// TPMT's row of the phenotypes table for that report and held file, which
/// the summary and the text, HTML and live reports are tested on.
const ROW: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../../tests/fixtures/pgx/held_phenotype_tpmt.tsv"
);

#[test]
fn a_held_position_says_why_it_was_not_read() {
    let (rc, text, table) = run("held", Some(HELD));
    assert_eq!(rc, 0, "{text}");
    let row = fs::read_to_string(ROW).unwrap();
    assert_eq!(
        table.lines().find(|l| l.starts_with("TPMT\t")),
        Some(row.trim_end()),
        "the row the readers are tested on"
    );
    let mark = "Normal Metabolizer [incomplete: positions not read: rs1800460 (the VCF and the gVCF disagree)]";
    assert!(
        table
            .lines()
            .any(|l| l.starts_with("TPMT\t") && l.contains(mark)),
        "the phenotype names the reason: {table}"
    );
    assert!(text.contains(mark), "the report text does too: {text}");
    assert!(
        table
            .lines()
            .any(|l| l.starts_with("TPMT\t") && l.ends_with("\tincomplete")),
        "still incomplete, no drug guidance: {table}"
    );
    // Without the held file the position is not read, with no reason.
    let (rc, text, table) = run("plain", None);
    assert_eq!(rc, 0);
    assert!(
        table.contains("Normal Metabolizer [incomplete: positions not read: rs1800460]")
            && !text.contains("disagree"),
        "{table}"
    );
    // A held file that names no position of the report changes nothing.
    let d = std::env::temp_dir().join(format!("og-pgx-held-other-{}", std::process::id()));
    fs::create_dir_all(&d).unwrap();
    let other = d.join("held.tsv");
    fs::write(
        &other,
        "#chrom\tpos\tgene\treason\nchr6\t1\tTPMT\tthe VCF and the gVCF disagree\n",
    )
    .unwrap();
    let (_, _, t2) = run("other", Some(&other.to_string_lossy()));
    let _ = fs::remove_dir_all(&d);
    assert_eq!(t2, table, "another position: the table as without --held");
}
