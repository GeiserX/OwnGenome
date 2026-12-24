//! `og pgx cpic-report --marker-vcf` (#2215): an exome does not run PyPGx,
//! so its summary cannot hold a CYP2C19 result. The rs4244285 genotype of
//! the VCF does that instead, and the report says what was not checked.

use std::fs;
use std::io::Write;
use std::path::PathBuf;

const REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";
const UNEXPLAINED: &str = "leaves CYP2C19 rs4244285-A evidence unexplained";
const SECTION: &str = "CYP2C19 Marker Check Without pypgx:";

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = std::env::temp_dir().join(format!("og-pgx-wes-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    /// A bgzipped VCF with `records` (the columns from FILTER on) at rs4244285.
    fn vcf(&self, records: &[&str]) -> String {
        let mut text = "##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr10\t94000000\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n"
            .to_owned();
        for r in records {
            text += &format!("chr10\t94781859\t.\tG\tA\t50\t{r}\n");
        }
        let path = self.path("S.vcf.gz");
        let mut w = og_io::bgzf::Writer::new(
            fs::File::create(&path).unwrap(),
            std::num::NonZero::new(1).unwrap(),
        )
        .unwrap();
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
        // og asks for an index beside a VCF and never reads it: it builds its own.
        fs::write(format!("{path}.tbi"), "").unwrap();
        path
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// PharmCAT calls CYP2C19 `diplotype`; it read rs4244285 as `marker`.
fn report(diplotype: &str, phenotype: &str, marker: Option<&str>) -> String {
    let (a, b) = diplotype.split_once("/").unwrap();
    let call = marker.map_or("null".to_owned(), |m| format!("\"{m}\""));
    format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CYP2C19": {{"sourceDiplotypes": [{{"allele1": {{"name": "{a}"}}, "allele2": {{"name": "{b}"}}, "label": "{diplotype}", "phenotypes": ["{phenotype}"]}}], "relatedDrugs": [{{"name": "clopidogrel"}}], "variants": [{{"dbSnpId": "rs4244285", "call": {call}, "alleles": ["*2"]}}]}}}}}}"#
    )
}

/// The exit code, the recommendations and the CYP2C19 row.
fn run(s: &Scratch, report: &str, extra: &[&str]) -> (u8, String, Vec<String>) {
    fs::write(s.path("report.json"), report).unwrap();
    let (rep, out) = (s.path("report.json"), s.path("out"));
    let mut args: Vec<String> = [
        "cpic-report",
        "--sample",
        "S",
        "--report",
        &rep,
        "--outdir",
        &out,
        "--date",
        "2026-01-01",
    ]
    .map(str::to_owned)
    .to_vec();
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let rc = og_pgx::main(&args);
    let read = |n: &str| fs::read_to_string(s.0.join(n)).unwrap_or_default();
    let row = read("out/S_phenotypes.tsv")
        .lines()
        .find(|l| l.starts_with("CYP2C19\t"))
        .map(|l| l.split("\t").map(str::to_owned).collect())
        .unwrap_or_default();
    (rc, read("out/S_cpic_recommendations.txt"), row)
}

/// Red first: PharmCAT calls *1/*1 and read the marker as G/G, but the VCF
/// holds an rs4244285-A copy. Without the marker the normal result
/// stands; with it the result is held, as a PyPGx summary would hold it.
#[test]
fn an_exome_marker_holds_a_result_pharmcat_alone_would_give() {
    let s = Scratch::new("held");
    let vcf = s.vcf(&["PASS\t.\tGT:GQ:DP\t0/1:50:30"]);
    let rep = report("*1/*1", "Normal Metabolizer", Some("G/G"));
    let (rc, _, row) = run(&s, &rep, &[]);
    assert_eq!((rc, row[1].as_str()), (0, "*1/*1"), "control: {row:?}");
    let (rc, text, row) = run(&s, &rep, &["--marker-vcf", &vcf]);
    assert_eq!(rc, 0);
    assert_eq!(row[1..3], ["Indeterminate", REVIEW], "{text}");
    assert!(text.contains(UNEXPLAINED), "{text}");
    assert!(
        text.contains(
            "The VCF has 1 rs4244285-A copy (the *2 variant). CYP2C19 is held for review"
        ),
        "{text}"
    );
}

#[test]
fn a_marker_that_agrees_keeps_the_result() {
    for (name, diplotype, phenotype, call, gt, copies) in [
        (
            "het",
            "*1/*2",
            "Intermediate Metabolizer",
            "G/A",
            "0/1",
            "1 rs4244285-A copy",
        ),
        (
            "hom",
            "*2/*2",
            "Poor Metabolizer",
            "A/A",
            "1/1",
            "2 rs4244285-A copies",
        ),
        (
            "ref",
            "*1/*1",
            "Normal Metabolizer",
            "G/G",
            "0/0",
            "0 rs4244285-A copies",
        ),
    ] {
        let s = Scratch::new(name);
        let vcf = s.vcf(&[&format!("PASS\t.\tGT:GQ:DP\t{gt}:50:30")]);
        let rep = report(diplotype, phenotype, Some(call));
        let (rc, text, row) = run(&s, &rep, &["--marker-vcf", &vcf]);
        assert_eq!(rc, 0);
        assert_eq!(row[1..3], [diplotype, phenotype], "{name}: {text}");
        assert!(!text.contains(UNEXPLAINED), "{name}: {text}");
        assert!(text.contains(copies), "{name}: {text}");
        assert!(
            text.contains("CYP2C19 result agrees with it."),
            "{name}: {text}"
        );
    }
}

/// A genotype that leaves an A copy possible holds the result: partial, of
/// low quality, failed by its filter, or two records that disagree.
#[test]
fn an_unresolved_marker_holds_the_result() {
    for (name, records) in [
        ("partial", &["PASS\t.\tGT:GQ:DP\t./1:50:30"][..]),
        ("low-gq", &["PASS\t.\tGT:GQ:DP\t0/1:9:30"][..]),
        ("filtered", &["LowQual\t.\tGT:GQ:DP\t0/1:50:30"][..]),
        (
            "conflict",
            &[
                "PASS\t.\tGT:GQ:DP\t0/1:50:30",
                "PASS\t.\tGT:GQ:DP\t1/1:50:30",
            ][..],
        ),
    ] {
        let s = Scratch::new(name);
        let vcf = s.vcf(records);
        let rep = report("*1/*1", "Normal Metabolizer", None);
        let (rc, text, row) = run(&s, &rep, &["--marker-vcf", &vcf]);
        assert_eq!(rc, 0);
        assert_eq!(row[2], REVIEW, "{name}: {text}");
        assert!(
            text.contains("is incomplete, conflicting or of low quality. CYP2C19 is held"),
            "{name}: {text}"
        );
    }
}

/// No usable genotype, or no readable VCF: PharmCAT stands alone, and the
/// report says so instead of looking checked.
#[test]
fn a_check_that_was_not_done_is_said() {
    let s = Scratch::new("not-done");
    let rep = report("*1/*17", "Rapid Metabolizer", Some("G/G"));
    let absent = s.vcf(&[]);
    let (rc, text, row) = run(&s, &rep, &["--marker-vcf", &absent]);
    assert_eq!((rc, row[1].as_str()), (0, "*1/*17"));
    assert!(
        text.contains("NOT DONE: the VCF has no usable genotype at rs4244285"),
        "{text}"
    );
    let missing = s.path("none.vcf.gz");
    let (rc, text, row) = run(&s, &rep, &["--marker-vcf", &missing]);
    assert_eq!((rc, row[1].as_str()), (0, "*1/*17"));
    assert!(
        text.contains("NOT DONE: could not read the VCF ("),
        "{text}"
    );
    for t in [
        SECTION,
        "pypgx (step 32) did not run",
        "was compared with a second caller.",
    ] {
        assert!(text.contains(t), "{t}: {text}");
    }
    // Control: a run that did not ask for the check has no such section.
    let (_, text, _) = run(&s, &rep, &[]);
    assert!(
        !text.contains(SECTION) && !text.contains("NOT DONE"),
        "{text}"
    );
}

#[test]
fn the_marker_goes_without_a_pypgx_summary() {
    let s = Scratch::new("both");
    let rep = report("*1/*1", "Normal Metabolizer", None);
    let (rc, _, row) = run(&s, &rep, &["--marker-vcf", "a.vcf.gz", "--pypgx", "b.tsv"]);
    assert_eq!((rc, row.len()), (2, 0));
}
