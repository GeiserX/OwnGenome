//! A sample that starts from a VCF alone, with no sex given: `og qc
//! infer-sex` (SEX_INFER) writes `qc/<id>_sex.tsv` from the VCF, `og summary
//! collect` carries it into `run.sex_inference`, and both reports say where
//! the sex came from: inferred with its evidence, unknown with the reason,
//! or a declared sex the genome contradicts, as a warning.
//!
//! Synthetic VCFs only: invented positions and genotypes, no real sample.

use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps, loads};
use std::fs;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// A VCF line on `chrom` at `pos` with genotype `gt`.
fn rec(chrom: &str, pos: i64, gt: &str) -> String {
    format!("{chrom}\t{pos}\t.\tA\tG\t30\tPASS\t.\tGT\t{gt}\n")
}

/// One X and a Y: homozygous chrX calls, calls on chrY's single-copy part.
fn xy() -> String {
    let mut v = String::new();
    for i in 0..200 {
        v.push_str(&rec("chrX", 10_000_000 + i * 1000, "1/1"));
    }
    for i in 0..60 {
        v.push_str(&rec("chrY", 12_000_000 + i * 1000, "1"));
    }
    v
}

/// chrX between one X and two (het over hom-ALT 0.3).
fn ambiguous() -> String {
    let mut v = String::new();
    for i in 0..60 {
        v.push_str(&rec("chrX", 10_000_000 + i * 1000, "0/1"));
    }
    for i in 0..200 {
        v.push_str(&rec("chrX", 20_000_000 + i * 1000, "1/1"));
    }
    v
}

/// Runs SEX_INFER's command on `records`, collects the sample, checks the
/// summary against the schema, and renders both reports.
fn run(tag: &str, records: &str, declared: &str) -> (Value, [String; 2]) {
    let d = std::env::temp_dir().join(format!("og-vcf-sex-{}-{tag}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    let dir = Dir(d);
    let s = dir.0.join("S");
    fs::create_dir_all(s.join("vcf")).unwrap();
    fs::create_dir_all(s.join("qc")).unwrap();
    let vcf = s.join("vcf/S.vcf");
    fs::write(
        &vcf,
        format!("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{records}"),
    )
    .unwrap();
    infer_and_render(&dir, &["--vcf", vcf.to_str().unwrap()], declared)
}

/// Runs og qc infer-sex with `source` (`--vcf F` or `--indexcov F`) into
/// `S/qc/S_sex.tsv`, collects the sample, checks the summary against the
/// schema, and renders both reports.
fn infer_and_render(dir: &Dir, source: &[&str], declared: &str) -> (Value, [String; 2]) {
    let s = dir.0.join("S");
    fs::create_dir_all(s.join("qc")).unwrap();
    let out = s.join("qc/S_sex.tsv");
    let mut args: Vec<String> = source.iter().map(|a| (*a).to_owned()).collect();
    args.extend(["--declared-sex", declared, "--out", out.to_str().unwrap()].map(str::to_owned));
    assert_eq!(og_qc::sex_infer::cli(&args), 0);
    let summary = post::collect(&Input {
        sample: "S".into(),
        sample_dir: s.to_str().unwrap().into(),
        // What main.nf hands the report: the sex the run used.
        declared_sex: og_qc::sex_loss::read_table(out.to_str().unwrap())
            .unwrap()
            .into_iter()
            .find(|(k, _)| k == "sex")
            .map(|(_, v)| v)
            .filter(|v| !v.is_empty()),
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let json = dumps(&summary, &Dump::default()).unwrap();
    let schema =
        loads(&fs::read_to_string(format!("{REPO}/tests/schema/summary.schema.json")).unwrap())
            .unwrap();
    let errors = og_dev::schema::validate(&schema, &loads(&json).unwrap()).unwrap();
    assert!(errors.is_empty(), "{errors:?}");
    let parsed = og_render::model::Summary::parse(&json).unwrap();
    let reports = [
        og_render::text::report(&parsed).unwrap(),
        og_render::html::report(&parsed).unwrap(),
    ];
    (summary, reports)
}

fn inference<'a>(v: &'a Value, key: &str) -> &'a str {
    let Value::Object(m) = v else { panic!() };
    let Some(Value::Object(run)) = m.get("run") else {
        panic!("no run")
    };
    let Some(Value::Object(t)) = run.get("sex_inference") else {
        panic!("no sex_inference in {run:?}")
    };
    match t.get(key) {
        Some(Value::Str(s)) => s,
        other => panic!("{key}: {other:?}"),
    }
}

#[test]
fn an_inferred_sex_is_said_with_its_evidence() {
    let (v, [txt, page]) = run("inferred", &xy(), "");
    assert_eq!(inference(&v, "sex"), "male");
    assert_eq!(inference(&v, "sex_from"), "inferred");
    assert!(txt.contains("  Sex from the VCF: male\n"), "{txt}");
    // The inferred sex is not shown as declared.
    assert!(txt.contains("  Declared sex: not declared\n"), "{txt}");
    assert!(
        txt.contains("    male, inferred from the genome because none was given (chrX: 0 heterozygous and 200 homozygous-ALT calls"),
        "{txt}"
    );
    assert!(page.contains(r#"class="badge badge-gray">male<"#), "{page}");
    assert!(
        page.contains("male, inferred from the genome because none was given"),
        "{page}"
    );
}

#[test]
fn an_unknown_sex_says_why_and_what_runs_without_it() {
    let (v, [txt, page]) = run("unknown", &ambiguous(), "");
    assert_eq!(inference(&v, "sex"), "");
    assert_eq!(inference(&v, "sex_from"), "unknown");
    for report in [&txt, &page] {
        assert!(
            report.contains("sex unknown: not given and not inferable from the data (chrX reads as neither one X nor two"),
            "{report}"
        );
        assert!(report.contains("PRS scores chr1-22 only"), "{report}");
    }
    assert!(
        page.contains(r#"class="badge badge-yellow">unknown<"#),
        "{page}"
    );
}

#[test]
fn a_declared_sex_the_genome_contradicts_is_kept_with_a_warning() {
    let (v, [txt, page]) = run("mismatch", &xy(), "female");
    assert_eq!(inference(&v, "sex"), "female");
    assert_eq!(inference(&v, "sex_check"), "mismatch");
    assert!(
        txt.contains("  Sex from the VCF: male  ** DOES NOT MATCH the declared sex **\n"),
        "{txt}"
    );
    assert!(
        txt.contains("declared female, but the genome reads as male"),
        "{txt}"
    );
    assert!(txt.contains("  Declared sex: female"), "{txt}");
    assert!(page.contains(r#"class="badge badge-red">male<"#), "{page}");
}

#[test]
fn a_run_without_the_table_keeps_its_shape() {
    // No qc/S_sex.tsv (a BAM row): no sex_inference key, no line.
    let d = std::env::temp_dir().join(format!("og-vcf-sex-{}-none", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    let dir = Dir(d);
    fs::create_dir_all(dir.0.join("S")).unwrap();
    let v = post::collect(&Input {
        sample: "S".into(),
        sample_dir: dir.0.join("S").to_str().unwrap().into(),
        declared_sex: Some("male".into()),
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap();
    let Value::Object(m) = &v else { panic!() };
    let Some(Value::Object(run)) = m.get("run") else {
        panic!()
    };
    assert!(!run.contains_key("sex_inference"), "{run:?}");
}

#[test]
fn a_bam_sex_from_indexcov_is_said_with_its_source() {
    // A FASTQ or BAM row with no sex: SEX_FROM_COVERAGE on goleft's .ped.
    let d = std::env::temp_dir().join(format!("og-vcf-sex-{}-bam", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    let dir = Dir(d);
    fs::create_dir_all(dir.0.join("S")).unwrap();
    let tsv = dir.0.join("indexcov-indexcov.ped");
    fs::write(
        &tsv,
        "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.hi\tbins.in\tslope\tp.out\n\
         unknown\tS\t-9\t-9\t1\t-9\t1.02\t0.97\t9000\t4000\t1500\t160000\t0.950\t0.06\n",
    )
    .unwrap();
    // somalier, on the reads, checked the sex the run inferred and agrees.
    fs::create_dir_all(dir.0.join("S/qc")).unwrap();
    fs::write(
        dir.0.join("S/qc/S_sample_qc.tsv"),
        "key\tvalue\nsample\tS\ninferred_sex\tmale\nsex_check\tok\nsex_check_reason\tsomalier agrees\n\
         freemix\t0.0010\nfreemix_warn_above\t0.03\ncontamination\tok\nsame_person_as\t\n",
    )
    .unwrap();
    let (v, [txt, page]) = infer_and_render(&dir, &["--indexcov", tsv.to_str().unwrap()], "");
    assert_eq!(inference(&v, "sex"), "male");
    assert_eq!(inference(&v, "sex_evidence"), "bam_index");
    assert!(txt.contains("  Sex from the BAM index: male\n"), "{txt}");
    assert!(txt.contains("  Declared sex: not declared\n"), "{txt}");
    assert!(txt.contains("CNchrX 1.02, CNchrY 0.97"), "{txt}");
    assert!(page.contains("Sex from the BAM index"), "{page}");
    // Nothing was declared, so somalier's agreement is with the inferred sex.
    assert!(
        txt.contains(
            "  Sex from the reads (somalier): male (agrees with the sex the run inferred)\n"
        ),
        "{txt}"
    );
    assert!(!txt.contains("declared and measured sex agree"), "{txt}");
}
