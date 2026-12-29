use super::model::{RUN_ALL_STEPS, RunStatus, State, is_stale};
use super::sections::{Variants, VcfSource, karyotype};
use super::*;
use crate::testutil::{Dir, run};
use pycompat::json::{Value, loads};

const CATALOG: &str = "# a comment line\ngene\thgnc_id\tchrom\tstart\tend\treasons\towner\n\
A1\tHGNC:1\tchr1\t0\t100\tsegdup\t.\n\
B2\tHGNC:2\tchr1\t200\t300\tCMRG,segdup\tparascopy\n\
C3\tHGNC:3\tchrY\t0\t10\tsegdup\t.\n\
D4\tHGNC:4\tchr2_alt\t.\t.\tALT-only\t.\n";

fn assets(d: &Dir) -> String {
    d.put("assets/callability_genes.tsv", CATALOG);
    d.path("assets")
}

fn summary(d: &Dir, sample_dir: &str) -> Value {
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path(sample_dir),
        declared_sex: None,
        assets: d.path("assets"),
        group: super::Group::A,
        tables: String::new(),
    };
    collect(&input).unwrap().to_json()
}

fn section<'a>(v: &'a Value, key: &str) -> &'a Value {
    let Value::Object(m) = v else { panic!() };
    let Value::Object(s) = &m["sections"] else {
        panic!()
    };
    &s[key]
}

fn get<'a>(v: &'a Value, path: &str) -> &'a Value {
    path.split('.').fold(v, |v, k| match v {
        Value::Object(m) => m.get(k).unwrap_or_else(|| panic!("no {k} in {path}")),
        _ => panic!("{path}"),
    })
}

fn s(x: &str) -> Value {
    Value::Str(x.into())
}

fn set_mtime(path: &str, secs: i64) {
    let f = std::fs::File::options().write(true).open(path).unwrap();
    f.set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(secs as u64))
        .unwrap();
}

#[test]
fn every_section_is_missing_in_an_empty_folder() {
    let d = Dir::new("collect-empty");
    std::fs::create_dir_all(d.path("S")).unwrap();
    let v = summary(&d, "S");
    let Value::Object(m) = &v else { panic!() };
    let keys: Vec<&str> = m.keys().map(String::as_str).collect();
    assert_eq!(
        keys,
        [
            "schema_version",
            "sample",
            "generated_utc",
            "run",
            "databases",
            "manifest",
            "sections"
        ]
    );
    assert_eq!(get(&v, "run.status_file"), &Value::Bool(false));
    assert_eq!(get(&v, "manifest"), &Value::Array(vec![]));
    for spec in GROUP_A {
        let sec = section(&v, spec.key);
        assert_eq!(get(sec, "state"), &s("missing"), "{}", spec.key);
        assert_eq!(get(sec, "data"), &Value::Object(Default::default()));
    }
}

#[test]
fn a_file_older_than_the_run_is_stale_unless_its_step_was_ok() {
    let d = Dir::new("collect-stale");
    let started = 1_577_836_800; // 2020-01-01 00:00 UTC
    d.put(
        "S/logs/run_status.tsv",
        format!("meta\tstarted_epoch\t{started}\nstep\t16b\tskipped\nstep\t33\tok\n"),
    );
    let old = d.put("S/qc/S_sample_qc.tsv", "key\tvalue\ninferred_sex\tmale\n");
    set_mtime(&old, started - 3600);
    let cov = d.put(
        "S/mosdepth/S.mosdepth.summary.txt",
        "chrom\tlength\tbases\tmean\ntotal\t1\t1\t31.25\n",
    );
    set_mtime(&cov, started - 60);
    let vcf = d.put_gz("S/vcf/S.vcf.gz", "#h\n");
    set_mtime(&vcf, started - 60);
    let v = summary(&d, "S");
    let c = section(&v, "coverage");
    assert_eq!(get(c, "state"), &s("stale"));
    assert_eq!(
        get(c, "note"),
        &s(
            "from an earlier run (2019-12-31 23:59 UTC); step 16b was skipped in the run of 2020-01-01 00:00 UTC"
        )
    );
    // The data of a stale section is kept.
    assert_eq!(get(c, "data.mean_depth"), &Value::Float(31.25));
    // Step 33 was ok in the run: its older table is current.
    assert_eq!(get(section(&v, "sample_qc"), "state"), &s("ok"));
    // The run started from this VCF, so it wrote no row for step 03: never
    // stale.
    assert_eq!(get(section(&v, "variants"), "state"), &s("ok"));
}

/// A run that aligns or calls itself writes a row for steps 02 and 03, and the
/// sections then follow it: a failed calling is not "has not run", and a VCF
/// from before it is not this run's.
#[test]
fn a_run_that_made_the_calls_itself_says_when_that_failed() {
    let d = Dir::new("collect-own-calls");
    let started = 1_577_836_800;
    let state = |row: &str| {
        d.put(
            "S/logs/run_status.tsv",
            format!("meta\tstarted_epoch\t{started}\n{row}"),
        );
        let v = summary(&d, "S");
        let Value::Str(state) = get(section(&v, "variants"), "state") else {
            panic!("{v:?}")
        };
        state.clone()
    };
    assert_eq!(state(""), "missing");
    assert_eq!(state("step\t03\tfailed\n"), "failed");
    let vcf = d.put_gz("S/vcf/S.vcf.gz", "#h\n");
    set_mtime(&vcf, started - 60);
    assert_eq!(state("step\t02\tfailed\nstep\t03\tnot finished\n"), "stale");
    assert_eq!(state("step\t03\tfailed\n"), "stale");
    assert_eq!(state("step\t03\tok\n"), "ok");
    assert_eq!(state("step\t02\tfailed\n"), "ok");
    // Skipped: the VCF was reused on purpose.
    assert_eq!(state("step\t03\tskipped\n"), "ok");
}

#[test]
fn a_file_written_in_the_second_the_run_started_is_current() {
    // The planted fault `summary-stale-off-by-one` (`<=` for `<`) turns
    // this red.
    let started = 1_577_836_800.0;
    assert!(!is_stale(started, started));
    assert!(is_stale(started - 0.5, started));
    let d = Dir::new("collect-same-second");
    d.put(
        "S/logs/run_status.tsv",
        "meta\tstarted_epoch\t1577836800\nstep\t16b\tskipped\n",
    );
    let cov = d.put(
        "S/coverage/S.mosdepth.summary.txt",
        "chrom\tmean\ntotal\t30\n",
    );
    set_mtime(&cov, 1_577_836_800);
    let v = summary(&d, "S");
    assert_eq!(get(section(&v, "coverage"), "state"), &s("ok"));
    assert_eq!(
        get(section(&v, "coverage"), "source"),
        &s("coverage/S.mosdepth.summary.txt")
    );
    assert_eq!(
        get(section(&v, "coverage"), "file_date"),
        &s("2020-01-01 00:00 UTC")
    );
}

#[test]
fn a_missing_file_of_a_failed_step_is_failed() {
    let d = Dir::new("collect-failed");
    d.put(
        "S/logs/run_status.tsv",
        "step\t33\tfailed (exit 1)\nmeta\tstarted_utc\tsome day\n",
    );
    let v = summary(&d, "S");
    let q = section(&v, "sample_qc");
    assert_eq!(get(q, "state"), &s("failed"));
    assert_eq!(
        get(q, "note"),
        &s("step 33 failed in the run of some day; its log is in logs/")
    );
    assert_eq!(get(&v, "run.started_utc"), &s("some day"));
    assert_eq!(get(section(&v, "coverage"), "state"), &s("missing"));
}

#[test]
fn an_empty_start_time_is_an_unknown_date() {
    let d = Dir::new("collect-failed-empty-date");
    d.put(
        "S/logs/run_status.tsv",
        "meta\tstarted_utc\t\nstep\t33\tfailed (exit 1)\n",
    );
    let v = summary(&d, "S");
    assert_eq!(
        get(section(&v, "sample_qc"), "note"),
        &s("step 33 failed in the run of unknown date; its log is in logs/")
    );
}

#[test]
fn the_run_status_rows() {
    let st = RunStatus::parse(
        "# comment\nmeta\tstarted_epoch\t100\nmeta\tstarted_epoch\tsoon\nmeta\tdeclared_sex\tfemale\nstep\t16\tok\nstep\t33\n",
    );
    assert_eq!(st.started_epoch, Some(100.0));
    assert_eq!(st.started_utc.as_deref(), Some("1970-01-01 00:01 UTC"));
    assert_eq!(st.declared_sex.as_deref(), Some("female"));
    assert_eq!(st.steps.get("16").map(String::as_str), Some("ok"));
    assert!(!st.steps.contains_key("33"));
    // A start time that is no date is no start time.
    assert_eq!(
        RunStatus::parse("meta\tstarted_epoch\tnan\n").started_epoch,
        None
    );
}

#[test]
fn the_declared_sex_comes_from_the_first_place_that_names_one() {
    let d = Dir::new("collect-declared");
    d.put(
        "S/run_manifest.tsv",
        "run\tdeclared_sex\tmale\ndata\tclinvar_file_date\t2026-01-01\tx\n",
    );
    d.put(
        "S/qc/S_sample_qc.tsv",
        "key\tvalue\ninferred_sex\tmale\ndeclared_sex\tfemale\n",
    );
    let v = summary(&d, "S");
    assert_eq!(get(&v, "run.declared_sex"), &s("male"));
    assert_eq!(get(&v, "databases.clinvar_release"), &s("2026-01-01\tx"));
    std::fs::remove_file(d.path("S/run_manifest.tsv")).unwrap();
    let v = summary(&d, "S");
    assert_eq!(get(&v, "run.declared_sex"), &s("female"));
}

/// The ClinVar date is the one step 06 stamped in the hits VCF from the file
/// it matched against, not the installed file's date in the manifest. A
/// hits VCF without the stamp gives no date (unknown); with no hits VCF the
/// manifest's date stands.
#[test]
fn the_clinvar_date_comes_from_the_file_behind_the_hits() {
    let d = Dir::new("collect-clinvar-date");
    d.put(
        "S/run_manifest.tsv",
        "data\tclinvar_file_date\t2026-11-30 (clinvar/clinvar.vcf.gz)\n",
    );
    let hits = "##fileformat=VCFv4.2\n##fileDate=20260101\n##PGP_CLINVAR_HIT_COUNT=0\n\
                ##PGP_CLINVAR_FILEDATE=2026-06-01\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    d.put("S/clinvar/S_clinvar_hits.vcf", hits);
    let v = summary(&d, "S");
    assert_eq!(get(&v, "databases.clinvar_release"), &s("2026-06-01"));
    // An older hits VCF: the sample's own ##fileDate is not ClinVar's.
    d.put(
        "S/clinvar/S_clinvar_hits.vcf",
        hits.replace("##PGP_CLINVAR_FILEDATE=2026-06-01\n", ""),
    );
    let v = summary(&d, "S");
    assert_eq!(get(&v, "databases.clinvar_release"), &Value::Null);
    std::fs::remove_file(d.path("S/clinvar/S_clinvar_hits.vcf")).unwrap();
    let v = summary(&d, "S");
    assert_eq!(
        get(&v, "databases.clinvar_release"),
        &s("2026-11-30 (clinvar/clinvar.vcf.gz)")
    );
}

#[test]
fn callability_against_the_catalog() {
    let d = Dir::new("collect-callability");
    assets(&d);
    d.put_gz(
        "S/mosdepth/S_callability.bed.gz",
        "#chrom\tstart\tend\tregion\t10X\nchr1\t0\t100\tA1\t95\nchr1\t200\t300\tB2\t50\n\n",
    );
    let v = summary(&d, "S");
    let c = section(&v, "callability");
    assert_eq!(get(c, "state"), &s("ok"), "{c:?}");
    assert_eq!(get(c, "data.min_depth"), &Value::Int(10));
    assert_eq!(get(c, "data.catalog_genes"), &Value::Int(4));
    assert_eq!(get(c, "data.read"), &Value::Int(1));
    let want = loads(
        r#"{"not_read": [{"gene": "C3", "hgnc_id": "HGNC:3", "reasons": ["segdup"], "share": null, "status": "not on this reference"},
                         {"gene": "D4", "hgnc_id": "HGNC:4", "reasons": ["ALT-only"], "share": null, "status": "not on this reference"}],
            "not_read_owned": [{"gene": "B2", "owner": "parascopy", "owner_step": "35", "owner_status": "not run", "reasons": ["CMRG", "segdup"], "share": 0.5, "status": "not read"}],
            "not_on_reference": ["C3", "D4"]}"#,
    )
    .unwrap();
    for k in ["not_read", "not_read_owned", "not_on_reference"] {
        assert_eq!(get(c, &format!("data.{k}")), get(&want, k), "{k}");
    }
}

/// A gene in a duplication GRCh38 collapses into one copy passes the depth
/// test on the reads of every copy: it still counts as read, and is named
/// apart so the report can say depth cannot show it was read reliably. An
/// owned one is its caller's, and one not read is listed as not read.
#[test]
fn a_read_gene_in_a_collapsed_duplication_is_named() {
    let d = Dir::new("collect-callability-collapsed");
    d.put(
        "assets/callability_genes.tsv",
        "gene\thgnc_id\tchrom\tstart\tend\treasons\towner\n\
         A1\tHGNC:1\tchr1\t0\t100\tsegdup\t.\n\
         E5\tHGNC:5\tchr1\t200\t300\tcollapsed\t.\n\
         F6\tHGNC:6\tchr1\t400\t500\tCMRG,collapsed\tparascopy\n\
         G7\tHGNC:7\tchr1\t600\t700\tcollapsed\t.\n",
    );
    d.put_gz(
        "S/mosdepth/S_callability.bed.gz",
        "#chrom\tstart\tend\tregion\t10X\nchr1\t0\t100\tA1\t100\n\
         chr1\t200\t300\tE5\t100\nchr1\t400\t500\tF6\t100\nchr1\t600\t700\tG7\t20\n",
    );
    let v = summary(&d, "S");
    let c = section(&v, "callability");
    assert_eq!(get(c, "data.read"), &Value::Int(3), "{c:?}");
    assert_eq!(get(c, "data.read_collapsed"), &loads(r#"["E5"]"#).unwrap());
}

/// An exome's reads sit in the exons: a gene whose body is 5% at 10x but
/// whose coding exons are all read is read, judged on those exons; a gene
/// with no coding exon in the exon table is not assessed. A genome keeps
/// the body rule.
#[test]
fn an_exome_is_judged_on_coding_exons() {
    let d = Dir::new("collect-callability-exome");
    assets(&d);
    d.put_gz(
        "S/mosdepth/S_callability.bed.gz",
        "#chrom\tstart\tend\tregion\t10X\nchr1\t0\t100\tA1\t5\nchr1\t200\t300\tB2\t95\n",
    );
    d.put_gz(
        "S/mosdepth/S_callability_exons.bed.gz",
        "#chrom\tstart\tend\tregion\t10X\nchr1\t10\t20\tA1:exon1\t10\nchr1\t40\t50\tA1:exon2\t10\n",
    );
    let v = summary(&d, "S");
    let c = section(&v, "callability");
    assert_eq!(
        get(c, "data.read"),
        &Value::Int(1),
        "a genome: B2 read on its body"
    );
    assert_eq!(
        get(c, "data.not_read"),
        &loads(
            r#"[{"gene": "A1", "hgnc_id": "HGNC:1", "reasons": ["segdup"], "share": 0.05, "status": "not read"},
                {"gene": "C3", "hgnc_id": "HGNC:3", "reasons": ["segdup"], "share": null, "status": "not on this reference"},
                {"gene": "D4", "hgnc_id": "HGNC:4", "reasons": ["ALT-only"], "share": null, "status": "not on this reference"}]"#
        )
        .unwrap()
    );
    d.put("S/run_manifest.tsv", "run\tmodel_type\tWES\n");
    let v = summary(&d, "S");
    let c = section(&v, "callability");
    assert_eq!(get(c, "data.on_exons"), &Value::Bool(true), "{c:?}");
    assert_eq!(
        get(c, "data.read"),
        &Value::Int(1),
        "an exome: A1 read on its exons"
    );
    assert_eq!(
        get(c, "data.not_read_owned"),
        &loads(
            r#"[{"gene": "B2", "owner": "parascopy", "owner_step": "35", "owner_status": "not run", "reasons": ["CMRG", "segdup"], "share": null, "status": "not assessed on an exome"}]"#
        )
        .unwrap()
    );
    let Value::Array(nr) = get(c, "data.not_read") else {
        panic!()
    };
    assert!(
        nr.iter().all(|g| get(g, "gene") != &s("A1")),
        "A1 is not listed as not read: {nr:?}"
    );
}

#[test]
fn callability_errors_name_the_file() {
    let d = Dir::new("collect-callability-bad");
    assets(&d);
    let cases = [
        (
            "chrom\tstart\tend\tregion\t10X\n",
            "S_callability.bed.gz is not mosdepth's thresholds table of one depth",
        ),
        (
            "#chrom\tstart\tend\tregion\t10X\nchr1\t0\t100\tA1\n",
            "S_callability.bed.gz: a row has 4 columns, not 5",
        ),
        (
            "#chrom\tstart\tend\tregion\t10X\n",
            "S_callability.bed.gz has no gene rows",
        ),
        (
            "#chrom\tstart\tend\tregion\t10X\nchr1\t0\t100\tA1\t95\n",
            "S_callability.bed.gz has no row for B2: it was written from another assets/callability_genes.tsv; delete it and run step 16b again, without CALLABILITY_GENES if you set it",
        ),
        (
            "#chrom\tstart\tend\tregion\t10X\nchr1\tx\t100\tA1\t95\n",
            "ValueError: invalid literal for int() with base 10: 'x'",
        ),
    ];
    for (table, note) in cases {
        d.put_gz("S/mosdepth/S_callability.bed.gz", table);
        let v = summary(&d, "S");
        let c = section(&v, "callability");
        assert_eq!(get(c, "state"), &s("unreadable"));
        assert_eq!(get(c, "note"), &s(note));
    }
    std::fs::remove_dir_all(d.path("assets")).unwrap();
    let v = summary(&d, "S");
    let note = get(section(&v, "callability"), "note");
    assert_eq!(
        note,
        &s(&format!(
            "callability_genes.tsv is not in {}: the report needs the repository's assets/ folder (og report render --assets)",
            d.path("assets")
        ))
    );
}

#[test]
fn karyotypes_from_whole_copy_numbers_only() {
    assert_eq!(karyotype(Some(1.0), Some(0.0)), Some("45,X"));
    assert_eq!(karyotype(Some(2.2), Some(0.8)), Some("47,XXY"));
    // The limit of 0.3 counts, as in step 16's sex call.
    assert_eq!(karyotype(Some(1.0), Some(1.69)), None);
    assert_eq!(karyotype(Some(1.0), Some(1.70)), Some("47,XYY"));
    assert_eq!(karyotype(Some(1.0), Some(2.30)), Some("47,XYY"));
    assert_eq!(karyotype(Some(1.0), Some(2.31)), None);
    assert_eq!(karyotype(Some(2.0), Some(0.0)), None);
    assert_eq!(karyotype(Some(1.0), Some(1.0)), None);
    // Half to even, then 0.5 from the whole number: none.
    assert_eq!(karyotype(Some(1.5), Some(0.0)), None);
    assert_eq!(karyotype(Some(6.0), Some(0.0)), None);
    assert_eq!(karyotype(Some(f64::INFINITY), Some(0.0)), None);
    assert_eq!(karyotype(None, Some(0.0)), None);
}

#[test]
fn sex_check_marks_a_chry_in_part_of_the_cells_of_a_whole_genome() {
    let head = "#family_id\tsample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.hi\tbins.in\n";
    let wgs = "18602\t9291\t3053\t156808";
    for (cn, bins, marked) in [
        ("1.00\t0.50", wgs, "chry_reduced"),
        ("1.00\t0.95", wgs, ""),
        ("2.00\t0.10", wgs, ""),
        ("1.00\t1.70", wgs, "chry_two"),
        ("1.00\t2.30", wgs, "chry_two"),
        ("2.00\t2.00", wgs, ""),
        ("1.00\t0.50", "10\t5\t0\t900", ""),
        ("1.00\t2.00", "10\t5\t0\t900", ""),
    ] {
        let d = Dir::new("collect-sex-y");
        d.put(
            "S/indexcov/S-indexcov.ped",
            format!("{head}f\tS\t1\t{cn}\t{bins}\n"),
        );
        let v = summary(&d, "S");
        let data = get(section(&v, "sex_check"), "data");
        let Value::Object(m) = data else {
            panic!("{data:?}")
        };
        for key in ["chry_reduced", "chry_two"] {
            assert_eq!(m.contains_key(key), key == marked, "{key}: {cn} {bins}");
        }
        if marked == "chry_two" {
            assert_eq!(m["karyotype"], Value::Str("47,XYY".into()), "{cn}");
        }
    }
}

/// The sex is `og qc infer-sex`'s, not goleft's column (chrX rounded), and an
/// `unknown` says whether the genome was assessed.
#[test]
fn sex_check_takes_the_sex_of_both_copy_numbers() {
    let head = "#family_id\tsample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\n";
    let wgs = "312\t205\t174820";
    let slice = "10\t5\t900";
    for (code, cn, bins, sex, assessed, karyotype) in [
        ("1", "1.00\t0.98", wgs, "male", true, None),
        ("2", "2.01\t0.01", wgs, "female", true, None),
        ("1", "1.00\t0.50", wgs, "male", true, None),
        ("1", "1.00\t1.95", wgs, "male", true, Some("47,XYY")),
        ("1", "1.00\t0.02", wgs, "unknown", true, Some("45,X")),
        ("2", "2.00\t0.98", wgs, "unknown", true, Some("47,XXY")),
        ("2", "1.50\t0.00", wgs, "unknown", true, None),
        ("1", "1.00\t0.98", slice, "unknown", false, None),
        ("2", "2.00\t0.00", slice, "unknown", false, None),
        // A man's capture without chrY probes: no 45,X from it.
        ("1", "1.00\t0.00", slice, "unknown", false, None),
    ] {
        let d = Dir::new("collect-sex-call");
        d.put(
            "S/indexcov/S-indexcov.ped",
            format!("{head}f\tS\t{code}\t{cn}\t{bins}\n"),
        );
        let v = summary(&d, "S");
        let c = section(&v, "sex_check");
        assert_eq!(get(c, "data.inferred_sex"), &s(sex), "{cn} {bins}");
        assert_eq!(
            get(c, "data.assessed"),
            &Value::Bool(assessed),
            "{cn} {bins}"
        );
        let want = karyotype.map_or(Value::Null, s);
        assert_eq!(get(c, "data.karyotype"), &want, "{cn} {bins}");
        let Value::Str(why) = get(c, "data.reason") else {
            panic!("no reason")
        };
        assert_eq!(why.contains("not a whole genome"), !assessed, "{why}");
    }
}

/// goleft leaves out "chr" for a reference without it (`CNX`, `CNY`). The sex,
/// the numbers and the karyotype all read the same two columns.
#[test]
fn sex_check_reads_the_short_column_names_for_every_field() {
    let d = Dir::new("collect-sex-short");
    d.put(
        "S/indexcov/S-indexcov.ped",
        "#family_id\tsample_id\tsex\tCNX\tCNY\tbins.out\tbins.lo\tbins.in\nf\tS\t1\t1.02\t0.04\t312\t205\t174820\n",
    );
    let v = summary(&d, "S");
    let c = section(&v, "sex_check");
    for (key, want) in [
        ("inferred_sex", "unknown"),
        ("cn_chrX", "1.02"),
        ("cn_chrY", "0.04"),
        ("karyotype", "45,X"),
    ] {
        assert_eq!(get(c, &format!("data.{key}")), &s(want), "{key}");
    }
}

/// Step 16 on a whole genome whose copy numbers fit neither sex holds the
/// grades of the chrX repeats: ExpansionHunter counted for one of the two. A
/// slice reads no sex, so it holds nothing.
#[test]
fn copy_numbers_that_fit_neither_sex_hold_the_chrx_repeats() {
    let wgs = "312\t205\t174820";
    for (code, cn, bins, held) in [
        ("2", "1.50\t0.00", wgs, Some("(chrX 1.50, chrY 0.00)")),
        ("2", "2.00\t1.00", wgs, Some("47,XXY (2 X chromosomes)")),
        ("2", "2.00\tNA", wgs, Some("chrX 2.00, no chrY number")),
        // goleft's own mark for a number it does not have.
        ("2", "2.00\t-9", wgs, Some("chrX 2.00, no chrY number")),
        ("2", "2.00\t-1", wgs, None),
        ("1", "1.00\t1.00", wgs, None),
        ("2", "2.00\t0.00", "10\t5\t900", None),
    ] {
        let d = Dir::new("collect-sex-repeats");
        d.put(
            "S/indexcov/indexcov-indexcov.ped",
            format!("#family_id\tsample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\nF\tS\t{code}\t{cn}\t{bins}\n"),
        );
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
                   chrX\t147912050\t.\tC\t<STR30>\t.\tPASS\tEND=147912110;REPID=FMR1;VARID=FMR1;\
                   STR_STATUS=normal;STR_NORMAL_MAX=44;STR_PATHOLOGIC_MIN=201\t\
                   GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC\t1:SPANNING:30:30-30:12:0:0:30.0\n";
        d.put("S/expansion_hunter/S_eh.vcf", vcf);
        d.put("S/expansion_hunter/S_eh_stranger.vcf", vcf);
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");
        let v = collect(&Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: format!("{root}/assets"),
            group: super::Group::C,
            tables: format!("{root}/bin"),
        })
        .unwrap()
        .to_json();
        let Value::Object(data) = get(section(&v, "expansions"), "data") else {
            panic!("{v:?}")
        };
        match (data.get("chrx_not_assessed"), held) {
            (Some(Value::Str(why)), Some(part)) => assert!(why.contains(part), "{cn}: {why}"),
            (None, None) => {}
            (got, _) => panic!("{cn} {bins}: {got:?}"),
        }
    }
}

/// goleft writes -9 for a copy number it does not have. The row stays valid,
/// the sex is not checked, as `og qc infer-sex` says of the same row, and the
/// -9 is never shown or read as a count. Any other negative number is damage.
#[test]
fn a_copy_number_goleft_did_not_have_leaves_the_sex_not_checked() {
    let d = Dir::new("collect-sex-missing");
    let file = d.path("S/indexcov/S-indexcov.ped");
    let of_sample = || {
        let mut rows = super::text::EvidenceRows::default();
        super::SexCheck::read_sample(&file, Some("S"), &mut rows)
    };
    for prefix in ["CNchr", "CN"] {
        let ped = |x: &str, y: &str| {
            format!(
                "#family_id\tsample_id\tsex\t{prefix}X\t{prefix}Y\tbins.out\tbins.lo\tbins.in\nf\tS\t1\t{x}\t{y}\t312\t205\t174820\n"
            )
        };
        for (x, y, shown) in [
            ("1.02", "-9", ("1.02", "NA")),
            ("-9", "0.98", ("NA", "0.98")),
            ("-9", "-9", ("NA", "NA")),
            ("-9.00", "0.98", ("NA", "0.98")),
        ] {
            let what = format!("{prefix} {x} {y}");
            let text = ped(x, y);
            d.put("S/indexcov/S-indexcov.ped", &text);
            // The section and the readers of the sample's own row agree.
            let own = of_sample().unwrap();
            assert_eq!(own, super::SexCheck::read(&file).unwrap(), "{what}");
            let v = summary(&d, "S");
            let c = section(&v, "sex_check");
            let step16 = og_qc::sex_infer::call(
                &og_qc::sex_infer::coverage(&text, "S-indexcov.ped", "S").unwrap(),
            );
            assert_eq!((step16.sex, step16.assessed), (None, false), "{what}");
            assert_eq!(get(c, "data.inferred_sex"), &s("unknown"), "{what}");
            assert_eq!(get(c, "data.assessed"), &Value::Bool(false), "{what}");
            assert_eq!(get(c, "data.reason"), &s(&step16.reason), "{what}");
            assert_eq!(get(c, "data.karyotype"), &Value::Null, "{what}");
            assert_eq!(get(c, "data.cn_chrX"), &s(shown.0), "{what}");
            assert_eq!(get(c, "data.cn_chrY"), &s(shown.1), "{what}");
        }
        for (x, y) in [("1.02", "-1"), ("-0.50", "0.98"), ("-9", "-8.99")] {
            d.put("S/indexcov/S-indexcov.ped", ped(x, y));
            assert!(of_sample().is_err(), "{prefix} {x} {y}");
        }
    }
}

#[test]
fn sex_check_reads_the_last_sample_row() {
    let d = Dir::new("collect-sex");
    d.put(
        "S/indexcov/S-indexcov.ped",
        "#family_id\tsample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\r\nf\tA\t2\t2.0\t0.0\t312\t205\t174820\r\n\r\nf\tS\t1\t1.02\t0.04\t312\t205\t174820\r\n",
    );
    let v = summary(&d, "S");
    let c = section(&v, "sex_check");
    assert_eq!(get(c, "source"), &s("indexcov/S-indexcov.ped"));
    // goleft's own column says 1, male, for one chrX without a chrY.
    assert_eq!(get(c, "data.inferred_sex"), &s("unknown"));
    assert_eq!(get(c, "data.cn_chrX"), &s("1.02"));
    assert_eq!(get(c, "data.karyotype"), &s("45,X"));
    d.put(
        "S/indexcov/indexcov-indexcov.ped",
        "#family_id\tsample_id\n",
    );
    let v = summary(&d, "S");
    assert_eq!(
        get(section(&v, "sex_check"), "note"),
        &s("indexcov-indexcov.ped has no sex column or no sample row")
    );
}

#[test]
fn sample_qc_and_mosaic_from_one_table() {
    let d = Dir::new("collect-qc");
    d.put(
        "S/qc/S_sample_qc.tsv",
        "key\tvalue\nsample\tS\ninferred_sex\tmale\nx_depth_ratio\t0.51\ny_depth_ratio\t0.01\nx_sites\t400\ny_sites\t12\nshort\n\
mosaic_call\tdetected\nmosaic_depth_ratio\t0.8\nmosaic_floor\tinf\nmosaic_x_het_sites\t12\n",
    );
    let v = summary(&d, "S");
    let q = section(&v, "sample_qc");
    assert_eq!(get(q, "data.short"), &Value::Null);
    assert_eq!(get(q, "data.karyotype"), &s("45,X"));
    let m = section(&v, "mosaic_sex_loss");
    assert_eq!(get(m, "state"), &s("ok"));
    let Value::Object(data) = get(m, "data") else {
        panic!()
    };
    let keys: Vec<&str> = data.keys().map(String::as_str).collect();
    assert_eq!(&keys[..4], ["call", "depth_ratio", "floor", "x_het_sites"]);
    assert_eq!(data["depth_ratio"], Value::Float(0.8));
    assert_eq!(data["floor"], Value::Null);
    assert_eq!(data["x_het_sites"], Value::Int(12));
    assert_eq!(data["loss_af"], Value::Null);
    // Without mosaic rows the section is missing; with a call it does not
    // know, unreadable.
    d.put("S/qc/S_sample_qc.tsv", "key\tvalue\ninferred_sex\tmale\n");
    assert_eq!(
        get(section(&summary(&d, "S"), "mosaic_sex_loss"), "state"),
        &s("missing")
    );
    d.put(
        "S/qc/S_sample_qc.tsv",
        "key\tvalue\ninferred_sex\tmale\nmosaic_call\tmaybe\n",
    );
    assert_eq!(
        get(section(&summary(&d, "S"), "mosaic_sex_loss"), "note"),
        &s(
            "S_sample_qc.tsv has no mosaic_call row (detected, not_detected, gain, imbalance, inconclusive, regional, extent_unresolved, not_estimated)"
        )
    );
    d.put("S/qc/S_sample_qc.tsv", "key\tvalue\nsex_check\tok\n");
    assert_eq!(
        get(section(&summary(&d, "S"), "sample_qc"), "note"),
        &s("S_sample_qc.tsv has no inferred_sex row")
    );
}

#[test]
fn read_count_needs_whole_numbers_and_a_check() {
    let d = Dir::new("collect-reads");
    d.put(
        "S/qc/S_read_count.tsv",
        "key\tvalue\ninput_reads\t100\nprimary_records\t99\nmissing_reads\t-1\nread_count_check\tmismatch\n",
    );
    let v = summary(&d, "S");
    assert_eq!(
        get(section(&v, "read_count"), "data.missing_reads"),
        &Value::Int(-1)
    );
    d.put("S/qc/S_read_count.tsv", "key\tvalue\ninput_reads\t1.5\n");
    assert_eq!(
        get(section(&summary(&d, "S"), "read_count"), "note"),
        &s("S_read_count.tsv has no whole number for input_reads")
    );
    d.put(
        "S/qc/S_read_count.tsv",
        "key\tvalue\ninput_reads\t1\nprimary_records\t1\nmissing_reads\t0\n",
    );
    assert_eq!(
        get(section(&summary(&d, "S"), "read_count"), "note"),
        &s("S_read_count.tsv has no read_count_check row (ok or mismatch)")
    );
}

#[test]
fn variant_counts() {
    let d = Dir::new("collect-variants");
    let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\n\
chr1\t1\t.\tA\tG\t50\tPASS\n\
chr1\t2\t.\tA\tAT,<NON_REF>\t50\tLowQual\tinfo\n\
chr1\t3\t.\tAT\tCG\t50\tPASS\r\n\
chr1\t4\t.\tA\t<DEL>\t50\tPASS\n\
chr1\t5\t.\tA\t*,C\t50\tPASS\n\
chr1\t6\t.\tA\tG\n\
chr1\t7\t.\tA\t\u{e9}\t50\tPASS\rchr1\t8\t.\tA\tGT,C\t50\t.\n";
    let p = d.put_gz("v.vcf.gz", vcf);
    let v = Variants::read(&p, false).unwrap();
    assert_eq!(
        (
            v.total,
            v.pass,
            v.snps,
            v.indels,
            v.source,
            v.pass_alt_gt,
            v.has_gt
        ),
        (7, 5, 4, 2, VcfSource::Calls, 0, false)
    );
    // Two gzip members, as BGZF writes them.
    let mut two = std::fs::read(&p).unwrap();
    two.extend(std::fs::read(&p).unwrap());
    let p2 = d.put("two.vcf.gz", two);
    assert_eq!(Variants::read(&p2, false).unwrap().total, 14);
    let full = std::fs::read(&p).unwrap();
    let cut = d.put("cut.vcf.gz", &full[..full.len() - 12]);
    assert_eq!(
        Variants::read(&cut, false).unwrap_err(),
        "cut.vcf.gz: Compressed file ended before the end-of-stream marker was reached"
    );
}

/// A chip-to-vcf file: one record per probe, most of them the reference,
/// some no-calls, FILTER `.` on all.
const CHIP_VCF: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr1\t10\trs1\tA\t.\t.\t.\t.\tGT\t0/0\n\
chr1\t20\trs2\tC\t.\t.\t.\t.\tGT\t0/0\n\
chr1\t30\trs3\tG\tA\t.\t.\t.\tGT\t0/1\n\
chr1\t40\trs4\tT\tC\t.\t.\t.\tGT\t1/1\n\
chr1\t50\trs5\tA\t.\t.\t.\t.\tGT\t./.\n";

#[test]
fn a_chip_or_vendor_vcf_is_counted_as_input_genotypes() {
    let d = Dir::new("collect-variants-input");
    let chip = Variants::read(&d.put_gz("chip.vcf.gz", CHIP_VCF), false).unwrap();
    assert_eq!(chip.source, VcfSource::Array);
    assert_eq!(
        (chip.total, chip.variant_genotypes, chip.pass, chip.filtered),
        (5, 2, 0, false)
    );
    // In the summary: the source, the non-reference count, no filter.
    d.put_gz("S/vcf/S.vcf.gz", CHIP_VCF);
    let v = summary(&d, "S");
    let sec = section(&v, "variants");
    assert_eq!(get(sec, "data.source"), &s("array"));
    assert_eq!(get(sec, "data.variant_genotypes"), &Value::Int(2));
    assert_eq!(get(sec, "data.filtered"), &Value::Bool(false));
    assert_eq!(get(sec, "data.total"), &Value::Int(5));
    // A run that started from a VCF: the vendor's calls.
    let calls = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr1\t30\t.\tG\tA\t50\tPASS\t.\tGT:GQ\t0/1:40\n";
    d.put_gz("V/vcf/S.vcf.gz", calls);
    d.put("V/run_manifest.tsv", "run\tinput\tvcf\n");
    let v = summary(&d, "V");
    let sec = section(&v, "variants");
    assert_eq!(get(sec, "data.source"), &s("vendor_vcf"));
    assert_eq!(get(sec, "data.filtered"), &Value::Bool(true));
    // A header naming DRAGEN, with no run manifest row, is one too.
    let dragen = calls.replacen("\n", "\n##DRAGENCommandLine=<ID=dragen>\n", 1);
    let p = d.put_gz("dragen.vcf.gz", &dragen);
    assert_eq!(
        Variants::read(&p, false).unwrap().source,
        VcfSource::VendorVcf
    );
    // Step 03's calls keep the four counts and the PASS ALT-genotype count.
    let dv = calls.replacen("\n", "\n##DeepVariant_version=1.10.0\n", 1);
    d.put_gz("D/vcf/S.vcf.gz", &dv);
    let v = summary(&d, "D");
    let Value::Object(data) = get(section(&v, "variants"), "data") else {
        panic!()
    };
    assert_eq!(
        data.keys().map(String::as_str).collect::<Vec<_>>(),
        ["total", "pass", "snps", "indels", "pass_alt_gt"]
    );
    // And so does a run started from DeepVariant's own VCF (run-all.sh's
    // INPUT=auto rerun from the published VCF).
    d.put("D/run_manifest.tsv", "run\tinput\tvcf\n");
    let v = summary(&d, "D");
    let Value::Object(data) = get(section(&v, "variants"), "data") else {
        panic!()
    };
    assert!(!data.contains_key("source"), "{data:?}");
}

#[test]
fn variant_counts_keep_refcall_and_filtered_records_out_of_the_variants() {
    // DeepVariant writes RefCall (0/0) and LowQual records too: they are VCF
    // records, and SNP or indel records by shape, but not variants the
    // sample has. Those are the PASS records whose GT carries an ALT allele.
    let d = Dir::new("collect-variants-gt");
    let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50\n\
chr1\t2\t.\tC\tT\t5\tRefCall\t.\tGT:GQ\t0/0:20\n\
chr1\t3\t.\tAT\tA\t3\tLowQual\t.\tGT:GQ\t0/1:3\n\
chr1\t4\t.\tG\tC\t50\tPASS\t.\tGT:GQ\t1|1:50\n\
chr1\t5\t.\tT\tA\t50\tPASS\t.\tGT:GQ\t0/0:50\n\
chr1\t6\t.\tG\tA,GC\t50\tPASS\t.\tGT\t1/2\n\
chr1\t7\t.\tA\tC\t50\tPASS\t.\tGT\t./.\n";
    let p = d.put_gz("v.vcf.gz", vcf);
    let v = Variants::read(&p, false).unwrap();
    assert_eq!((v.total, v.pass, v.snps, v.indels), (7, 5, 6, 2));
    assert_eq!(v.pass_alt_gt, 3, "{v:?}");
    assert!(v.has_gt);
}

#[test]
fn the_command_line() {
    let d = Dir::new("collect-cli");
    std::fs::create_dir_all(d.path("S")).unwrap();
    let out = d.path("out.json");
    let (code, stdout, _) = run(
        cli,
        &[
            "--sample",
            "S",
            "--sample-dir",
            &d.path("S"),
            "--out",
            &out,
            "--only",
            "a",
        ],
    );
    assert_eq!(code, 0);
    assert_eq!(stdout, format!("Summary written: {out}\n"));
    let text = d.read("out.json");
    assert!(text.starts_with("{\n \"schema_version\": 2,\n \"sample\": \"S\",\n"));
    assert!(text.ends_with("}\n"));
    // Without --only it writes every section and the post pass.
    let (code, _, err) = run(
        cli,
        &["--sample", "S", "--sample-dir", &d.path("S"), "--out", &out],
    );
    assert_eq!((code, err.as_str()), (0, ""));
    assert!(d.read("out.json").contains("\n \"not_assessed\": [\n"));
    // --only needs --out: a part of the sections must not land on the
    // sample's complete summary.json.
    std::fs::write(d.path("S/summary.json"), "complete\n").unwrap();
    let (code, _, err) = run(
        cli,
        &["--sample", "S", "--sample-dir", &d.path("S"), "--only", "a"],
    );
    assert_eq!(code, 2);
    assert!(err.contains("--only needs --out"), "{err}");
    assert_eq!(d.read("S/summary.json"), "complete\n");
    let (code, _, err) = run(
        cli,
        &[
            "--sample",
            "S",
            "--sample-dir",
            &d.path("S"),
            "--out",
            &d.path("no/such/dir/x.json"),
            "--only",
            "a",
        ],
    );
    assert_eq!(code, 1);
    assert!(err.starts_with("ERROR: cannot write"), "{err}");
}

/// A run status that is there and cannot be read is no reason to call an
/// older result current: the collector stops and writes nothing.
#[cfg(unix)]
#[test]
fn an_unreadable_run_status_stops_the_collector() {
    use std::os::unix::fs::PermissionsExt;
    let d = Dir::new("collect-unreadable-status");
    std::fs::create_dir_all(d.path("S/logs")).unwrap();
    let status = d.path("S/logs/run_status.tsv");
    std::fs::write(&status, "meta\tstarted_epoch\t1700000000\n").unwrap();
    std::fs::set_permissions(&status, std::fs::Permissions::from_mode(0o000)).unwrap();
    if std::fs::read(&status).is_ok() {
        return; // root reads every file: nothing to prove here
    }
    let out = d.path("out.json");
    let (code, stdout, err) = run(
        cli,
        &[
            "--sample",
            "S",
            "--sample-dir",
            &d.path("S"),
            "--out",
            &out,
            "--only",
            "a",
        ],
    );
    std::fs::set_permissions(&status, std::fs::Permissions::from_mode(0o644)).unwrap();
    assert_eq!(code, 1);
    assert_eq!(stdout, "");
    assert!(err.contains("run_status.tsv"), "{err}");
    assert!(!std::path::Path::new(&out).exists());
}

#[test]
fn contained_collection_refuses_metadata_links_and_accepts_absent_metadata() {
    let d = Dir::new("contained-metadata");
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: None,
        assets: d.path("assets"),
        group: Group::All,
        tables: String::new(),
    };
    std::fs::create_dir_all(d.path("S/logs")).unwrap();
    assert!(Folder::open_within(&input).unwrap().secondary_findings);

    for rel in [
        "logs/run_status.tsv",
        "run_manifest.tsv",
        crate::secondary_findings::PREFERENCE,
    ] {
        let path = d.path(&format!("S/{rel}"));
        std::os::unix::fs::symlink("missing", &path).unwrap();
        let why = Folder::open_within(&input).err().expect("refused metadata");
        assert!(why.contains(rel), "{why}");
        assert!(why.contains("refused sample metadata path"), "{why}");
        assert!(Folder::open(&input).is_ok());
        std::fs::remove_file(path).unwrap();
    }
}

#[test]
fn states_have_their_words() {
    let w: Vec<&str> = [
        State::Ok,
        State::Missing,
        State::Failed,
        State::Stale,
        State::Unreadable,
    ]
    .iter()
    .map(|s| s.word())
    .collect();
    assert_eq!(w, ["ok", "missing", "failed", "stale", "unreadable"]);
}

#[test]
fn run_all_steps_are_the_recorded_rows_of_steps_tsv() {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/steps.tsv");
    let text = std::fs::read_to_string(p).unwrap();
    let mut lines = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty());
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let (step, rec) = (
        head.iter().position(|h| *h == "step").unwrap(),
        head.iter().position(|h| *h == "recorded").unwrap(),
    );
    let mut want: Vec<&str> = lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|c| c.get(rec) == Some(&"yes"))
        .map(|c| c[step])
        .collect();
    want.sort_unstable();
    let mut got = RUN_ALL_STEPS.to_vec();
    got.sort_unstable();
    assert_eq!(got, want);
}

#[test]
fn stale_sample_qc_does_not_supply_declared_sex() {
    let mut rows = indexmap::IndexMap::new();
    rows.insert("declared_sex".to_owned(), Some("female".to_owned()));
    let section = Section {
        spec: GROUP_A[3],
        state: State::Stale,
        source: None,
        file_date: None,
        note: None,
        older_files: Vec::new(),
        data: Some(Data::SampleQc(SampleQc {
            rows,
            karyotype: None,
            sparse_y: false,
        })),
    };
    assert_eq!(qc_declared(&[section]), None);
}

/// The capture's regions file turns into a link out of the sample folder
/// and back, again and again, while the coverage section is read: the
/// outside file never sets the mean depth.
#[cfg(unix)]
#[test]
fn a_regions_file_swapped_for_an_outside_link_never_sets_the_mean() {
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::time::{Duration, Instant};
    let d = Dir::new("coverage-regions-swap");
    let summary = d.put(
        "S/coverage/S.mosdepth.summary.txt",
        "chrom\tlength\tbases\tmean\tmin\tmax\n\
         total_region\t1000\t99000\t99.00\t0\t200\n\
         total\t100000\t99000\t0.99\t0\t200\n",
    );
    let regions = d.put("S/coverage/S.regions.bed.gz", "chr20\t0\t1000\t99.00\n");
    let outside = d.put("other/regions.bed", "chr20\t0\t2000\t99.00\n");
    let folder = super::scan::FolderIndex::walk_within(&d.0.join("S")).unwrap();
    let mean = |index: &super::scan::FolderIndex| {
        super::sections::Coverage::read_with_index(&summary, index, true).map(|c| c.mean_depth)
    };
    assert_eq!(mean(&folder), Ok(Some(99.0)));

    let (file, link) = (d.path("S/coverage/file"), d.path("S/coverage/link"));
    std::os::unix::fs::symlink(&outside, &link).unwrap();
    // Read without a folder to stay in, the outside file does set it.
    std::fs::rename(&regions, &file).unwrap();
    std::fs::rename(&link, &regions).unwrap();
    assert_eq!(
        mean(&super::scan::FolderIndex::default()),
        Ok(Some(49.5)),
        "the outside file is told apart"
    );
    std::fs::rename(&regions, &link).unwrap();

    let stop = Arc::new(AtomicBool::new(false));
    let swapper = {
        let stop = Arc::clone(&stop);
        std::thread::spawn(move || {
            while !stop.load(Ordering::Relaxed) {
                std::fs::rename(&file, &regions).unwrap();
                std::fs::rename(&regions, &file).unwrap();
                std::fs::rename(&link, &regions).unwrap();
                std::fs::rename(&regions, &link).unwrap();
            }
        })
    };
    let start = Instant::now();
    let mut leaked = 0;
    while start.elapsed() < Duration::from_secs(2) {
        leaked += usize::from(mean(&folder) == Ok(Some(49.5)));
    }
    stop.store(true, Ordering::Relaxed);
    swapper.join().unwrap();
    assert_eq!(leaked, 0, "reads that took the outside file");
}
