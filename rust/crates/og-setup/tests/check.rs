//! og setup check reads the component table og setup install installs from.
//! These tests hold the two together: every installed path of the table is
//! read by a check or listed in NOT_CHECKED with its reason, and the lists
//! the check keeps beside the table (the installed small files, the academic
//! scores of assets/pgs_scores.tsv) say what their sources say. The output
//! is also exercised by the setup-check fake Docker cases.

use og_setup::check::{
    self, Check, Colors, DATA_FILES, NOT_CHECKED, Report, days_since, days_since_at, fixed,
    pgs_rows, uncovered, validate_sample, vcf_header_samples,
};
use og_setup::components::TABLE;
use og_setup::install::Vars;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::Command;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

/// A scratch folder of this test process, removed first and removed again
/// when it goes out of scope, a failed assertion or a panic included.
struct Scratch(PathBuf);

impl std::ops::Deref for Scratch {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for Scratch {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn scratch(name: &str) -> Scratch {
    let d = std::env::temp_dir().join(format!("og-setup-check-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    Scratch(d)
}

/// The (component, template) pairs one whole check asks the table for, run
/// over GENOME with no container engine (so no image is inspected), and
/// what the check printed.
fn seen_and_output(genome: &Path) -> (BTreeSet<(String, String)>, String) {
    let mut env = BTreeMap::new();
    for k in ["PATH", "HOME"] {
        if let Ok(v) = std::env::var(k) {
            env.insert(k.to_owned(), v);
        }
    }
    env.insert("GENOME_DIR".into(), genome.to_string_lossy().into_owned());
    env.insert("CONTAINER_ENGINE".into(), "og-check-test-no-engine".into());
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    let mut out = Vec::new();
    let mut r = Report::new(&mut out, Colors::default());
    c.run(&mut r, &mut Vec::new());
    (
        c.seen.into_inner(),
        String::from_utf8_lossy(&out).into_owned(),
    )
}

fn seen_over(genome: &Path) -> BTreeSet<(String, String)> {
    seen_and_output(genome).0
}

fn rows() -> Vec<(&'static str, &'static [&'static str])> {
    TABLE.iter().map(|c| (c.key, c.installed)).collect()
}

#[test]
fn every_installed_path_is_checked_or_listed() {
    let g = scratch("cover");
    let (seen, empty) = seen_and_output(&g);
    assert!(empty.contains("GRCh38 FASTA not found at"), "{empty}");
    let bad = uncovered(rows(), &seen);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    // A filled tree asks for the same paths as an empty one: every path is
    // asked for before the branch that reads it. The FASTA is the one
    // Check::new names when REF_FASTA is unset, and the run must see it.
    std::fs::create_dir_all(g.join("reference")).unwrap();
    std::fs::write(g.join("reference/GRCh38_no_alt_analysis_set.fasta"), "").unwrap();
    let (filled, output) = seen_and_output(&g);
    assert!(
        output.contains("GRCh38 FASTA exists but is too small"),
        "the second run did not see the seeded FASTA:\n{output}"
    );
    assert_eq!(filled, seen);
}

#[test]
fn a_new_row_whose_path_no_check_reads_fails() {
    let g = scratch("red");
    let seen = seen_over(&g);
    let mut planted = rows();
    planted.push(("planted-data", &["reference/planted/DONE"]));
    let bad = uncovered(planted, &seen);
    assert_eq!(
        bad,
        ["planted-data: reference/planted/DONE is read by no check and not in NOT_CHECKED"]
    );
    // And a path moved inside a row: the old one is no longer in any row.
    let moved: Vec<_> = rows()
        .into_iter()
        .map(|(k, t)| {
            if k == "kir-data" {
                (k, &["kir/IPD-KIR_${KIR_DB_RELEASE}/moved.dat"][..])
            } else {
                (k, t)
            }
        })
        .collect();
    let bad = uncovered(moved, &seen);
    assert!(
        bad.iter()
            .any(|l| l.contains("moved.dat is read by no check"))
            && bad
                .iter()
                .any(|l| l.contains("kir.dat is read by a check but in no row")),
        "{bad:?}"
    );
}

#[test]
fn not_checked_gives_a_reason_for_each_path() {
    for (k, t, why) in NOT_CHECKED {
        assert!(!why.trim().is_empty(), "{k}: {t} has no reason");
    }
}

#[test]
#[should_panic(expected = "the kir-data row has no installed path")]
fn a_check_of_a_path_the_row_does_not_have_panics() {
    // The lookup panics before it reads anything, so no folder is made.
    let g = std::env::temp_dir().join("og-setup-check-never-created");
    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned())]);
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    let _ = c.table("kir-data", "kir/elsewhere.dat");
}

#[test]
fn academic_scores_are_the_prs_academic_row() {
    let tsv: BTreeSet<String> = pgs_rows(&root().join("assets/pgs_scores.tsv"))
        .unwrap()
        .into_iter()
        .filter(|(_, lic)| lic == "academic-research")
        .map(|(id, _)| format!("prs_scores/{id}.txt.gz"))
        .collect();
    let row: BTreeSet<String> = og_setup::components::by_key("prs-academic")
        .unwrap()
        .installed
        .iter()
        .map(|t| (*t).to_owned())
        .collect();
    assert!(!tsv.is_empty());
    assert_eq!(tsv, row);
}

#[test]
fn checks_cover_the_installed_data_files() {
    assert_eq!(
        DATA_FILES,
        [
            "delly_exclude",
            "cytoband",
            "hla_dat",
            "gencode_genes",
            "gencode_exons"
        ]
    );
}

/// Runs bash SCRIPT with common.sh sourced; its stdout and status.
fn bash(script: &str, args: &[&str]) -> (String, bool) {
    let common = root().join("scripts/lib/common.sh");
    let o = Command::new("bash")
        .arg("-c")
        .arg(format!(". \"$0\" >/dev/null 2>&1; {script}"))
        .arg(&common)
        .args(args)
        .env("GENOME_DIR", std::env::temp_dir())
        .output()
        .unwrap();
    (
        String::from_utf8_lossy(&o.stdout).into_owned(),
        o.status.success(),
    )
}

#[test]
fn sample_names_are_refused_as_common_sh_refuses_them() {
    for name in [
        "HG002", "sample_1", "a.b-c", "-x", "../up", "a/b", "a b", ".", "..", "x;y", "Ñ", "",
        "a\nb", ".hidden",
    ] {
        let (_, ok) = bash("( validate_sample \"$1\" ) 2>/dev/null", &[name]);
        assert_eq!(
            validate_sample(name).is_ok(),
            ok,
            "validate_sample {name:?}"
        );
    }
}

#[test]
fn vcf_samples_are_the_columns_after_format() {
    for (header, want) in [
        (
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
            "S1",
        ),
        (
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC",
            "A\nB\nC",
        ),
        (
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "",
        ),
        (
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone two\tx",
            "one two\nx",
        ),
        ("", ""),
    ] {
        assert_eq!(vcf_header_samples(header), want, "{header:?}");
    }
}

/// The REF comparison's verdict is VCF_PRECHECK's: more than 5% different is
/// another build, and under a header that claims GRCh38 it takes three records.
#[test]
fn the_ref_bases_overrule_a_header_that_claims_grch38() {
    // (compared, different, header claims GRCh38, refused, text)
    for (n, bad, claims, refused, text) in [
        (
            "1600",
            "1180",
            true,
            true,
            "1180 of 1600 compared records: the VCF is not on GRCh38",
        ),
        ("1600", "1180", false, true, "the VCF is not on GRCh38"),
        ("20", "2", true, false, "2 of 20 compared records"),
        ("20", "2", false, true, "the VCF is not on GRCh38"),
        ("20", "3", true, true, "the VCF is not on GRCh38"),
        ("1000", "50", false, false, "50 of 1000 compared records"),
        (
            "1000",
            "0",
            true,
            false,
            "match the reference in all 1000 compared records",
        ),
        ("7", "0", true, false, "too few to show the build"),
        (
            "0",
            "0",
            true,
            false,
            "only its header says that it is on GRCh38",
        ),
        (
            "0",
            "0",
            false,
            false,
            "nothing in the file shows its build",
        ),
    ] {
        let mut out = Vec::new();
        let mut r = Report::new(&mut out, Colors::default());
        assert_eq!(
            r.vcf_ref_bases_verdict(Some(n), Some(bad), claims),
            refused,
            "{n} {bad} {claims}"
        );
        assert_eq!(r.failures > 0, refused);
        // Too few records to show the build are never passed in silence.
        if n.parse::<u32>().unwrap() < 20 {
            assert_eq!(r.warnings, 1, "{n} {bad} {claims}");
        }
        let out = String::from_utf8(out).unwrap();
        assert!(out.contains(text), "{n} {bad} {claims}: {out}");
    }
    let mut out = Vec::new();
    let mut r = Report::new(&mut out, Colors::default());
    assert!(!r.vcf_ref_bases_verdict(None, None, true));
    assert!(
        String::from_utf8(out)
            .unwrap()
            .contains("Could not compare")
    );
}

/// fastp's report, laid out as fastp writes it (one key per line, tabs): the
/// count is summary.after_filtering's, not before_filtering's and not
/// read1_after_filtering's, on that layout and on one line; no count without
/// an after_filtering object or in an empty file.
#[test]
fn fastp_total_reads_is_the_summary_after_filtering_count() {
    let d = scratch("fastp");
    let report = "{\n\t\"summary\": {\n\t\t\"fastp_version\": \"1.4.0\",\n\t\t\"before_filtering\": {\n\t\t\t\"total_reads\":2000,\n\t\t\t\"total_bases\":302000\n\t\t},\n\t\t\"after_filtering\": {\n\t\t\t\"total_reads\":1960,\n\t\t\t\"total_bases\":290000\n\t\t}\n\t},\n\t\"read1_after_filtering\": {\n\t\t\"total_reads\":980\n\t}\n}\n";
    let one_line: String = report
        .chars()
        .filter(|c| !matches!(c, ' ' | '\t' | '\n'))
        .collect();
    for (name, body, want) in [
        ("fastp.json", report, Some("1960")),
        ("oneline.json", one_line.as_str(), Some("1960")),
        (
            "nofilter.json",
            "{\"summary\": {\"before_filtering\": {\"total_reads\":5}}}\n",
            None,
        ),
        ("empty.json", "", None),
        (
            "fraction.json",
            "{\"summary\": {\"after_filtering\": {\"total_reads\":12.5,\"total_bases\":9}}}\n",
            Some("12.5"),
        ),
        (
            "last.json",
            "{\"summary\": {\"after_filtering\": {\"total_reads\":12}}}\n",
            Some("12"),
        ),
    ] {
        let p = d.join(name);
        std::fs::write(&p, body).unwrap();
        assert_eq!(
            check::fastp_total_reads(p.to_str().unwrap()).as_deref(),
            want,
            "{name}"
        );
    }
}

/// A count fastp did not write as a whole number is refused as an invalid
/// count (status 2), never cut to the whole part and then matched.
#[test]
fn a_fractional_fastp_count_is_an_invalid_count() {
    let d = scratch("fastp-fraction");
    let p = d.join("fastp.json");
    std::fs::write(
        &p,
        "{\"summary\": {\"after_filtering\": {\"total_reads\":12.5}}}\n",
    )
    .unwrap();
    let reads = check::fastp_total_reads(p.to_str().unwrap()).unwrap();
    let (rc, msg) = check::read_count_check("12", "fastp", &[reads.as_str()], None);
    assert_eq!(rc, 2, "{msg}");
    assert!(msg.contains("could not count the reads"), "{msg}");
}

/// A count past what bash's arithmetic holds, or a sum past it, is an
/// invalid count (status 2), never 0 or a wrapped number that then matches.
/// A real zero against zero still matches.
#[test]
fn an_out_of_range_read_count_is_an_invalid_count() {
    for (primary, counts) in [
        ("0", &["9223372036854775808"][..]),
        ("9223372036854775808", &["0"][..]),
        ("0", &["9223372036854775807", "1"][..]),
    ] {
        let (rc, msg) = check::read_count_check(primary, "R1 + R2", counts, None);
        assert_eq!(rc, 2, "{primary} {counts:?}: {msg}");
        assert!(msg.contains("could not count the reads"), "{msg}");
    }
    assert_eq!(check::read_count_check("0", "R1 + R2", &["0"], None).0, 0);
    assert_eq!(
        check::read_count_check(
            "9223372036854775807",
            "R1 + R2",
            &["9223372036854775807"],
            None
        )
        .0,
        0
    );
}

/// Building a Check leaves the process umask alone: og setup check sets 077
/// in its own command, not in the constructor every caller goes through,
/// whether the constructor succeeds or refuses the reference.
#[test]
fn building_a_check_leaves_the_umask_alone() {
    use rustix::fs::Mode;
    use rustix::process::umask;
    let g = scratch("umask");
    let before = umask(Mode::from_raw_mode(0o022));
    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned())]);
    let ok = Check::new(&root(), Vars::from_map(env), "");
    let after_ok = umask(Mode::from_raw_mode(0o022));
    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned()),
        ("REF_FASTA".to_owned(), "/outside/ref.fasta".to_owned()),
    ]);
    let refused = Check::new(&root(), Vars::from_map(env), "");
    let after_refused = umask(before);
    assert!(ok.is_ok());
    assert_eq!(refused.err().map(|(code, _)| code), Some(2));
    assert_eq!(after_ok.as_raw_mode(), 0o022);
    assert_eq!(after_refused.as_raw_mode(), 0o022);
}

#[test]
fn rounding_is_awk_s() {
    for x in [
        0.0,
        0.05,
        0.15,
        0.25,
        0.35,
        0.45,
        1.25,
        2.5,
        3.5,
        15.95,
        16.0,
        7.449_999,
        0.5,
        1.5,
        1023.75,
        3.149_999_999,
    ] {
        for n in [0usize, 1] {
            let o = Command::new("awk")
                .arg(format!("BEGIN {{ printf \"%.{n}f\", {x:?} }}"))
                .output()
                .unwrap();
            assert_eq!(fixed(x, n), String::from_utf8_lossy(&o.stdout), "{x} .{n}");
        }
    }
}

/// Whole days from a date, on a fixed clock so the test does not depend on
/// when it runs: 2024-03-01 00:00:00 UTC is 1709251200.
#[test]
fn clinvar_age_is_date_s() {
    assert_eq!(days_since("2024-02-30"), None);
    assert_eq!(days_since("2023-13-01"), None);
    let midnight = 1_709_251_200;
    assert_eq!(days_since_at("2024-03-01", midnight), Some(0));
    assert_eq!(days_since_at("2024-03-01", midnight + 86_399), Some(0));
    assert_eq!(days_since_at("2024-03-01", midnight + 86_400), Some(1));
    assert_eq!(days_since_at("2024-02-29", midnight), Some(1));
    assert_eq!(days_since_at("2023-03-01", midnight), Some(366));
    assert!(days_since("2024-02-29").unwrap() > 0);
}

/// A date that is not YYYY-MM-DD is `None`, never a panic on the slices.
#[test]
fn days_since_refuses_what_is_not_a_date() {
    for bad in [
        "",
        "2024",
        "2024-1-01",
        "2024-01-1",
        "24-01-01",
        "2024/01/01",
        "2024-01-01x",
        "x2024-01-01",
        "abcd-ef-gh",
        "2024-01-é1",
        "éééé-01-01",
    ] {
        assert_eq!(days_since(bad), None, "{bad:?}");
        assert_eq!(days_since_at(bad, 0), None, "{bad:?}");
    }
}

#[test]
fn help_is_on_stdout_and_exits_0() {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    assert_eq!(check::cli(&["--help".into()], &mut out, &mut err), 0);
    assert!(String::from_utf8_lossy(&out).starts_with("usage: og setup check [SAMPLE]"));
    assert!(err.is_empty());
}

/// A Check over GENOME_DIR=/genome with REF_FASTA, as the scripts set them.
fn check_with_ref(reference: &str) -> Check {
    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), "/genome".to_owned()),
        ("REF_FASTA".to_owned(), reference.to_owned()),
    ]);
    Check::new(&root(), Vars::from_map(env), "").unwrap()
}

/// The synthetic @PG
/// lines of minimap2 and bwa-mem2 on either reference, none, one without a
/// command line, merged ids, and _maskedGRC only in read names.
#[test]
fn masked_reference_detects_mismatched_and_mixed_bam_headers() {
    let stock = "/genome/reference/GRCh38_no_alt_analysis_set";
    let masked = format!("{stock}_maskedGRC");
    let sq = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr21\tLN:46709983";
    let mm2 = |r: &str| {
        format!(
            "{sq}\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28\tCL:minimap2 -t 16 -a -x sr {r}.sr.mmi R1.fq.gz R2.fq.gz\n@PG\tID:samtools\tPN:samtools\tPP:minimap2\tCL:samtools sort -o x.bam"
        )
    };
    let bwa = |r: &str| {
        format!(
            "{sq}\n@PG\tID:bwa-mem2\tPN:bwa-mem2\tVN:2.2.1\tCL:bwa-mem2 mem -t 16 {r}.fasta R1.fq.gz R2.fq.gz"
        )
    };
    let none = format!("{sq}\n@PG\tID:DRAGEN\tPN:DRAGEN\tCL:dragen -r /ref");
    let nocl = format!("{sq}\n@PG\tID:minimap2\tPN:minimap2\tVN:2.28");
    let rgname = |r: &str| {
        format!(
            "{sq}\n@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -a -x sr -R @RG\\tID:s_maskedGRC\\tSM:s_maskedGRC {r}.sr.mmi s_maskedGRC_R1.fastq.gz s_maskedGRC_R2.fq.gz"
        )
    };
    let merged = |r: &str, id: &str| {
        mm2(r)
            .replacen("ID:minimap2", &format!("ID:{id}"), 1)
            .replacen("PN:minimap2", "PN:mm", 1)
    };
    let both = format!(
        "{}\n{}",
        mm2(stock),
        bwa(&masked)
            .lines()
            .filter(|l| l.starts_with("@PG"))
            .collect::<Vec<_>>()
            .join("\n")
    );
    let quoted = format!("{sq}\n@PG\tID:bwa\tPN:bwa\tCL:bwa mem  \"{masked}.fasta\" 'R1.fq.gz'");
    let headers = [
        (mm2(&masked), "OK", "FAIL"),
        (mm2(stock), "FAIL", ""),
        (bwa(&masked), "OK", "FAIL"),
        (bwa(stock), "FAIL", ""),
        (none, "WARN", ""),
        (nocl, "WARN", ""),
        (rgname(stock), "FAIL", ""),
        (rgname(&masked), "OK", "FAIL"),
        (merged(stock, "minimap2.1"), "FAIL", ""),
        (merged(&masked, "minimap2.1.1"), "OK", "FAIL"),
        (both, "FAIL", "FAIL"),
        (quoted, "OK", "FAIL"),
        (sq.to_owned(), "WARN", ""),
    ];
    let masked_check = check_with_ref(&format!("{masked}.fasta"));
    let stock_check = check_with_ref(&format!("{stock}.fasta"));
    for (header, masked_status, stock_status) in headers {
        for (check, status) in [(&masked_check, masked_status), (&stock_check, stock_status)] {
            let mut out = Vec::new();
            let mut report = Report::new(&mut out, Colors::default());
            check.check_bam_masked_reference(&mut report, &header, check::M5::Unknown);
            let got = String::from_utf8(out).unwrap();
            if status.is_empty() {
                assert!(got.is_empty(), "{header}\n{got}");
            } else {
                assert!(
                    got.trim_start().starts_with(&format!("[{status}]")),
                    "{header}\n{got}"
                );
            }
        }
    }
}

/// read_count_check of common.sh, run by bash, on the counts of
/// tests/test_read_count_gate.sh (with no table, as validate-setup.sh calls it).
#[test]
fn read_count_lines_are_common_sh_s() {
    let cases: &[(&str, &[&str], Option<&str>)] = &[
        ("10", &["5", "5"], None),
        ("6", &["5", "5"], None),
        ("6", &["5", "5"], Some("warn")),
        ("11", &["5", "5"], None),
        ("", &["5", "5"], None),
        ("10", &["5", "x"], None),
        ("10", &[], None),
        ("10", &["10"], Some("maybe")),
        ("0", &["0", "0"], None),
        ("3000000000", &["1500000000", "1500000000"], None),
        ("2999999999", &["1500000000", "1500000000"], None),
        ("007", &["7"], None),
        ("1", &["3"], Some("fail")),
    ];
    for (primary, counts, mode) in cases {
        let common = root().join("scripts/lib/common.sh");
        let mut c2 = Command::new("bash");
        c2.arg("-c")
            .arg(". \"$0\" >/dev/null 2>&1; p=$1; shift; read_count_check \"$p\" \"R1 + R2\" \"\" \"$@\" 2>&1; echo \"rc=$?\"")
            .arg(&common)
            .arg(primary)
            .args(counts.iter())
            .env("GENOME_DIR", std::env::temp_dir());
        match mode {
            Some(m) => c2.env("READ_COUNT_CHECK", m),
            None => c2.env_remove("READ_COUNT_CHECK"),
        };
        let o = c2.output().unwrap();
        let sh = String::from_utf8_lossy(&o.stdout).into_owned();
        let (rc, msg) = check::read_count_check(primary, "R1 + R2", counts, *mode);
        let ours = if msg.is_empty() {
            format!("rc={rc}\n")
        } else {
            format!("{msg}\nrc={rc}\n")
        };
        assert_eq!(ours, sh, "read_count_check {primary} {counts:?} {mode:?}");
    }
}

/// consumer_sites_current of common.sh, run by bash, on site-table headers:
/// the format line before and after `#rsid`, other formats, awk's field
/// splitting, a second gzip member, and a file that is not gzip.
#[test]
fn site_table_format_is_common_sh_s() {
    use std::io::Write;
    let d = scratch("sites");
    let gz = |text: &str| {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(text.as_bytes()).unwrap();
        e.finish().unwrap()
    };
    let cases: Vec<(&str, Vec<u8>)> = vec![
        (
            "format 2",
            gz("## table_format: 2\n#rsid\tchrom\tpos\nrs1\tchr1\t1\n"),
        ),
        (
            "no format line",
            gz("##source=x\n#rsid\tchrom\tpos\nrs1\tchr1\t1\n"),
        ),
        ("format 1", gz("## table_format: 1\n#rsid\n")),
        ("format 20", gz("## table_format: 20\n#rsid\n")),
        ("after #rsid", gz("#rsid\tchrom\n## table_format: 2\n")),
        (
            "spaces and a word after",
            gz("##source=x\n## table_format:   2 extra\n#rsid\n"),
        ),
        ("a tab before 2", gz("## table_format: \t2\n#rsid\n")),
        ("no space after the colon", gz("## table_format:2\n#rsid\n")),
        ("a carriage return", gz("## table_format: 2\r\n#rsid\n")),
        ("no #rsid line", gz("## table_format: 2\n")),
        ("empty", gz("")),
        (
            "second gzip member",
            [gz("##source=x\n"), gz("## table_format: 2\n#rsid\n")].concat(),
        ),
        ("not gzip", b"## table_format: 2\n#rsid\n".to_vec()),
    ];
    let mut yes = 0;
    for (name, bytes) in &cases {
        let p = d.join("sites.tsv.gz");
        std::fs::write(&p, bytes).unwrap();
        let p = p.to_str().unwrap();
        let (_, sh) = bash("consumer_sites_current \"$1\"", &[p]);
        let ours = check::consumer_sites_current(p);
        assert_eq!(ours, sh, "consumer_sites_current, {name}");
        yes += usize::from(ours);
    }
    // Both answers occur, so a function that always says one cannot pass.
    assert!(
        yes >= 3 && yes <= cases.len() - 5,
        "{yes} of {} current",
        cases.len()
    );
}

#[test]
fn consumer_sites_digest_rejects_a_truncated_stream() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;

    let d = scratch("consumer-digest");
    let p = d.join("sites.tsv.gz");
    let mut member = GzEncoder::new(Vec::new(), Compression::default());
    member
        .write_all(b"synthetic complete first member\n")
        .unwrap();
    let bytes = member.finish().unwrap();
    std::fs::write(&p, [&bytes[..], &bytes[..bytes.len() - 4]].concat()).unwrap();

    let result = check::consumer_sites_digest(p.to_str().unwrap());
    drop(d);
    assert!(result.is_err(), "partial table returned {result:?}");
}

/// table_if_listed: a template its row lists is table()'s path and is seen;
/// one it does not list is None and is not seen, so the coverage test above
/// holds whether or not a row lists a file yet.
#[test]
fn table_if_listed_sees_only_what_the_row_lists() {
    let g = scratch("listed");
    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_string_lossy().into_owned())]);
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    assert_eq!(c.table_if_listed("kir-data", "kir/elsewhere.dat"), Ok(None));
    assert_eq!(c.table_if_listed("no-such-row", "x"), Ok(None));
    assert!(c.seen.borrow().is_empty());
    let t = "kir/IPD-KIR_${KIR_DB_RELEASE}/kir.dat";
    let p = c.table_if_listed("kir-data", t).unwrap();
    assert!(
        c.seen
            .borrow()
            .contains(&("kir-data".to_owned(), t.to_owned()))
    );
    assert_eq!(p.as_deref(), Some(c.table("kir-data", t).unwrap().as_str()));
}

/// A path a module lists in its Ported `unchecked` counts as listed, as one
/// in NOT_CHECKED does, so a slice that ports a flag edits no line of
/// check.rs. A path listed in both places is fine. Without the modules'
/// lists, exactly their paths that NOT_CHECKED does not list are uncovered.
#[test]
fn a_modules_unchecked_path_is_listed() {
    let g = scratch("unchecked");
    let seen = seen_over(&g);
    let mut planted = rows();
    planted.push(("planted-data", &["reference/planted/DONE"]));
    let none: [(&str, &str); 0] = [];
    let reg: Vec<(&str, &str)> = og_setup::install::registry()
        .flat_map(|p| p.unchecked.iter().map(move |(t, _)| (p.key, *t)))
        .collect();
    assert_eq!(
        check::uncovered_from(planted.clone(), &seen, reg.clone()),
        ["planted-data: reference/planted/DONE is read by no check and not in NOT_CHECKED"]
    );
    let mut with = reg.clone();
    with.push(("planted-data", "reference/planted/DONE"));
    assert_eq!(
        check::uncovered_from(planted, &seen, with),
        Vec::<String>::new()
    );
    let (k, t, _) = NOT_CHECKED[0];
    let mut twice = reg.clone();
    twice.push((k, t));
    assert_eq!(
        check::uncovered_from(rows(), &seen, twice),
        Vec::<String>::new()
    );
    let not_checked: BTreeSet<(&str, &str)> =
        NOT_CHECKED.iter().map(|(k, t, _)| (*k, *t)).collect();
    let want: BTreeSet<String> = og_setup::install::registry()
        .flat_map(|p| p.unchecked.iter().map(move |(t, _)| (p.key, *t)))
        .filter(|p| !not_checked.contains(p))
        .map(|(k, t)| format!("{k}: {t} is read by no check and not in NOT_CHECKED"))
        .collect();
    let got: BTreeSet<String> = check::uncovered_from(rows(), &seen, none)
        .into_iter()
        .collect();
    assert_eq!(got, want);
    assert!(check::uncovered(rows(), &seen).is_empty());
}

#[test]
fn checkout_discovery_refuses_non_utf8_before_reading_the_checkout() {
    use og_setup::fetch::ConfigSnapshot;
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;
    use std::path::PathBuf;

    let raw_exe = PathBuf::from(OsStr::from_bytes(b"/tmp/bad-\xff/bin/.og/og-linux-x86_64"));
    let Err(err) = ConfigSnapshot::discover(None, Some(&raw_exe)) else {
        panic!("a non-UTF-8 checkout path was accepted");
    };
    assert!(err.contains("is not valid UTF-8"), "got: {err}");

    let d = scratch("discover-checkout");
    std::fs::write(d.join("versions.env"), "X=1\n").unwrap();
    let ok_exe = d.join("bin/.og/og-linux-x86_64");
    let (found, _) = ConfigSnapshot::discover(None, Some(&ok_exe)).unwrap();
    assert_eq!(found, *d);
}

#[test]
fn settings_file_utf8_error_precedes_outside_ref_fasta() {
    let d = scratch("order-settings");
    let g = d.join("genome");
    std::fs::create_dir_all(&g).unwrap();
    let copy = d.join("checkout");
    std::fs::create_dir_all(&copy).unwrap();
    std::fs::write(copy.join("versions.env"), b"# bad: \xff\n").unwrap();

    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), g.to_str().unwrap().to_owned()),
        ("REF_FASTA".to_owned(), "/outside/ref.fasta".to_owned()),
    ]);
    let (code, msg) = Check::new(&copy, Vars::from_map(env), "").err().unwrap();
    assert_eq!(
        code, 1,
        "expected config status 1 before outside REF_FASTA, got {code}: {msg}"
    );
    assert!(
        msg.contains("setup check configuration: cannot read"),
        "got: {msg}"
    );
}

#[test]
fn non_utf8_resolved_work_dir_is_refused_up_front() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;
    use std::os::unix::fs::symlink;

    let d = scratch("work-dir-utf8");
    let g = d.join("genome");
    std::fs::create_dir_all(&g).unwrap();
    let mut raw = d.as_os_str().as_bytes().to_vec();
    raw.extend_from_slice(b"/work-\xff");
    let target = std::path::PathBuf::from(OsStr::from_bytes(&raw));
    std::fs::create_dir_all(&target).unwrap();
    let link = d.join("work-link");
    symlink(&target, &link).unwrap();

    let env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), g.to_str().unwrap().to_owned()),
        ("NXF_WORK".to_owned(), link.to_str().unwrap().to_owned()),
    ]);
    let (code, msg) = Check::new(&root(), Vars::from_map(env), "sample1")
        .err()
        .unwrap();
    assert_eq!(code, 1, "expected status 1, got {code}: {msg}");
    assert!(
        msg.contains("work directory is not valid UTF-8"),
        "got: {msg}"
    );
}

#[test]
fn stale_index_warns_for_raw_byte_filename() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;

    let d = scratch("stale-raw");
    let g = d.join("genome");
    let aligned = g.join("s1/aligned");
    std::fs::create_dir_all(&aligned).unwrap();

    let mut bai_bytes = aligned.as_os_str().as_bytes().to_vec();
    bai_bytes.extend_from_slice(b"/bad-\xff.bam.bai");
    let bai = std::path::PathBuf::from(OsStr::from_bytes(&bai_bytes));
    std::fs::write(&bai, b"idx").unwrap();

    // Ensure BAM mtime is strictly newer than BAI mtime.
    let mut bam_bytes = aligned.as_os_str().as_bytes().to_vec();
    bam_bytes.extend_from_slice(b"/bad-\xff.bam");
    let bam = std::path::PathBuf::from(OsStr::from_bytes(&bam_bytes));
    let _ = std::process::Command::new("touch")
        .args([
            OsStr::new("-d"),
            OsStr::new("2020-01-01 00:00:00 UTC"),
            bai.as_os_str(),
        ])
        .status();
    std::fs::write(&bam, b"bam").unwrap();

    let env = BTreeMap::from([("GENOME_DIR".to_owned(), g.to_str().unwrap().to_owned())]);
    let c = Check::new(&root(), Vars::from_map(env), "s1").unwrap();
    let mut out = Vec::new();
    let mut r = check::Report::new(&mut out, check::Colors::default());
    c.check_stale_indexes(&mut r, g.join("s1").to_str().unwrap());
    assert_eq!(
        r.warnings, 1,
        "expected stale-index warning for raw-byte BAM"
    );
    assert!(
        out.windows(b"s1/aligned/bad-\xff.bam.bai".len())
            .any(|w| w == b"s1/aligned/bad-\xff.bam.bai"),
        "missing raw-byte path in output: {:?}",
        out
    );
}

/// A Check of SAMPLE over GENOME whose container engine is a fake that
/// answers `bcftools view -h /genome/...` with the header lines of the file,
/// as a container that sees only GENOME at /genome would: a file that
/// resolves outside GENOME cannot be read. Its output and failure count.
fn sample_section(genome: &Path, sample: &str, extra: &[(&str, &str)]) -> (String, u32) {
    let engine = genome.parent().unwrap().join("fake-engine");
    let g = genome.canonicalize().unwrap();
    std::fs::write(
        &engine,
        format!(
            r#"#!/usr/bin/env bash
g={}
while [ $# -gt 0 ] && [ "$1" != bcftools ]; do shift; done
[ "${{1:-}} ${{2:-}} ${{3:-}}" = "bcftools view -h" ] || exit 1
f=$(realpath "$g${{4#/genome}}" 2>/dev/null) || exit 1
case "$f" in "$g"/*) grep '^#' "$f" ;; *) exit 1 ;; esac
"#,
            og_setup::install::shell_quote(&g.to_string_lossy())
        ),
    )
    .unwrap();
    std::fs::set_permissions(&engine, std::os::unix::fs::PermissionsExt::from_mode(0o755)).unwrap();
    let mut env = BTreeMap::from([
        ("GENOME_DIR".to_owned(), genome.to_str().unwrap().to_owned()),
        (
            "CONTAINER_ENGINE".to_owned(),
            engine.to_str().unwrap().to_owned(),
        ),
    ]);
    env.extend(
        extra
            .iter()
            .map(|(k, v)| ((*k).to_owned(), (*v).to_owned())),
    );
    let c = Check::new(&root(), Vars::from_map(env), sample).unwrap();
    let mut out = Vec::new();
    let mut r = Report::new(&mut out, Colors::default());
    c.sample_files(
        &mut r,
        ("samtools:test".to_owned(), "bcftools:test".to_owned()),
    );
    let failures = r.failures;
    (String::from_utf8(out).unwrap(), failures)
}

#[test]
fn selected_cram_can_be_unindexed_but_an_orphan_index_fails() {
    let tmp = scratch("cram-layout");
    let g = tmp.join("genome");
    let dir = g.join("s1/vendor");
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("s1_sorted.cram");
    let settings = [("ALIGN_DIR", "vendor"), ("INPUT", "cram")];
    std::fs::write(&input, b"fixture").unwrap();
    let (out, failures) = sample_section(&g, "s1", &settings);
    assert_eq!(failures, 0, "{out}");
    assert!(
        out.contains("private indexed BAM") && out.contains("Path B (CRAM"),
        "{out}"
    );
    std::fs::write(dir.join("s1_sorted.cram.crai"), b"index").unwrap();
    let (out, failures) = sample_section(&g, "s1", &settings);
    assert_eq!(failures, 0, "{out}");
    assert!(out.contains("CRAM index (.crai) present"), "{out}");
    std::fs::remove_file(input).unwrap();
    let (out, failures) = sample_section(&g, "s1", &settings);
    assert!(
        failures > 0 && out.contains("Index without alignment"),
        "{out}"
    );
}

/// A synthetic one-sample VCF header with chr1 of LENGTH.
fn vcf_with_chr1(length: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length={length}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_A\n"
    )
}

/// A GRCh37 VCF fails its build check, and the suggestion then names the
/// fix (a GRCh38 VCF or the FASTQ), never a run of the pipeline. A GRCh38
/// VCF still gets Path C.
#[test]
fn a_grch37_vcf_is_not_suggested_a_run() {
    let d = scratch("vcf-build");
    let g = d.join("genome");
    let vcf_dir = g.join("s1/vcf");
    std::fs::create_dir_all(&vcf_dir).unwrap();
    std::fs::write(vcf_dir.join("s1.vcf.gz"), vcf_with_chr1("249250621")).unwrap();
    std::fs::write(vcf_dir.join("s1.vcf.gz.tbi"), "idx").unwrap();

    let (out, failures) = sample_section(&g, "s1", &[]);
    assert!(
        out.contains("[FAIL]  VCF genome build: GRCh37/hg19"),
        "{out}"
    );
    assert_eq!(failures, 1, "{out}");
    assert!(
        out.contains("Get a GRCh38 VCF from your provider, or start from the FASTQ"),
        "{out}"
    );
    for run in [
        "Path C",
        "Whole pipeline",
        "run-all.sh",
        "06-clinvar-screen.sh",
    ] {
        assert!(
            !out.contains(run),
            "suggests {run:?} on a GRCh37 VCF:\n{out}"
        );
    }

    std::fs::write(vcf_dir.join("s1.vcf.gz"), vcf_with_chr1("248956422")).unwrap();
    let (out, failures) = sample_section(&g, "s1", &[]);
    assert_eq!(failures, 0, "{out}");
    assert!(out.contains("[OK]    VCF genome build: GRCh38"), "{out}");
    assert!(
        out.contains("Suggested: Path C (VCF already available)"),
        "{out}"
    );
    assert!(
        out.contains("Whole pipeline:  ./scripts/run-all.sh s1"),
        "{out}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// A VCF and index linked from outside GENOME_DIR: the check names the
/// link and the fix (copy, move or hard link the file in) instead of a bare
/// unreadable header, fails, and suggests no run. A relative link inside
/// GENOME_DIR is fine, and INPUT=bam does not judge the VCF.
#[test]
fn a_vcf_linked_from_outside_genome_dir_is_named() {
    use std::os::unix::fs::symlink;

    let d = scratch("vcf-link");
    let g = d.join("genome");
    let vcf_dir = g.join("s1/vcf");
    std::fs::create_dir_all(&vcf_dir).unwrap();
    let elsewhere = d.join("elsewhere");
    std::fs::create_dir_all(&elsewhere).unwrap();
    std::fs::write(elsewhere.join("x.vcf.gz"), vcf_with_chr1("248956422")).unwrap();
    std::fs::write(elsewhere.join("x.vcf.gz.tbi"), "idx").unwrap();
    symlink(elsewhere.join("x.vcf.gz"), vcf_dir.join("s1.vcf.gz")).unwrap();
    symlink(
        elsewhere.join("x.vcf.gz.tbi"),
        vcf_dir.join("s1.vcf.gz.tbi"),
    )
    .unwrap();

    let (out, failures) = sample_section(&g, "s1", &[]);
    assert!(
        out.contains("[FAIL]  VCF ") && out.contains("outside GENOME_DIR"),
        "{out}"
    );
    assert!(
        out.contains("[WARN]  VCF index ") && out.contains("Copy or move the file into"),
        "{out}"
    );
    assert!(!out.contains("VCF index (.tbi) present"), "{out}");
    assert!(!out.contains("Could not read the VCF header"), "{out}");
    assert!(!out.contains("Path C"), "{out}");
    assert_eq!(failures, 1, "{out}");

    // INPUT=bam does not read the VCF, so its place is not judged.
    let (out, _) = sample_section(&g, "s1", &[("INPUT", "bam")]);
    assert!(!out.contains("outside GENOME_DIR"), "{out}");

    // A relative link to a file inside GENOME_DIR resolves in the container.
    std::fs::remove_file(vcf_dir.join("s1.vcf.gz")).unwrap();
    std::fs::remove_file(vcf_dir.join("s1.vcf.gz.tbi")).unwrap();
    std::fs::rename(elsewhere.join("x.vcf.gz"), g.join("x.vcf.gz")).unwrap();
    std::fs::rename(elsewhere.join("x.vcf.gz.tbi"), g.join("x.vcf.gz.tbi")).unwrap();
    symlink("../../x.vcf.gz", vcf_dir.join("s1.vcf.gz")).unwrap();
    symlink("../../x.vcf.gz.tbi", vcf_dir.join("s1.vcf.gz.tbi")).unwrap();
    let (out, failures) = sample_section(&g, "s1", &[]);
    assert!(!out.contains("outside GENOME_DIR"), "{out}");
    assert!(out.contains("VCF index (.tbi) present"), "{out}");
    assert!(out.contains("[OK]    VCF genome build: GRCh38"), "{out}");
    assert_eq!(failures, 0, "{out}");
    let _ = std::fs::remove_dir_all(&d);
}

/// An unreadable VCF header is a [FAIL] and counts as one, so the summary
/// cannot say all critical checks passed.
#[test]
fn an_unreadable_vcf_header_counts_as_a_failure() {
    let d = scratch("vcf-unreadable");
    let g = d.join("genome");
    let vcf_dir = g.join("s1/vcf");
    std::fs::create_dir_all(&vcf_dir).unwrap();
    // No header lines: the fake bcftools exits 1, as on a file that is not a VCF.
    std::fs::write(vcf_dir.join("s1.vcf.gz"), "not a vcf\n").unwrap();
    std::fs::write(vcf_dir.join("s1.vcf.gz.tbi"), "idx").unwrap();
    let (out, failures) = sample_section(&g, "s1", &[]);
    assert!(
        out.contains("[FAIL]  Could not read the VCF header"),
        "{out}"
    );
    assert_eq!(failures, 1, "{out}");
    assert!(
        !out.contains("Path C"),
        "an unreadable VCF must not be offered a run: {out}"
    );
    let _ = std::fs::remove_dir_all(&d);
}

/// The fake container engine quotes GENOME_DIR safely even when the path holds
/// an apostrophe.
#[test]
fn sample_section_handles_apostrophe_in_genome_dir() {
    let d = scratch("vcf-apostrophe");
    let g = d.join("o'neil");
    let vcf_dir = g.join("s1/vcf");
    std::fs::create_dir_all(&vcf_dir).unwrap();
    std::fs::write(vcf_dir.join("s1.vcf.gz"), vcf_with_chr1("248956422")).unwrap();
    std::fs::write(vcf_dir.join("s1.vcf.gz.tbi"), "idx").unwrap();
    let (out, failures) = sample_section(&g, "s1", &[]);
    assert!(out.contains("[OK]    VCF genome build: GRCh38"), "{out}");
    assert_eq!(failures, 0, "{out}");
    let _ = std::fs::remove_dir_all(&d);
}

/// The whole check over GENOME, with no container engine: its output.
fn check_text(genome: &Path) -> String {
    let env = BTreeMap::from([
        ("PATH".to_owned(), std::env::var("PATH").unwrap_or_default()),
        ("GENOME_DIR".into(), genome.to_string_lossy().into_owned()),
        ("CONTAINER_ENGINE".into(), "og-check-test-no-engine".into()),
    ]);
    let c = Check::new(&root(), Vars::from_map(env), "").unwrap();
    let mut out = Vec::new();
    let mut r = Report::new(&mut out, Colors::default());
    c.run(&mut r, &mut Vec::new());
    String::from_utf8(out).unwrap()
}

/// A merge stopped under an older setup left a valid stamp beside a benign
/// file without the last chromosomes.
#[test]
fn an_annotsv_benign_file_without_a_chromosome_fails() {
    let g = scratch("benign-cut");
    let a = g.join("annotsv_annotations");
    let b = a.join("Annotations_Human/SVincludedInFt/BenignSV/GRCh38");
    std::fs::create_dir_all(a.join("Annotations_Human/Genes/GRCh38")).unwrap();
    std::fs::create_dir_all(&b).unwrap();
    let env = std::fs::read_to_string(root().join("versions.env")).unwrap();
    let v = |k: &str| {
        env.lines()
            .find_map(|l| l.strip_prefix(&format!("{k}=\"")))
            .and_then(|l| l.split('"').next())
            .unwrap()
            .to_owned()
    };
    std::fs::write(
        b.join("gnomad-sv.installed"),
        format!(
            "gnomAD-SV {} sha256 {}\n",
            v("GNOMAD_SV_VERSION"),
            v("GNOMAD_SV_SHA256")
        ),
    )
    .unwrap();
    let rows = |last: usize, x: bool| {
        (1..=last)
            .map(|n| n.to_string())
            .chain(x.then(|| "X".to_owned()))
            .map(|c| format!("{c}\t1\t2\trow\n"))
            .collect::<String>()
    };
    let (loss, gain) = (
        b.join("benign_Loss_SV_GRCh38.sorted.bed"),
        b.join("benign_Gain_SV_GRCh38.sorted.bed"),
    );
    std::fs::write(&loss, rows(22, true)).unwrap();
    std::fs::write(&gain, rows(22, true)).unwrap();
    let whole = check_text(&g);
    assert!(whole.contains("common SVs added"), "{whole}");
    std::fs::write(&loss, rows(20, false)).unwrap();
    std::fs::write(&gain, rows(22, false)).unwrap();
    let cut = check_text(&g);
    assert!(!cut.contains("common SVs added"), "{cut}");
    assert!(
        cut.contains("AnnotSV benign set (step 5): cut short, benign_Loss_SV_GRCh38.sorted.bed has no row on chr21 chr22 chrX; benign_Gain_SV_GRCh38.sorted.bed has no row on chrX\n"),
        "{cut}"
    );
    assert!(
        cut.contains(&format!(
            "Remove {} and install it again: ./scripts/setup.sh --annotsv-data {}",
            a.display(),
            g.display()
        )),
        "{cut}"
    );
    let _ = std::fs::remove_dir_all(&g);
}

#[test]
fn an_empty_score_table_is_missing() {
    let g = scratch("empty-scores");
    let d = g.join("annotations");
    std::fs::create_dir_all(&d).unwrap();
    let tables = [
        "whole_genome_SNVs.tsv.gz",
        "gnomad.genomes.r4.0.indel.tsv.gz",
        "spliceai_scores.raw.snv.hg38.vcf.gz",
        "spliceai_scores.masked.indel.hg38.vcf.gz",
        "revel_grch38.tsv.gz",
        "AlphaMissense_hg38.tsv.gz",
    ];
    let fill = |body: &str| {
        for t in tables {
            std::fs::write(d.join(t), body).unwrap();
            std::fs::write(d.join(format!("{t}.tbi")), body).unwrap();
        }
        std::fs::write(d.join("gnomad_v4.1_constraint.tsv"), body).unwrap();
    };
    fill("x\n");
    let full = check_text(&g);
    assert!(
        full.contains("Annotation databases: all 7 present"),
        "{full}"
    );
    fill("");
    let empty = check_text(&g);
    assert!(
        empty.contains("Annotation databases not downloaded"),
        "{empty}"
    );
    // One empty index is enough.
    fill("x\n");
    std::fs::write(d.join("revel_grch38.tsv.gz.tbi"), "").unwrap();
    let one = check_text(&g);
    assert!(
        one.contains("Annotation databases: 6/7 present") && one.contains("Missing: REVEL"),
        "{one}"
    );
    let _ = std::fs::remove_dir_all(&g);
}
