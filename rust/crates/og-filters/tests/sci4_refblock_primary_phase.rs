//! A phased VCF keeps its phase when step 07 or PHARMCAT_PREPROCESS builds
//! PharmCAT's input from the companion gVCF.
//!
//! PharmCAT reads FORMAT/PS since 3.0. Two TPMT variants on one copy are
//! *1/*3A (intermediate metabolizer); on both copies they are *3B/*3C (poor
//! metabolizer). With a gVCF the input was built from the gVCF alone, so a
//! phased VCF's GT and PS never reached PharmCAT when the gVCF was
//! unphased. `og pgx refblock-fill --primary VCF` now copies the VCF's
//! phased GT and PS onto the gVCF call with the same alleles, and leaves
//! out a position where the two files call different alleles.
//! Synthetic records only.

use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

const CHILD: &str = "OG_SCI4_REFBLOCK_PRIMARY_CHILD";
const MARK: &str = "\u{1e}og-child\u{1e}";

/// PharmCAT's positions: TPMT *3C, *3B and *2 (one base each).
const POSITIONS: &str = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPharmCAT\n\
chr6\t18130687\trs1142345\tT\tC\t.\tPASS\tPX=TPMT\tGT\t0/0\n\
chr6\t18138997\trs1800460\tC\tT\t.\tPASS\tPX=TPMT\tGT\t0/0\n\
chr6\t18143724\trs1800462\tC\tG\t.\tPASS\tPX=TPMT\tGT\t0/0\n";

const HEADER: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
##contig=<ID=chr6,length=170805979>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

const PS_LINE: &str = "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n";

/// The gVCF over the three positions (unphased, as DeepVariant writes it)
/// and what `bcftools convert --gvcf2vcf | bcftools view --trim-alt-alleles`
/// makes of it.
fn gvcf(gt_3c: &str, gt_3b: &str) -> (String, String) {
    let records = format!(
        "{HEADER}chr6\t18130687\t.\tT\tC,<*>\t40\tPASS\t.\tGT:GQ\t{gt_3c}:40\n\
         chr6\t18138997\t.\tC\tT,<*>\t40\tPASS\t.\tGT:GQ\t{gt_3b}:40\n\
         chr6\t18143700\t.\tA\t<*>\t0\t.\tEND=18143750\tGT:GQ\t0/0:50\n"
    );
    let stream = format!(
        "{HEADER}chr6\t18130687\t.\tT\tC\t40\tPASS\t.\tGT:GQ\t{gt_3c}:40\n\
         chr6\t18138997\t.\tC\tT\t40\tPASS\t.\tGT:GQ\t{gt_3b}:40\n\
         chr6\t18143724\t.\tC\t.\t0\t.\t.\tGT:GQ\t0/0:50\n"
    );
    (records, stream)
}

/// The primary VCF: the two TPMT calls with `gt_3c` and `gt_3b`, and a PS
/// column when `ps`.
fn primary(gt_3c: &str, gt_3b: &str, ps: bool) -> String {
    let head = HEADER.split("#CHROM").next().unwrap();
    let (head, fmt, set) = if ps {
        (format!("{head}{PS_LINE}"), "GT:GQ:PS", ":18130000")
    } else {
        (head.to_owned(), "GT:GQ", "")
    };
    format!(
        "{head}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr6\t18130687\t.\tT\tC\t40\tPASS\t.\t{fmt}\t{gt_3c}:40{set}\n\
         chr6\t18138997\t.\tC\tT\t40\tPASS\t.\t{fmt}\t{gt_3b}:40{set}\n"
    )
}

#[test]
fn og_child() {
    let Some(argv) = std::env::var_os(CHILD) else {
        return;
    };
    let argv: Vec<String> = argv
        .to_string_lossy()
        .split('\u{1f}')
        .map(str::to_owned)
        .collect();
    print!("{MARK}");
    eprint!("{MARK}");
    let _ = std::io::stdout().flush();
    let code = og_filters::refblock::cli(&argv);
    let _ = std::io::stdout().flush();
    let _ = std::io::stderr().flush();
    std::process::exit(i32::from(code));
}

static RUNS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// The verb with `--primary` on the VCF `vcf` (none for `None`), `opts`
/// before it: exit code, stdout, stderr.
fn run(records: &str, stream: &str, vcf: Option<&str>, opts: &[&str]) -> (i32, String, String) {
    let (rc, out, err, _) = run_held(records, stream, vcf, opts);
    (rc, out, err)
}

/// [`run`], with `--held` beside `--primary`: also the held file's text.
fn run_held(
    records: &str,
    stream: &str,
    vcf: Option<&str>,
    opts: &[&str],
) -> (i32, String, String, String) {
    let n = RUNS.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("sci4-refblock-primary-{}-{n}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let path = |name: &str, text: &str| {
        let p = dir.join(name);
        fs::write(&p, text).unwrap();
        p.to_string_lossy().into_owned()
    };
    let mut argv: Vec<String> = opts.iter().map(|s| (*s).to_owned()).collect();
    let held = dir.join("held.tsv");
    if let Some(v) = vcf {
        argv.push("--primary".to_owned());
        argv.push(path("primary.vcf", v));
        argv.push("--held".to_owned());
        argv.push(held.to_string_lossy().into_owned());
    }
    argv.push(path("positions.vcf", POSITIONS));
    argv.push(path("records.vcf", records));
    let input = path("stdin.vcf", stream);
    let out = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "og_child",
            "--nocapture",
            "--test-threads=1",
            "-q",
        ])
        .env(CHILD, argv.join("\u{1f}"))
        .stdin(Stdio::from(File::open(input).unwrap()))
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap()
        .wait_with_output()
        .unwrap();
    let held = fs::read_to_string(&held).unwrap_or_default();
    let _ = fs::remove_dir_all(&dir);
    let after = |b: &[u8]| {
        let s = String::from_utf8_lossy(b);
        s.split_once(MARK)
            .map(|(_, rest)| rest.to_owned())
            .unwrap_or_else(|| panic!("the child never reached the verb: {s}"))
    };
    (
        out.status.code().unwrap_or(-1),
        after(&out.stdout),
        after(&out.stderr),
        held,
    )
}

/// FORMAT and the sample of the one record at `pos`, if any.
fn sample_at(out: &str, pos: u32) -> Option<(String, String)> {
    let found: Vec<Vec<&str>> = out
        .lines()
        .filter(|l| l.starts_with(&format!("chr6\t{pos}\t")))
        .map(|l| l.split('\t').collect())
        .collect();
    assert!(found.len() <= 1, "one record at most at {pos}: {found:?}");
    found.first().map(|c| (c[8].to_owned(), c[9].to_owned()))
}

fn pair(f: &str, s: &str) -> Option<(String, String)> {
    Some((f.to_owned(), s.to_owned()))
}

#[test]
fn red_first_a_trans_pair_keeps_its_phase_and_phase_set() {
    let (records, stream) = gvcf("0/1", "0/1");
    let (rc, out, err) = run(&records, &stream, Some(&primary("0|1", "1|0", true)), &[]);
    assert_eq!(rc, 0, "--primary is read and the run exits 0: {err}");
    assert_eq!(
        sample_at(&out, 18_130_687),
        pair("GT:GQ:PS", "0|1:40:18130000"),
        "TPMT *3C takes the VCF's phased GT and PS: {out}"
    );
    assert_eq!(
        sample_at(&out, 18_138_997),
        pair("GT:GQ:PS", "1|0:40:18130000"),
        "TPMT *3B on the other copy, same phase set: {out}"
    );
    assert_eq!(
        sample_at(&out, 18_143_724),
        pair("GT:GQ", "0/0:50"),
        "a reference block the VCF has no call at passes unchanged"
    );
    assert!(
        out.contains(PS_LINE) && out.find(PS_LINE) < out.find("#CHROM"),
        "the header declares PS before #CHROM: {out}"
    );
    assert!(
        err.contains("2 gVCF calls took the phase (GT and PS) of the VCF's matching call"),
        "stderr counts the phased calls: {err}"
    );
}

#[test]
fn a_cis_pair_stays_cis() {
    let (records, stream) = gvcf("0/1", "0/1");
    let (rc, out, _) = run(&records, &stream, Some(&primary("0|1", "0|1", true)), &[]);
    assert_eq!(rc, 0);
    assert_eq!(
        sample_at(&out, 18_130_687),
        pair("GT:GQ:PS", "0|1:40:18130000")
    );
    assert_eq!(
        sample_at(&out, 18_138_997),
        pair("GT:GQ:PS", "0|1:40:18130000")
    );
}

#[test]
fn an_unphased_vcf_changes_nothing() {
    let (records, stream) = gvcf("0/1", "0/1");
    let (rc, plain, _) = run(&records, &stream, None, &[]);
    assert_eq!(rc, 0);
    let (rc, out, err) = run(&records, &stream, Some(&primary("0/1", "1/0", false)), &[]);
    assert_eq!(rc, 0);
    assert_eq!(
        sample_at(&out, 18_130_687),
        sample_at(&plain, 18_130_687),
        "unphased: the gVCF's call passes as it is"
    );
    assert_eq!(sample_at(&out, 18_138_997), pair("GT:GQ", "0/1:40"));
    assert!(err.contains("0 gVCF calls took the phase"), "{err}");
}

#[test]
fn different_alleles_leave_the_position_missing() {
    // The VCF calls *3B homozygous where the gVCF calls it heterozygous,
    // and a variant at *2 where the gVCF has a reference block.
    let (records, stream) = gvcf("0/1", "0/1");
    let vcf =
        primary("0|1", "1|1", true) + "chr6\t18143724\t.\tC\tG\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n";
    let (rc, out, err) = run(&records, &stream, Some(&vcf), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_138_997),
        None,
        "1|1 in the VCF against 0/1 in the gVCF: left out"
    );
    assert_eq!(
        sample_at(&out, 18_143_724),
        None,
        "a VCF variant over a gVCF reference block: left out"
    );
    assert_eq!(
        sample_at(&out, 18_130_687),
        pair("GT:GQ:PS", "0|1:40:18130000"),
        "the position that agrees keeps its phase"
    );
    assert!(
        err.contains(
            "WARNING: the VCF and the gVCF call different alleles at 2 PharmCAT positions"
        ) && err.contains("TPMT chr6:18138997")
            && err.contains("TPMT chr6:18143724"),
        "stderr names both positions: {err}"
    );
}

#[test]
fn primary_needs_gvcf_input() {
    let (records, stream) = gvcf("0/1", "0/1");
    let (rc, _, err) = run(
        &records,
        &stream,
        Some(&primary("0|1", "1|0", true)),
        &["--input-kind", "vcf"],
    );
    assert_eq!(
        rc, 2,
        "--primary with --input-kind vcf is a usage error: {err}"
    );
}

#[test]
fn a_vcf_deletion_spanning_a_position_blocks_the_reference_fill() {
    // The VCF's deletion starts one base before TPMT *2 and removes it;
    // the gVCF has a reference block over *2.
    let (records, stream) = gvcf("0/1", "0/1");
    let deletion =
        primary("0|1", "1|0", true) + "chr6\t18143723\t.\tAC\tA\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n";
    let (rc, out, err) = run(&records, &stream, Some(&deletion), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_143_724),
        None,
        "a VCF deletion over *2 against a gVCF reference block: left out: {out}"
    );
    assert!(
        err.contains("TPMT chr6:18143724"),
        "stderr names the spanned position: {err}"
    );
    // A one-base change before *2 does not reach it.
    let snv =
        primary("0|1", "1|0", true) + "chr6\t18143723\t.\tA\tG\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n";
    let (rc, out, err) = run(&records, &stream, Some(&snv), &[]);
    assert_eq!(rc, 0, "{err}");
    assert!(
        sample_at(&out, 18_143_724).is_some_and(|(_, s)| s.starts_with("0/0")),
        "*2 stays reference beside a one-base change: {out}"
    );
    assert!(!err.contains("TPMT chr6:18143724"), "{err}");
}

#[test]
fn a_gvcf_phase_set_never_joins_the_vcf_phase_set() {
    // The gVCF phased *3B by itself, with the same PS number the VCF uses
    // for *3C. The two phasings are independent: the same number does not
    // put the two calls on one copy, so the gVCF's own phase is dropped.
    let head = HEADER.split("#CHROM").next().unwrap();
    let records = format!(
        "{head}{PS_LINE}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr6\t18130687\t.\tT\tC,<*>\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n\
         chr6\t18138997\t.\tC\tT,<*>\t40\tPASS\t.\tGT:GQ:PS\t1|0:40:18130000\n\
         chr6\t18143700\t.\tA\t<*>\t0\t.\tEND=18143750\tGT:GQ\t0/0:50\n"
    );
    let stream = format!(
        "{head}{PS_LINE}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr6\t18130687\t.\tT\tC\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n\
         chr6\t18138997\t.\tC\tT\t40\tPASS\t.\tGT:GQ:PS\t1|0:40:18130000\n\
         chr6\t18143724\t.\tC\t.\t0\t.\t.\tGT:GQ\t0/0:50\n"
    );
    // The VCF phases *3C only.
    let vcf = format!(
        "{head}{PS_LINE}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr6\t18130687\t.\tT\tC\t40\tPASS\t.\tGT:GQ:PS\t0|1:40:18130000\n"
    );
    let (rc, out, err) = run(&records, &stream, Some(&vcf), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_130_687),
        pair("GT:GQ:PS", "0|1:40:18130000"),
        "*3C takes the VCF's phase: {out}"
    );
    assert_eq!(
        sample_at(&out, 18_138_997),
        pair("GT:GQ:PS", "1/0:40:."),
        "*3B keeps its call, unphased, with no phase set: {out}"
    );
    assert!(
        err.contains("1 gVCF calls lost their own phase"),
        "stderr counts the unphased calls: {err}"
    );
    // Without --primary the gVCF's own phase stays.
    let (rc, out, _) = run(&records, &stream, None, &[]);
    assert_eq!(rc, 0);
    assert_eq!(
        sample_at(&out, 18_138_997),
        pair("GT:GQ:PS", "1|0:40:18130000")
    );
}

/// The VCF's records at *3C (matching the gVCF, phased) and `extra`.
fn vcf_with(extra: &str) -> String {
    let head = HEADER.split("#CHROM").next().unwrap();
    format!(
        "{head}{PS_LINE}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr6\t18130687\t.\tT\tC\t40\tPASS\t.\tGT:GQ:PS\t0|1:40:18130000\n{extra}"
    )
}

#[test]
fn another_ref_representation_is_compared_by_the_change_it_makes() {
    let (records, stream) = gvcf("0/1", "0/1");
    // The VCF writes an MNV at *3B where the gVCF calls the SNV C>T: not
    // the same change, so *3B is left out and the held file says so.
    let mnv = vcf_with("chr6\t18138997\t.\tCA\tTG\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n");
    let (rc, out, err, held) = run_held(&records, &stream, Some(&mnv), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_138_997),
        None,
        "an SNV against an MNV at one position: left out: {out}"
    );
    assert_eq!(
        held,
        fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/fixtures/pgx/refblock_held_tpmt.tsv"
        ))
        .unwrap(),
        "the held file names the position and why (the fixture og pgx cpic-report reads)"
    );
    // The same SNV written with a longer REF is the gVCF's call.
    let long = vcf_with("chr6\t18138997\t.\tCA\tTA\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n");
    let (rc, out, err, held) = run_held(&records, &stream, Some(&long), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_138_997),
        pair("GT:GQ", "0/1:40"),
        "C>T written as CA>TA is the same change: kept: {out}"
    );
    assert_eq!(held, "#chrom\tpos\tgene\treason\n", "nothing held");
}

#[test]
fn a_gvcf_snv_under_an_earlier_vcf_deletion_is_left_out() {
    let (records, stream) = gvcf("0/1", "0/1");
    // The VCF's deletion starts one base before *3B and covers it; the VCF
    // has no call at *3B, where the gVCF calls the SNV.
    let deletion = vcf_with("chr6\t18138996\t.\tGC\tG\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n");
    let (rc, out, err, held) = run_held(&records, &stream, Some(&deletion), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_138_997),
        None,
        "a gVCF SNV the VCF's deletion covers: left out: {out}"
    );
    assert!(err.contains("TPMT chr6:18138997"), "stderr names it: {err}");
    assert!(held.contains("chr6\t18138997\tTPMT\t"), "{held}");
    // With the same SNV in the VCF too (the deletion on the other copy),
    // the files agree at *3B.
    let both = vcf_with(
        "chr6\t18138996\t.\tGC\tG\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n\
         chr6\t18138997\t.\tC\tT\t40\tPASS\t.\tGT:GQ:PS\t0/1:40:.\n",
    );
    let (rc, out, err, held) = run_held(&records, &stream, Some(&both), &[]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(
        sample_at(&out, 18_138_997),
        pair("GT:GQ", "0/1:40"),
        "the VCF calls the same SNV: kept: {out}"
    );
    assert!(!held.contains("18138997"), "{held}");
}
