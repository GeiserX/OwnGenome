//! A VCF genotype belongs to the sample named over its column. The lookup
//! reads the first sample column only, so a joint VCF with the asked-for
//! person in a later column would answer with another person's genotype
//! under their name. The lookup refuses a genotype or annotation file with
//! more than one sample column, plain, streamed or read through an index.

use std::fs::{self, File};
use std::io::Write;
use std::num::NonZero;
use std::path::{Path, PathBuf};

fn input(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/inputs/lookup")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

/// Runs `og lookup query chr20:100` with `extra` inputs: exit code,
/// stdout, stderr.
fn lookup(extra: &[&str]) -> (u8, String, String) {
    let mut args: Vec<String> = [
        "query",
        "--sites",
        &input("sites.tsv.gz"),
        "--genes",
        &input("gencode.v50.basic.genes.gtf"),
        "--table",
        &input("traits.tsv"),
    ]
    .map(String::from)
    .to_vec();
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    args.extend(["--".to_owned(), "chr20:100".to_owned()]);
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = og_lookup::cli(&args, &mut out, &mut err);
    (
        rc,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

/// A VCF with `samples` and one record at chr20:100 carrying `gts`.
fn vcf(samples: &[&str], gts: &[&str]) -> String {
    format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr20>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\nchr20\t100\t.\tA\tT\t30\tPASS\t.\tGT:GQ\t{}\n",
        samples.join("\t"),
        gts.iter()
            .map(|g| format!("{g}:30"))
            .collect::<Vec<_>>()
            .join("\t"),
    )
}

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn bgzip_and_index(path: &Path, text: &str) {
    let mut w =
        og_io::bgzf::Writer::new(File::create(path).unwrap(), NonZero::<usize>::MIN).unwrap();
    w.write_all(text.as_bytes()).unwrap();
    w.finish().unwrap();
    let built = og_io::tabix_write::build(File::open(path).unwrap()).unwrap();
    let mut tbi = path.as_os_str().to_owned();
    tbi.push(".tbi");
    built.write_tbi(Path::new(&tbi), true).unwrap();
}

fn refused(rc: u8, out: &str, err: &str) {
    assert_ne!(rc, 0, "{out}{err}");
    assert!(!out.contains("genotype: "), "{out}");
    assert!(err.contains("2 samples (SYNTH_A, SYNTH_B)"), "{err}");
    assert!(err.contains("one sample"), "{err}");
}

#[test]
fn a_two_sample_genotype_file_is_refused_plain_or_indexed() {
    let d = dir("rv_lookup_one_sample_gvcf");
    // The first person is homozygous reference, the second heterozygous:
    // the answer must never be the first column's genotype under any name.
    let text = vcf(&["SYNTH_A", "SYNTH_B"], &["0/0", "0/1"]);
    let plain = d.join("two.vcf");
    fs::write(&plain, &text).unwrap();
    let (rc, out, err) = lookup(&["--gvcf", plain.to_str().unwrap()]);
    refused(rc, &out, &err);

    let indexed = d.join("two.vcf.gz");
    bgzip_and_index(&indexed, &text);
    let (rc, out, err) = lookup(&["--gvcf", indexed.to_str().unwrap()]);
    refused(rc, &out, &err);
}

#[test]
fn a_two_sample_annotation_file_is_refused() {
    let d = dir("rv_lookup_one_sample_ann");
    let one = d.join("one.vcf");
    fs::write(&one, vcf(&["SYNTH_B"], &["0/1"])).unwrap();
    let two = d.join("two.vcf");
    fs::write(&two, vcf(&["SYNTH_A", "SYNTH_B"], &["0/0", "0/1"])).unwrap();
    let (rc, out, err) = lookup(&[
        "--gvcf",
        one.to_str().unwrap(),
        "--annotated",
        two.to_str().unwrap(),
    ]);
    refused(rc, &out, &err);
}

#[test]
fn a_one_sample_file_still_answers() {
    let d = dir("rv_lookup_one_sample_ok");
    let one = d.join("one.vcf");
    fs::write(&one, vcf(&["SYNTH_B"], &["0/1"])).unwrap();
    let (rc, out, err) = lookup(&["--gvcf", one.to_str().unwrap()]);
    assert_eq!(rc, 0, "{out}{err}");
    assert!(
        out.contains("genotype: A/T (heterozygous; REF A, ALT T)"),
        "{out}"
    );
}

/// Two single-sample files of different people pass the one-sample rule
/// one by one; together they would print one person's genotype beside the
/// other's annotation. The lookup refuses them. The same sample in both,
/// under a vendor id of its own, still answers.
#[test]
fn genotype_and_annotation_files_of_different_samples_are_refused() {
    let d = dir("rv_lookup_one_sample_pair");
    let a = d.join("a.vcf");
    fs::write(&a, vcf(&["SYNTH_A"], &["0/0"])).unwrap();
    let b = d.join("b.vcf");
    fs::write(&b, vcf(&["SYNTH_B"], &["1/1"])).unwrap();
    let (rc, out, err) = lookup(&[
        "--gvcf",
        a.to_str().unwrap(),
        "--annotated",
        b.to_str().unwrap(),
    ]);
    assert_ne!(rc, 0, "{out}{err}");
    assert!(!out.contains("genotype: "), "{out}");
    assert!(!out.contains("variant: "), "{out}");
    assert!(
        err.contains("holds sample SYNTH_A but") && err.contains("holds sample SYNTH_B"),
        "{err}"
    );

    let b_too = d.join("b_ann.vcf");
    fs::write(&b_too, vcf(&["SYNTH_B"], &["1/1"])).unwrap();
    let (rc, out, err) = lookup(&[
        "--gvcf",
        b.to_str().unwrap(),
        "--annotated",
        b_too.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "{out}{err}");
    assert!(out.contains("genotype: T/T"), "{out}");
}
