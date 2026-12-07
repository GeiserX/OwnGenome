//! og setup reads numbers the way awk's `$x + 0` does in five places: the
//! gnomAD-SV filter (annotation), plink2's memory and the archaic exclusion
//! list (panels), and the locus checks, jellyfish hash size and panel
//! regions (tools). These tests pin what each caller does with the fields it
//! can meet, so the callers can share one parser without changing output.
//!
//! What each caller can meet:
//! - plink_mem_mb: the second field of /proc/meminfo's MemTotal line, which
//!   the kernel writes as whole kB.
//! - archaic_exclude: POS of a 1000 Genomes indel, from `bcftools query`.
//! - bad_locus, jellyfish_size, panel_regions: .fai lengths and BED starts
//!   and ends (bad_locus refuses a start or end that is not whole digits).
//! - gnomad_sv_filter: AN, AF and N_HOMALT of gnomAD-SV, where AF can be
//!   written with an exponent (tests/annotation.rs checks it against awk).

use og_setup::install::annotation;
use og_setup::install::panels::{archaic_exclude, plink_mem_mb};
use og_setup::install::tools::{bad_locus, jellyfish_size, panel_regions};

/// The shared reading, on every form a caller above can meet and the edge
/// cases around them: leading blanks, a sign, a decimal point, an exponent,
/// trailing text, and fields with no number at all.
#[test]
fn awk_reads_the_leading_number_of_a_field() {
    let cases: &[(&str, f64)] = &[
        ("16318424", 16_318_424.0),
        ("248956422", 248_956_422.0),
        ("00012", 12.0),
        ("  7", 7.0),
        ("\t7", 7.0),
        ("+5", 5.0),
        ("-5", -5.0),
        ("0.001", 0.001),
        (".5", 0.5),
        ("5.", 5.0),
        ("1.2e-05", 1.2e-05),
        ("4E2", 400.0),
        ("1e", 1.0),
        ("1e+", 1.0),
        ("12ab", 12.0),
        ("1e3x", 1000.0),
        ("5 kB", 5.0),
        ("", 0.0),
        (".", 0.0),
        ("-", 0.0),
        ("+.", 0.0),
        ("abc", 0.0),
        ("0x10", 0.0),
        ("inf", 0.0),
        ("nan", 0.0),
    ];
    for &(field, want) in cases {
        assert_eq!(annotation::awk_number(field.as_bytes()), want, "'{field}'");
    }
}

#[test]
fn plink_memory_comes_from_the_memtotal_kb() {
    let meminfo = |kb: &str| format!("MemFree:  1 kB\nMemTotal:       {kb} kB\nSwapTotal: 2 kB\n");
    // Three quarters of the kB, in MB, rounded down.
    assert_eq!(plink_mem_mb(Some(&meminfo("8000000")), None), "5859");
    assert_eq!(plink_mem_mb(Some(&meminfo("4096")), None), "3");
    // At most 8000.
    assert_eq!(plink_mem_mb(Some(&meminfo("16318424")), None), "8000");
    // A field with no number reads 0, a number with text after it its number.
    assert_eq!(plink_mem_mb(Some(&meminfo("abc")), None), "0");
    assert_eq!(plink_mem_mb(Some(&meminfo("4096kB")), None), "3");
    assert_eq!(plink_mem_mb(Some("MemTotal:\n"), None), "0");
    // Only blanks and tabs come before the number: a carriage return or a
    // form feed leaves no number to read.
    assert_eq!(plink_mem_mb(Some(&meminfo("\r4096")), None), "0");
    assert_eq!(plink_mem_mb(Some(&meminfo("\x0c4096")), None), "0");
    // No MemTotal line, or two: 8000.
    assert_eq!(plink_mem_mb(Some("MemFree: 1 kB\n"), None), "8000");
    assert_eq!(
        plink_mem_mb(Some("MemTotal: 4096 kB\nMemTotal: 4096 kB\n"), None),
        "8000"
    );
    // macOS: hw.memsize in bytes; 16 GiB when it does not answer.
    assert_eq!(plink_mem_mb(None, Some("4294967296\n")), "3072");
    assert_eq!(plink_mem_mb(None, None), "8000");
}

#[test]
fn archaic_indels_are_widened_from_their_position() {
    let segdups = "585\tchr20\t1000\t2000\tx\n585\tchr21\t1\t2\tx\n";
    let indels = "100\tA\tAT\n7\tACG\tA,AC\n12ab\tA\tAT\n\tA\tAT\nx\tA\tAT\n\r100\tA\tAT\n";
    let got = String::from_utf8(archaic_exclude(segdups, indels, "20")).unwrap();
    // "\r100" reads 0: only blanks and tabs come before the number.
    assert_eq!(
        got,
        "20\t0\t7\n\
         20\t0\t7\n\
         20\t0\t7\n\
         20\t1\t15\n\
         20\t6\t19\n\
         20\t94\t107\n\
         20\t1000\t2000\n"
    );
}

#[test]
fn locus_checks_read_fai_lengths_and_bed_coordinates() {
    let fai = "chr1\t1000\t6\t60\t61\nchr2\t500\t1100\t60\t61\n";
    assert_eq!(bad_locus(fai, "chr1\t10\t1000\tA\n", "l.bed"), None);
    assert_eq!(
        bad_locus(fai, "chr1\t10\t1001\tA\n", "l.bed").as_deref(),
        Some("l.bed:1")
    );
    assert_eq!(
        bad_locus(fai, "chr2\t10\t20\tA\nchr2\t30\t30\tB\n", "l.bed").as_deref(),
        Some("l.bed:2")
    );
    // A length with text after it reads as its leading number.
    assert_eq!(
        bad_locus("chr1\t100x\n", "chr1\t1\t100\tA\n", "l.bed"),
        None
    );
    assert_eq!(
        bad_locus("chr1\tx\n", "chr1\t1\t100\tA\n", "l.bed").as_deref(),
        Some("l.bed:1")
    );
    // Blanks before a length are skipped, but a carriage return, a
    // vertical tab or a form feed is not: such a length reads 0.
    assert_eq!(
        bad_locus("chr1\t 100\n", "chr1\t1\t100\tA\n", "l.bed"),
        None
    );
    for fai in ["chr1\t\r100\n", "chr1\t\x0b100\n", "chr1\t\x0c100\n"] {
        assert_eq!(
            bad_locus(fai, "chr1\t1\t100\tA\n", "l.bed").as_deref(),
            Some("l.bed:1"),
            "{fai:?}"
        );
    }
}

#[test]
fn the_jellyfish_size_sums_the_fai_lengths() {
    assert_eq!(
        jellyfish_size("chr1\t248956422\t6\t60\t61\nchr2\t242193529\t1\t60\t61\n"),
        "491149951"
    );
    assert_eq!(
        jellyfish_size("chr1\t1000\nchr2\t12ab\nchr3\tx\n"),
        "10000000"
    );
    assert_eq!(jellyfish_size(""), "10000000");
}

#[test]
fn panel_regions_pad_each_locus_by_250_kb() {
    let kept = |rows: &[&str]| rows.iter().map(|r| (*r).to_owned()).collect::<Vec<_>>();
    assert_eq!(
        panel_regions(&kept(&["chr6\t29000000\t29100000\tHLA"])),
        "chr6:28750001-29350000 "
    );
    assert_eq!(
        panel_regions(&kept(&["chr1\t1000\t2000\tA", "chr1\t300000\t400000\tB"])),
        "chr1:1-650000 "
    );
}
