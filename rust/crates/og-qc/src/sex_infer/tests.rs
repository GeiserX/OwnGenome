//! Synthetic VCFs only: invented positions and genotypes, no real sample.

use super::*;

/// A VCF of the given records: (chrom, pos, ref, alt, filter, gt).
fn vcf(name: &str, recs: &[(&str, i64, &str, &str, &str, &str)]) -> String {
    let dir = std::env::temp_dir().join(format!("og-sex-infer-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("s.vcf");
    let mut t = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    for (c, p, r, a, f, gt) in recs {
        t.push_str(&format!(
            "{c}\t{p}\t.\t{r}\t{a}\t30\t{f}\t.\tGT:AD\t{gt}:10,10\n"
        ));
    }
    std::fs::write(&path, t).unwrap();
    path.to_string_lossy().into_owned()
}

/// `n` records on chrX's single-copy part with genotype `gt`, from `start`.
fn x(
    n: usize,
    start: i64,
    gt: &'static str,
) -> Vec<(
    &'static str,
    i64,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
)> {
    (0..n as i64)
        .map(|i| ("chrX", start + i * 1000, "A", "G", "PASS", gt))
        .collect()
}

/// `n` calls on chrY's single-copy part (inside 11,674,123-13,984,473).
fn y(
    n: usize,
    gt: &'static str,
) -> Vec<(
    &'static str,
    i64,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
)> {
    (0..n as i64)
        .map(|i| ("chrY", 12_000_000 + i * 1000, "C", "T", "PASS", gt))
        .collect()
}

fn run(
    name: &str,
    recs: Vec<(&str, i64, &str, &str, &str, &str)>,
    declared: Option<Sex>,
) -> Vec<(&'static str, String)> {
    let path = vcf(name, &recs);
    let c = counts(&path).unwrap();
    table(declared, &c)
}

fn get<'a>(rows: &'a [(&'static str, String)], key: &str) -> &'a str {
    rows.iter()
        .find(|(k, _)| *k == key)
        .map(|(_, v)| v.as_str())
        .unwrap()
}

/// One X (haploid and homozygous calls, two stray hets) and a Y.
fn xy() -> Vec<(
    &'static str,
    i64,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
)> {
    let mut r = x(150, 10_000_000, "1/1");
    r.extend(x(50, 20_000_000, "1"));
    r.extend(x(2, 30_000_000, "0/1"));
    r.extend(y(80, "1"));
    r
}

/// Two X: hets and homozygous calls in a female's proportions, no Y.
fn xx() -> Vec<(
    &'static str,
    i64,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
)> {
    let mut r = x(120, 10_000_000, "0/1");
    r.extend(x(100, 20_000_000, "1/1"));
    r
}

#[test]
fn clear_xy_is_male() {
    let rows = run("xy", xy(), None);
    assert_eq!(get(&rows, "inferred_sex"), "male", "{rows:?}");
    assert_eq!(get(&rows, "sex"), "male");
    assert_eq!(get(&rows, "sex_from"), "inferred");
    assert_eq!(get(&rows, "x_hom_alt"), "200");
    assert_eq!(get(&rows, "x_het"), "2");
    assert_eq!(get(&rows, "y_calls"), "80");
    assert!(get(&rows, "sex_note").starts_with("male, inferred from the genome"));
}

#[test]
fn clear_xx_is_female() {
    let rows = run("xx", xx(), None);
    assert_eq!(get(&rows, "inferred_sex"), "female", "{rows:?}");
    assert_eq!(get(&rows, "sex"), "female");
    assert_eq!(get(&rows, "sex_from"), "inferred");
}

#[test]
fn ambiguous_chrx_is_unknown() {
    // het/hom-ALT 0.3: between somalier's 0.05 and 0.4
    let mut r = x(60, 10_000_000, "0/1");
    r.extend(x(200, 20_000_000, "1/1"));
    let rows = run("mid", r, None);
    assert_eq!(get(&rows, "inferred_sex"), "unknown", "{rows:?}");
    assert_eq!(get(&rows, "sex"), "");
    assert_eq!(get(&rows, "sex_from"), "unknown");
    assert!(get(&rows, "sex_note").starts_with(SEX_UNKNOWN), "{rows:?}");
}

#[test]
fn too_few_chrx_calls_is_unknown() {
    let mut r = x(10, 10_000_000, "1/1");
    r.extend(y(80, "1"));
    let rows = run("thin", r, None);
    assert_eq!(get(&rows, "inferred_sex"), "unknown", "{rows:?}");
    assert!(get(&rows, "sex_note").contains("only 10 non-reference calls"));
}

#[test]
fn one_x_without_y_is_unknown() {
    // 45,X, or a VCF that left chrY out
    let rows = run("x0", x(200, 10_000_000, "1/1"), None);
    assert_eq!(get(&rows, "inferred_sex"), "unknown", "{rows:?}");
    assert!(get(&rows, "sex_note").contains("45,X"));
}

#[test]
fn two_x_with_y_is_unknown() {
    // 47,XXY or a mixed sample
    let mut r = xx();
    r.extend(y(80, "1"));
    let rows = run("xxy", r, None);
    assert_eq!(get(&rows, "inferred_sex"), "unknown", "{rows:?}");
    assert!(get(&rows, "sex_note").contains("47,XXY"));
}

#[test]
fn par_filtered_and_indel_calls_do_not_count() {
    // Hets in PAR1 (a man has two copies there), a filtered het, and an
    // indel het on the single-copy part: none of them is read.
    let mut r = xy();
    r.extend((0..100).map(|i| ("chrX", 100_000 + i * 1000, "A", "G", "PASS", "0/1")));
    r.extend(
        x(50, 40_000_000, "0/1")
            .into_iter()
            .map(|(c, p, a, b, _, g)| (c, p, a, b, "LowQual", g)),
    );
    r.extend((0..50).map(|i| ("chrX", 50_000_000 + i * 1000, "AT", "A", "PASS", "0/1")));
    let rows = run("par", r, None);
    assert_eq!(get(&rows, "inferred_sex"), "male", "{rows:?}");
    assert_eq!(get(&rows, "x_het"), "2");
}

#[test]
fn declared_against_inferred() {
    let rows = run("mismatch", xy(), Some(Sex::Female));
    assert_eq!(
        get(&rows, "sex"),
        "female",
        "the declared sex is the one used"
    );
    assert_eq!(get(&rows, "sex_from"), "declared");
    assert_eq!(get(&rows, "sex_check"), "mismatch");
    assert!(get(&rows, "sex_note").starts_with("declared female, but the genome reads as male"));
    let rows = run("agree", xx(), Some(Sex::Female));
    assert_eq!(get(&rows, "sex_check"), "ok");
    let rows = run("unconfirmed", x(200, 10_000_000, "1/1"), Some(Sex::Male));
    assert_eq!(get(&rows, "sex"), "male");
    assert_eq!(get(&rows, "sex_check"), "not_checked");
}

#[test]
fn somalier_thresholds() {
    assert_eq!(x_rule(11.0, 0.0, 11.0), Some(Sex::Male));
    assert_eq!(x_rule(10.0, 0.0, 10.0), None);
    assert_eq!(x_rule(100.0, 4.0, 96.0), Some(Sex::Male));
    assert_eq!(x_rule(100.0, 5.0, 100.0), None);
    assert_eq!(x_rule(100.0, 41.0, 100.0), Some(Sex::Female));
    assert_eq!(x_rule(100.0, 40.0, 100.0), None);
    assert_eq!(x_rule(100.0, 20.0, 0.0), Some(Sex::Female));
}

/// Counts of a VCF written as `header` lines (after `##fileformat`, before
/// `#CHROM`) and `body` lines, with sample columns `samples`.
fn raw(name: &str, header: &[&str], samples: &str, body: &[String]) -> Counts {
    let dir = std::env::temp_dir().join(format!("og-sex-infer-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("s.vcf");
    let mut t = String::from("##fileformat=VCFv4.2\n");
    for h in header {
        t.push_str(h);
        t.push('\n');
    }
    t.push_str(&format!(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
    ));
    for l in body {
        t.push_str(l);
        t.push('\n');
    }
    std::fs::write(&path, t).unwrap();
    counts(path.to_str().unwrap()).unwrap()
}

/// `n` lines `chrom pos . ref alt 30 PASS info GT sample` from `start`.
fn lines_of(
    n: i64,
    chrom: &str,
    start: i64,
    r: &str,
    a: &str,
    info: &str,
    sample: &str,
) -> Vec<String> {
    (0..n)
        .map(|i| {
            format!(
                "{chrom}\t{}\t.\t{r}\t{a}\t30\tPASS\t{info}\tGT\t{sample}",
                start + i * 1000
            )
        })
        .collect()
}

const CONTIGS: [&str; 2] = [
    "##contig=<ID=chrX,length=156040895>",
    "##contig=<ID=chrY,length=57227415>",
];

#[test]
fn hom_ref_rows_on_chry_do_not_make_a_man() {
    // 45,X: 200 hom-ALT on chrX, 20 `0/0` rows on chrY (a chip or a
    // joint-called VCF writes them): still unknown, never male.
    let mut b = lines_of(200, "chrX", 10_000_000, "A", "G", ".", "1/1");
    b.extend(lines_of(20, "chrY", 12_000_000, "C", "T", ".", "0/0"));
    let c = raw("x0-homref-y", &CONTIGS, "S", &b);
    assert_eq!(c.y_calls, 0, "{c:?}");
    assert_eq!(infer(&c).0, None);
}

#[test]
fn hom_ref_rows_on_chry_do_not_unmake_a_woman() {
    let mut b = lines_of(120, "chrX", 10_000_000, "A", "G", ".", "0/1");
    b.extend(lines_of(100, "chrX", 20_000_000, "A", "G", ".", "1/1"));
    b.extend(lines_of(6, "chrY", 12_000_000, "C", "T", ".", "0/0"));
    let c = raw("xx-homref-y", &CONTIGS, "S", &b);
    assert_eq!(c.y_calls, 0, "{c:?}");
    assert_eq!(infer(&c).0, Some(Sex::Female));
}

#[test]
fn hom_ref_rows_on_chrx_do_not_meet_the_minimum() {
    // 10 `0/0` rows (ALT `.` and ALT G) and one het: one real call.
    let mut b = lines_of(5, "chrX", 10_000_000, "A", ".", ".", "0/0");
    b.extend(lines_of(5, "chrX", 20_000_000, "A", "G", ".", "0/0"));
    b.extend(lines_of(1, "chrX", 30_000_000, "A", "G", ".", "0/1"));
    let c = raw("sparse-x", &CONTIGS, "S", &b);
    assert_eq!((c.x_sites, c.x_het, c.x_hom_alt), (1, 1, 0), "{c:?}");
    assert_eq!(infer(&c).0, None);
}

#[test]
fn a_gvcf_reads_as_its_variant_calls() {
    // A female gVCF: hets with `<NON_REF>` beside the ALT, reference
    // blocks (END=, ALT `<NON_REF>` or `<*>`) on chrX and chrY.
    let mut b = lines_of(120, "chrX", 10_000_000, "A", "G,<NON_REF>", ".", "0/1");
    b.extend(lines_of(100, "chrX", 20_000_000, "A", "G,<*>", ".", "1/1"));
    b.extend(lines_of(
        300,
        "chrX",
        40_000_000,
        "A",
        "<NON_REF>",
        "END=40000500",
        "0/0",
    ));
    b.extend(lines_of(
        300,
        "chrY",
        12_000_000,
        "C",
        "<*>",
        "END=12000500",
        "0/0",
    ));
    // A call on the symbolic allele itself is unreadable, not a het.
    b.extend(lines_of(
        50,
        "chrX",
        50_000_000,
        "A",
        "G,<NON_REF>",
        ".",
        "0/2",
    ));
    let c = raw("gvcf", &CONTIGS, "S", &b);
    assert_eq!((c.x_het, c.x_hom_alt, c.y_calls), (120, 100, 0), "{c:?}");
    assert_eq!(infer(&c).0, Some(Sex::Female));
    // A male gVCF: hom-ALT chrX, ALT-carrying chrY calls, blocks everywhere.
    let mut b = lines_of(200, "chrX", 10_000_000, "A", "G,<NON_REF>", ".", "1/1");
    b.extend(lines_of(
        300,
        "chrX",
        40_000_000,
        "A",
        "<NON_REF>",
        "END=40000500",
        "0/0",
    ));
    b.extend(lines_of(
        40,
        "chrY",
        12_000_000,
        "C",
        "T,<NON_REF>",
        ".",
        "1",
    ));
    b.extend(lines_of(
        300,
        "chrY",
        13_000_000,
        "C",
        "<NON_REF>",
        "END=13000500",
        "0",
    ));
    let c = raw("gvcf-m", &CONTIGS, "S", &b);
    assert_eq!((c.x_hom_alt, c.y_calls), (200, 40), "{c:?}");
    assert_eq!(infer(&c).0, Some(Sex::Male));
}

#[test]
fn only_the_first_sample_of_a_gt_only_vcf_is_read() {
    // FORMAT=GT, two samples: the first is a man, the second a woman.
    let mut b = lines_of(200, "chrX", 10_000_000, "A", "G", ".", "1/1\t0/1");
    b.extend(lines_of(40, "chrY", 12_000_000, "C", "T", ".", "1\t0/0"));
    let c = raw("two-samples", &CONTIGS, "S1\tS2", &b);
    assert_eq!((c.x_het, c.x_hom_alt, c.y_calls), (0, 200, 40), "{c:?}");
    assert_eq!(infer(&c).0, Some(Sex::Male));
}

#[test]
fn multiallelic_snvs_on_chrx_count() {
    let mut b = lines_of(120, "chrX", 10_000_000, "A", "C,G", ".", "1/2");
    b.extend(lines_of(100, "chrX", 20_000_000, "A", "C,G", ".", "2/2"));
    // A spanning deletion (`*`) or an indel allele makes it no SNV.
    b.extend(lines_of(50, "chrX", 30_000_000, "A", "C,*", ".", "0/1"));
    b.extend(lines_of(50, "chrX", 40_000_000, "A", "C,AT", ".", "0/1"));
    let c = raw("multi", &CONTIGS, "S", &b);
    assert_eq!((c.x_het, c.x_hom_alt), (120, 100), "{c:?}");
    assert_eq!(infer(&c).0, Some(Sex::Female));
}

#[test]
fn bare_contig_names_are_read() {
    let mut b = lines_of(200, "X", 10_000_000, "A", "G", ".", "1/1");
    b.extend(lines_of(40, "Y", 12_000_000, "C", "T", ".", "1"));
    let c = raw(
        "bare",
        &[
            "##contig=<ID=X,length=156040895>",
            "##contig=<ID=Y,length=57227415>",
        ],
        "S",
        &b,
    );
    assert_eq!((c.x_hom_alt, c.y_calls), (200, 40), "{c:?}");
    assert!(c.y_in_header);
    assert_eq!(infer(&c).0, Some(Sex::Male));
}

#[test]
fn two_x_without_chry_in_the_header_is_female_with_the_xxy_caveat() {
    let mut b = lines_of(120, "chrX", 10_000_000, "A", "G", ".", "0/1");
    b.extend(lines_of(100, "chrX", 20_000_000, "A", "G", ".", "1/1"));
    let c = raw(
        "no-y-contig",
        &["##contig=<ID=chrX,length=156040895>"],
        "S",
        &b,
    );
    assert!(!c.y_in_header);
    let (sex, why) = infer(&c);
    assert_eq!(sex, Some(Sex::Female));
    assert!(why.contains("47,XXY cannot be ruled out"), "{why}");
    let rows = table(None, &c);
    assert_eq!(get(&rows, "y_in_header"), "no");
    assert!(get(&rows, "sex_note").contains("47,XXY cannot be ruled out"));
    // With chrY in the header and no calls there: female, no caveat.
    let c = raw("y-contig", &CONTIGS, "S", &b);
    assert!(c.y_in_header);
    let (sex, why) = infer(&c);
    assert_eq!(sex, Some(Sex::Female));
    assert!(!why.contains("47,XXY"), "{why}");
}

/// A `.ped` with these columns and one row, as goleft indexcov writes it.
fn ped_file(name: &str, cols: &[&str], vals: &[String]) -> Coverage {
    let dir = std::env::temp_dir().join(format!("og-sex-infer-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("indexcov-indexcov.ped");
    std::fs::write(
        &path,
        format!("#{}\n{}\n", cols.join("\t"), vals.join("\t")),
    )
    .unwrap();
    coverage(path.to_str().unwrap()).unwrap()
}

/// goleft indexcov's `.ped` for one sample, as goleft 0.2.6 writes it: its
/// `sex` column is `int(0.5 + CNchrX)`, `bins.lo` (below 0.15 of the
/// median) is part of `bins.out`, and `p.out` is out over in.
fn ped_bins(name: &str, x: &str, y: &str, out: u64, lo: u64, inside: u64) -> Coverage {
    let goleft_sex = x.parse::<f64>().map_or(-9, |v| (0.5 + v) as i64);
    let cols = [
        "family_id",
        "sample_id",
        "paternal_id",
        "maternal_id",
        "sex",
        "phenotype",
        "CNchrX",
        "CNchrY",
        "bins.out",
        "bins.lo",
        "bins.hi",
        "bins.in",
        "slope",
        "p.out",
        "PC1",
    ];
    let vals = [
        "unknown".to_owned(),
        "S".into(),
        "-9".into(),
        "-9".into(),
        goleft_sex.to_string(),
        "-9".into(),
        x.into(),
        y.into(),
        out.to_string(),
        lo.to_string(),
        (out - lo).to_string(),
        inside.to_string(),
        "0.950".into(),
        format!("{:.2}", out as f64 / inside.max(1) as f64),
        "0.00".into(),
    ];
    ped_file(name, &cols, &vals)
}

fn ped(name: &str, x: &str, y: &str, bins_out: u64, bins_in: u64) -> Coverage {
    ped_bins(name, x, y, bins_out, bins_out / 2, bins_in)
}

/// A whole genome on GRCh38 (invented numbers of the usual size): goleft counts about 175,400 autosome bins of
/// 16 kb, about 4.5% of them below 0.15 of the median (the assembly's gaps
/// and the acrocentric arms), and about one in ten off the median.
fn wgs(name: &str, x: &str, y: &str) -> Coverage {
    ped_bins(name, x, y, 17_000, 7_800, 158_400)
}

#[test]
fn a_bam_without_a_sex_takes_its_copy_numbers() {
    let c = wgs("bam-m", "1.01", "0.98");
    let rows = coverage_table(None, Some(&c), "");
    assert_eq!(get(&rows, "sex"), "male", "{rows:?}");
    assert_eq!(get(&rows, "sex_from"), "inferred");
    assert_eq!(get(&rows, "sex_evidence"), "bam_index");
    assert_eq!(get(&rows, "cn_x"), "1.01");
    assert_eq!(get(&rows, "bins_in"), "158400");
    assert!(
        get(&rows, "sex_note").starts_with(
            "male, inferred from the genome because none was given (goleft indexcov, from the BAM index: CNchrX 1.01, CNchrY 0.98)"
        ),
        "{rows:?}"
    );
    let c = wgs("bam-f", "1.96", "0.04");
    assert_eq!(coverage_call(&c).0, Some(Sex::Female));
    // Bare contig names: goleft writes CNX and CNY.
    let dir = std::env::temp_dir().join(format!("og-sex-infer-{}-bare", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("indexcov-indexcov.ped");
    std::fs::write(
        &path,
        "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNX\tCNY\tbins.out\tbins.lo\tbins.hi\tbins.in\tslope\tp.out\n\
         unknown\tS\t-9\t-9\t1\t-9\t0.99\t1.03\t9000\t4000\t1500\t160000\t0.950\t0.06\n",
    )
    .unwrap();
    assert_eq!(
        coverage_call(&coverage(path.to_str().unwrap()).unwrap()).0,
        Some(Sex::Male)
    );
}

#[test]
fn turner_45x_is_unknown_not_male() {
    // goleft's own column says 1 (male): it rounds chrX and ignores chrY.
    let c = wgs("turner", "1.00", "0.00");
    let (sex, why) = coverage_call(&c);
    assert_eq!(sex, None, "{why}");
    assert!(why.contains("45,X or 47,XXY"), "{why}");
}

#[test]
fn klinefelter_47xxy_is_unknown_not_female() {
    // goleft's own column says 2 (female).
    let (sex, why) = coverage_call(&wgs("xxy", "2.00", "1.00"));
    assert_eq!(sex, None, "{why}");
}

#[test]
fn copy_numbers_between_the_sexes_are_unknown() {
    // goleft's own column says 1 (male) for 1.48.
    let c = wgs("bam-u", "1.48", "0.31");
    assert_eq!(coverage_call(&c).0, None);
    let rows = coverage_table(None, Some(&c), "");
    assert_eq!(get(&rows, "sex"), "", "{rows:?}");
    assert_eq!(get(&rows, "sex_from"), "unknown");
    let note = get(&rows, "sex_note");
    assert!(note.starts_with(SEX_UNKNOWN), "{note}");
    assert!(
        note.contains("DeepVariant calls chrX and chrY as diploid"),
        "{note}"
    );
    assert!(
        note.contains("ExpansionHunter and the Y-chromosome steps are skipped"),
        "{note}"
    );
    // A missing copy number is unknown too.
    assert_eq!(coverage_call(&wgs("na", "NA", "NA")).0, None);
    assert_eq!(coverage_call(&wgs("y-high", "2.00", "0.40")).0, None);
}

#[test]
fn coverage_not_even_across_the_genome_is_unknown_whatever_its_copy_numbers() {
    // Reads on the whole genome, but most bins far from the median (a
    // capture with many off-target reads). goleft's own column says 2.
    let c = ped_bins("uneven", "2.02", "0.05", 150_000, 20_000, 25_000);
    let (sex, why) = coverage_call(&c);
    assert_eq!(sex, None, "{why}");
    assert!(why.contains("not even across the genome"), "{why}");
    // Male-looking numbers do not get through either.
    assert_eq!(
        coverage_call(&ped_bins(
            "uneven-m", "1.00", "1.00", 150_000, 20_000, 25_000
        ))
        .0,
        None
    );
    // Just over the line: more bins off the median than on it.
    assert_eq!(
        coverage_call(&ped("edge", "1.00", "1.00", 80_001, 80_000)).0,
        None
    );
    assert_eq!(
        coverage_call(&ped("edge-in", "1.00", "1.00", 80_000, 80_000)).0,
        Some(Sex::Male)
    );
}

#[test]
fn a_missing_copy_number_column_is_unknown_not_an_error() {
    // goleft writes no CNchrY column when chrY has no bins: a reference
    // with chrY masked, or a BAM with no reads there.
    let cols = [
        "family_id",
        "sample_id",
        "paternal_id",
        "maternal_id",
        "sex",
        "phenotype",
        "CNchrX",
        "bins.out",
        "bins.lo",
        "bins.hi",
        "bins.in",
        "slope",
        "p.out",
    ];
    let vals: Vec<String> = [
        "unknown", "S", "-9", "-9", "2", "-9", "1.98", "17000", "7800", "9200", "158400", "0.950",
        "0.11",
    ]
    .map(str::to_owned)
    .to_vec();
    let c = ped_file("no-y-col", &cols, &vals);
    assert_eq!(c.cn_y, "NA");
    let (sex, why) = coverage_call(&c);
    assert_eq!(sex, None, "{why}");
    assert!(why.contains("CNchrY NA"), "{why}");
    let rows = coverage_table(None, Some(&c), "");
    assert_eq!(get(&rows, "sex_from"), "unknown", "{rows:?}");
}

#[test]
fn a_slice_from_the_start_of_a_chromosome_is_unknown() {
    // chr1:1-5,000,000 plus chrX and chrY: goleft counts bins only up to
    // the last read of each chromosome, so 305 bins, nearly all near the
    // median, and no other autosome at all.
    let c = ped_bins("start-slice", "1.00", "1.00", 20, 2, 285);
    let (sex, why) = coverage_call(&c);
    assert_eq!(sex, None, "{why}");
    assert!(why.contains("whole genome"), "{why}");
}

#[test]
fn a_single_autosome_slice_is_unknown() {
    // All of chr20 (64 Mb, 3,930 bins) plus chrX and chrY.
    let c = ped_bins("chr20-slice", "2.00", "0.00", 300, 120, 3_630);
    assert_eq!(coverage_call(&c).0, None);
}

#[test]
fn a_low_coverage_or_noisy_whole_genome_is_still_read() {
    // Three times the off-median bins of a 30x genome: still a genome.
    let c = ped_bins("low-cov", "1.02", "0.97", 51_000, 7_900, 124_400);
    assert_eq!(coverage_call(&c).0, Some(Sex::Male));
}

#[test]
fn an_exome_run_as_a_genome_is_unknown() {
    // Reads only in and around the exons: most 16 kb bins hold almost none.
    let c = ped_bins("exome", "1.00", "1.00", 150_000, 110_000, 25_400);
    assert_eq!(coverage_call(&c).0, None);
}

#[test]
fn the_tolerance_includes_its_edges_and_not_goleft_sentinels() {
    for (x, y, want) in [
        ("0.70", "1.00", Some(Sex::Male)),
        ("1.30", "1.30", Some(Sex::Male)),
        ("1.00", "0.70", Some(Sex::Male)),
        ("1.70", "0.30", Some(Sex::Female)),
        ("2.30", "0.00", Some(Sex::Female)),
        // goleft writes -0.10 for a chromosome whose bins are all zero.
        ("2.00", "-0.10", Some(Sex::Female)),
        // and -9 for a copy number it has not got: no Y is not read from it.
        ("2.00", "-9", None),
        ("-9", "1.00", None),
        ("0.69", "1.00", None),
        ("2.31", "0.00", None),
    ] {
        let name = format!("tol-{x}-{y}");
        assert_eq!(
            coverage_call(&wgs(&name, x, y)).0,
            want,
            "CNchrX {x}, CNchrY {y}"
        );
    }
}

#[test]
fn a_bam_declared_against_its_copy_numbers() {
    let c = wgs("bam-mm", "1.97", "0.00");
    let rows = coverage_table(Some(Sex::Male), Some(&c), "");
    assert_eq!(
        get(&rows, "sex"),
        "male",
        "the declared sex is the one used"
    );
    assert_eq!(get(&rows, "sex_check"), "mismatch");
    assert!(get(&rows, "sex_note").contains("Check that the BAM is this person's"));
}

#[test]
fn an_exome_without_a_sex_says_why() {
    let rows = coverage_table(None, None, "an exome: indexcov does not read one");
    assert_eq!(get(&rows, "sex_from"), "unknown", "{rows:?}");
    assert_eq!(get(&rows, "sex_evidence"), "none");
    assert!(get(&rows, "sex_note").contains("(an exome: indexcov does not read one)"));
}

#[test]
fn a_vcf_table_names_its_evidence() {
    let rows = run("ev", xy(), None);
    assert_eq!(get(&rows, "sex_evidence"), "vcf");
}
