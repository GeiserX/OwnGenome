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
    assert!(get(&rows, "sex_note").contains("only 10 calls"));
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
