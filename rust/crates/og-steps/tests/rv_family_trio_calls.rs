//! `og family report` on small hand-made trios: the calls the trio report
//! missed or trusted too much.
//!
//! 1. Compound heterozygotes: a child call with two different ALTs (1/2,
//!    as GLnexus writes an unsplit multiallelic record) is heterozygous, and
//!    each ALT that is a candidate is paired with its origin, so a 1/2 from a
//!    0/1 father and a 0/2 mother is one pair in trans. The two ALTs of one
//!    1/2 call are in trans even when the parents do not show where each
//!    came from. A 0/1 child gives the same pairs as before.
//! 2. A son's sex chromosomes outside the PARs: his Y comes from his father
//!    and his X from his mother, so a de novo call there needs only that
//!    parent's call, and the depth and quality floors apply only to him and
//!    that parent.
//! 3. Parental reads: a parent called 0/0 with reads on the new allele (a
//!    mosaic parent) keeps a de novo candidate out of `pass`.
//! 4. Phase rests on the pedigree: a pair is placed in trans or in cis from
//!    the parents only when step 38 verified each sequenced parent's
//!    relationship to the child. The two ALTs of one 1/2 call stay in
//!    trans, which needs no pedigree.

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

fn par_bed() -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../assets/par_grch38.bed")
        .display()
        .to_string()
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-family-trio-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

/// A trio: `kid` (sex `kid_sex`), father `dad`, mother `mum`, all three
/// sequenced.
fn members(d: &Path, kid_sex: &str) -> String {
    let p = d.join("members.tsv");
    fs::write(
        &p,
        format!(
            "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n\
             kid\t{kid_sex}\tdad\tmum\t\tyes\tyes\n\
             dad\tmale\t\t\tmum\tyes\tyes\n\
             mum\tfemale\t\t\tdad\tyes\tyes\n"
        ),
    )
    .unwrap();
    p.display().to_string()
}

/// A joint VCF with the columns kid, dad, mum and FORMAT GT:AD:DP:GQ; each
/// record is `(chrom, pos, ref, alt, [kid, dad, mum])`.
fn joint_vcf(d: &Path, records: &[(&str, i64, &str, &str, [&str; 3])]) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n##contig=<ID=chrX,length=156040895>\n\
         ##contig=<ID=chrY,length=57227415>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tdad\tmum\n",
    );
    for (chrom, pos, r, a, s) in records {
        out += &format!(
            "{chrom}\t{pos}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:AD:DP:GQ\t{}\t{}\t{}\n",
            s[0], s[1], s[2]
        );
    }
    let p = d.join("family.vcf");
    fs::write(&p, out).unwrap();
    p.display().to_string()
}

/// The child's candidate VCF as step 23 leaves it: split per ALT, the gene
/// in INFO/GENE. Each record is `(chrom, pos, ref, alt, gene)`.
fn candidates(d: &Path, records: &[(&str, i64, &str, &str, &str)]) -> String {
    let mut out =
        String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for (chrom, pos, r, a, g) in records {
        out += &format!("{chrom}\t{pos}\t.\t{r}\t{a}\t50\tPASS\tGENE={g}\n");
    }
    let p = d.join("kid.candidates.vcf");
    fs::write(&p, out).unwrap();
    p.display().to_string()
}

/// Runs `og family report` in `d`, with step 38 verifying both parents,
/// and returns the output folder.
fn report(d: &Path, members: &str, vcf: &str, cands: Option<&str>) -> PathBuf {
    report_checked(d, members, vcf, cands, ["ok", "ok"])
}

/// Runs `og family report` in `d` with step 38's verdicts for the pairs
/// dad-kid and kid-mum, and returns the output folder.
fn report_checked(
    d: &Path,
    members: &str,
    vcf: &str,
    cands: Option<&str>,
    verdicts: [&str; 2],
) -> PathBuf {
    let rel = d.join("relationships.tsv");
    fs::write(
        &rel,
        format!(
            "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0_rate\tsites\tverdict\treason\n\
             dad\tkid\tparent-child\t0.5\t0.49\t0.0004\t5000\t{}\tfirst degree\n\
             kid\tmum\tparent-child\t0.5\t0.51\t0.0002\t5000\t{}\tfirst degree\n\
             dad\tmum\tpartners\t0\t0.01\t0.12\t5000\tok\tunrelated, as declared\n",
            verdicts[0], verdicts[1]
        ),
    )
    .unwrap();
    let out = d.join("out");
    let par = par_bed();
    let cand = cands.map(|c| format!("kid={c}"));
    let mut args = vec![
        "report",
        "--members",
        members,
        "--relationships",
        rel.to_str().unwrap(),
        "--vcf",
        vcf,
        "--par-bed",
        &par,
        "--out-dir",
        out.to_str().unwrap(),
    ];
    if let Some(c) = &cand {
        args.extend(["--candidates", c.as_str()]);
    }
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    assert_eq!(og_steps::family::cli(&args), 0, "og family report exits 0");
    out
}

/// The rows of a TSV as maps from the header.
fn read_tsv(path: &Path) -> Vec<HashMap<String, String>> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            head.iter()
                .zip(l.split('\t'))
                .map(|(h, v)| ((*h).to_owned(), v.to_owned()))
                .collect()
        })
        .collect()
}

fn pairs(out: &Path) -> Vec<Vec<String>> {
    read_tsv(&out.join("compound_het.tsv"))
        .into_iter()
        .map(|r| {
            [
                "child",
                "gene",
                "variant_a",
                "variant_b",
                "a_from",
                "b_from",
                "phase",
            ]
            .iter()
            .map(|k| r[*k].clone())
            .collect()
        })
        .collect()
}

/// The de novo rows at `chrom:pos`, as (child_gt, quality).
fn de_novo_at(out: &Path, chrom: &str, pos: i64) -> Vec<(String, String)> {
    read_tsv(&out.join("de_novo.tsv"))
        .into_iter()
        .filter(|r| r["chrom"] == chrom && r["pos"] == pos.to_string())
        .map(|r| (r["child_gt"].clone(), r["quality"].clone()))
        .collect()
}

const GOOD_REF: &str = "0/0:30,0:30:99";

// ---- 1. compound heterozygotes ------------------------------------------

#[test]
fn a_two_alt_call_from_both_parents_is_one_pair_in_trans() {
    let d = scratch("two-alt");
    let m = members(&d, "female");
    let vcf = joint_vcf(
        &d,
        &[(
            "chr1",
            1_000_000,
            "C",
            "A,G",
            [
                "1/2:0,15,15:30:99",
                "0/1:15,15,0:30:99",
                "0/2:15,0,15:30:99",
            ],
        )],
    );
    let c = candidates(
        &d,
        &[
            ("chr1", 1_000_000, "C", "A", "G1"),
            ("chr1", 1_000_000, "C", "G", "G1"),
        ],
    );
    let out = report(&d, &m, &vcf, Some(&c));
    assert_eq!(
        pairs(&out),
        vec![vec![
            "kid".to_owned(),
            "G1".into(),
            "chr1:1000000:C>A".into(),
            "chr1:1000000:C>G".into(),
            "father".into(),
            "mother".into(),
            "in trans".into(),
        ]],
        "a 1/2 child of a 0/1 father and a 0/2 mother: one pair in trans"
    );
    let md = fs::read_to_string(out.join("family_report.md")).unwrap();
    assert!(
        md.contains(
            "in one gene: 1; in trans (one from each parent, both copies of the gene hit) 1"
        ),
        "the report counts the pair: {md}"
    );
}

#[test]
fn a_two_alt_call_is_in_trans_even_when_the_parents_do_not_tell() {
    // both parents 1/2: the origin of each ALT is unknown, but the two ALTs
    // of one diploid call are on different copies by definition
    let d = scratch("two-alt-unknown-origin");
    let m = members(&d, "female");
    let vcf = joint_vcf(
        &d,
        &[(
            "chr1",
            1_000_000,
            "C",
            "A,G",
            [
                "1/2:0,15,15:30:99",
                "1/2:0,15,15:30:99",
                "1/2:0,15,15:30:99",
            ],
        )],
    );
    let c = candidates(
        &d,
        &[
            ("chr1", 1_000_000, "C", "A", "G1"),
            ("chr1", 1_000_000, "C", "G", "G1"),
        ],
    );
    let out = report(&d, &m, &vcf, Some(&c));
    assert_eq!(
        pairs(&out),
        vec![vec![
            "kid".to_owned(),
            "G1".into(),
            "chr1:1000000:C>A".into(),
            "chr1:1000000:C>G".into(),
            ".".into(),
            ".".into(),
            "in trans".into(),
        ]],
        "a 1/2 child of two 1/2 parents: one pair in trans, origins unknown"
    );
}

#[test]
fn a_two_alt_call_pairs_with_a_ref_alt_call_in_the_gene() {
    let d = scratch("two-alt-plus-one");
    let m = members(&d, "male");
    let vcf = joint_vcf(
        &d,
        &[
            (
                "chr1",
                1_000_000,
                "C",
                "A,G",
                [
                    "1/2:0,15,15:30:99",
                    "0/1:15,15,0:30:99",
                    "0/2:15,0,15:30:99",
                ],
            ),
            (
                "chr1",
                1_000_500,
                "T",
                "C",
                ["0/1:15,15:30:99", "0/1:15,15:30:99", GOOD_REF],
            ),
        ],
    );
    // only the G of the 1/2 is a candidate, with the 0/1 site from the father
    let c = candidates(
        &d,
        &[
            ("chr1", 1_000_000, "C", "G", "G1"),
            ("chr1", 1_000_500, "T", "C", "G1"),
        ],
    );
    let out = report(&d, &m, &vcf, Some(&c));
    assert_eq!(
        pairs(&out),
        vec![vec![
            "kid".to_owned(),
            "G1".into(),
            "chr1:1000000:C>G".into(),
            "chr1:1000500:T>C".into(),
            "mother".into(),
            "father".into(),
            "in trans".into(),
        ]],
        "the G of a 1/2 (from the mother) and a 0/1 from the father: one pair in trans"
    );
}

#[test]
fn ref_alt_calls_pair_as_before() {
    let d = scratch("ref-alt");
    let m = members(&d, "female");
    let vcf = joint_vcf(
        &d,
        &[
            // from the father
            (
                "chr1",
                2_000_000,
                "A",
                "G",
                ["0/1:15,15:30:99", "0/1:15,15:30:99", GOOD_REF],
            ),
            // from the mother, written ALT first
            (
                "chr1",
                2_000_100,
                "C",
                "T",
                ["1/0:15,15:30:99", GOOD_REF, "0/1:15,15:30:99"],
            ),
            // from the father again
            (
                "chr1",
                2_000_200,
                "G",
                "A",
                ["0/1:15,15:30:99", "1/1:0,30:30:99", GOOD_REF],
            ),
            // both parents het: origin unknown
            (
                "chr2",
                3_000_000,
                "T",
                "G",
                ["0/1:15,15:30:99", "0/1:15,15:30:99", "0/1:15,15:30:99"],
            ),
        ],
    );
    let c = candidates(
        &d,
        &[
            ("chr1", 2_000_000, "A", "G", "G2"),
            ("chr1", 2_000_100, "C", "T", "G2"),
            ("chr1", 2_000_200, "G", "A", "G2"),
            ("chr2", 3_000_000, "T", "G", "G2"),
        ],
    );
    let out = report(&d, &m, &vcf, Some(&c));
    let row = |a: &str, b: &str, fa: &str, fb: &str, ph: &str| {
        ["kid", "G2", a, b, fa, fb, ph]
            .iter()
            .map(|s| (*s).to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        pairs(&out),
        vec![
            row(
                "chr1:2000000:A>G",
                "chr1:2000100:C>T",
                "father",
                "mother",
                "in trans"
            ),
            row(
                "chr1:2000000:A>G",
                "chr1:2000200:G>A",
                "father",
                "father",
                "in cis"
            ),
            row(
                "chr1:2000000:A>G",
                "chr2:3000000:T>G",
                "father",
                ".",
                "unknown"
            ),
            row(
                "chr1:2000100:C>T",
                "chr1:2000200:G>A",
                "mother",
                "father",
                "in trans"
            ),
            row(
                "chr1:2000100:C>T",
                "chr2:3000000:T>G",
                "mother",
                ".",
                "unknown"
            ),
            row(
                "chr1:2000200:G>A",
                "chr2:3000000:T>G",
                "father",
                ".",
                "unknown"
            ),
        ],
        "0/1 children pair as before"
    );
}

// ---- 2. a son's X and Y outside the PARs -----------------------------------

#[test]
fn a_sons_y_de_novo_needs_only_the_father() {
    let d = scratch("son-y");
    let m = members(&d, "male");
    let vcf = joint_vcf(
        &d,
        &[
            // the mother has no call on Y, as always
            (
                "chrY",
                15_000_000,
                "A",
                "T",
                ["1:0,30:30:99", "0:30,0:30:99", "./.:.:.:."],
            ),
            // the father has no call either: nothing tells
            (
                "chrY",
                15_000_100,
                "C",
                "G",
                ["1:0,30:30:99", "./.:.:.:.", "./.:.:.:."],
            ),
            // the father's allele: inherited, no row
            (
                "chrY",
                15_000_200,
                "G",
                "T",
                ["1:0,30:30:99", "1:0,30:30:99", "./.:.:.:."],
            ),
        ],
    );
    let out = report(&d, &m, &vcf, None);
    assert_eq!(
        de_novo_at(&out, "chrY", 15_000_000),
        vec![("1".to_owned(), "pass".to_owned())],
        "a son's Y allele his father does not have, the mother with no call: one pass row"
    );
    assert!(
        de_novo_at(&out, "chrY", 15_000_100).is_empty(),
        "no father call on Y: no row"
    );
    assert!(
        de_novo_at(&out, "chrY", 15_000_200).is_empty(),
        "the father's allele on Y: no row"
    );
}

#[test]
fn a_sons_x_de_novo_needs_only_the_mother() {
    let d = scratch("son-x");
    let m = members(&d, "male");
    let vcf = joint_vcf(
        &d,
        &[
            // the father has no call on X
            (
                "chrX",
                20_000_000,
                "A",
                "T",
                ["1:0,30:30:99", "./.:.:.:.", GOOD_REF],
            ),
            // the father's call is weak: it does not count on a son's X
            (
                "chrX",
                20_000_100,
                "C",
                "G",
                ["1:0,30:30:99", "0:3,0:3:5", GOOD_REF],
            ),
            // the mother's call is weak: low
            (
                "chrX",
                20_000_200,
                "G",
                "T",
                ["1:0,30:30:99", "0:30,0:30:99", "0/0:5,0:5:10"],
            ),
            // the father carries the allele, the mother does not: still new on a son's X
            (
                "chrX",
                20_000_300,
                "T",
                "C",
                ["1:0,30:30:99", "1:0,30:30:99", GOOD_REF],
            ),
        ],
    );
    let out = report(&d, &m, &vcf, None);
    assert_eq!(
        de_novo_at(&out, "chrX", 20_000_000),
        vec![("1".to_owned(), "pass".to_owned())],
        "a son's X allele his mother does not have, the father with no call: one pass row"
    );
    assert_eq!(
        de_novo_at(&out, "chrX", 20_000_100),
        vec![("1".to_owned(), "pass".to_owned())],
        "the father's depth and quality do not count on a son's X"
    );
    assert_eq!(
        de_novo_at(&out, "chrX", 20_000_200),
        vec![("1".to_owned(), "low".to_owned())],
        "the mother's depth and quality still count"
    );
    assert_eq!(
        de_novo_at(&out, "chrX", 20_000_300),
        vec![("1".to_owned(), "pass".to_owned())],
        "a father's X allele is not a son's"
    );
}

// ---- 3. parental reads on the new allele -----------------------------------

#[test]
fn a_parents_reads_on_the_new_allele_keep_it_out_of_pass() {
    let d = scratch("parent-reads");
    let m = members(&d, "female");
    let kid = "0/1:15,15:30:99";
    let vcf = joint_vcf(
        &d,
        &[
            // a mosaic father: 3 of 30 reads on the new allele
            (
                "chr2",
                5_000_000,
                "A",
                "G",
                [kid, "0/0:27,3:30:40", GOOD_REF],
            ),
            // the same trio, no reads on it
            (
                "chr2",
                5_000_100,
                "A",
                "G",
                [kid, "0/0:30,0:30:40", GOOD_REF],
            ),
            // one read of 15 (7%) in the mother
            (
                "chr2",
                5_000_200,
                "C",
                "T",
                [kid, GOOD_REF, "0/0:14,1:15:40"],
            ),
            // one read of 30 (3%) in the mother
            (
                "chr2",
                5_000_300,
                "C",
                "T",
                [kid, GOOD_REF, "0/0:29,1:30:40"],
            ),
            // two reads on a new allele of a 1/2 child, in the mother
            (
                "chr2",
                5_000_400,
                "C",
                "A,T",
                ["1/2:0,15,15:30:99", "0/1:15,15,0:30:99", "0/0:58,0,2:60:40"],
            ),
        ],
    );
    let out = report(&d, &m, &vcf, None);
    let at = |p| de_novo_at(&out, "chr2", p);
    assert_eq!(
        at(5_000_000),
        vec![("0/1".to_owned(), "low".to_owned())],
        "a father 0/0 with AD=27,3: not pass"
    );
    assert_eq!(
        at(5_000_100),
        vec![("0/1".to_owned(), "pass".to_owned())],
        "a father 0/0 with AD=30,0: pass"
    );
    assert_eq!(
        at(5_000_200),
        vec![("0/1".to_owned(), "low".to_owned())],
        "one read of 15 in the mother (5% or more): not pass"
    );
    assert_eq!(
        at(5_000_300),
        vec![("0/1".to_owned(), "pass".to_owned())],
        "one read of 30 in the mother (under 5%): pass"
    );
    assert_eq!(
        at(5_000_400),
        vec![("1/2".to_owned(), "low".to_owned())],
        "two reads on the new ALT of a 1/2 in the mother: not pass"
    );
}

// ---- 4. phase rests on a verified pedigree ---------------------------------

/// A gene with one candidate from the father and one from the mother.
fn one_from_each(d: &Path) -> (String, String, String) {
    let m = members(d, "female");
    let vcf = joint_vcf(
        d,
        &[
            (
                "chr1",
                2_000_000,
                "A",
                "G",
                ["0/1:15,15:30:99", "0/1:15,15:30:99", GOOD_REF],
            ),
            (
                "chr1",
                2_000_100,
                "C",
                "T",
                ["0/1:15,15:30:99", GOOD_REF, "0/1:15,15:30:99"],
            ),
            (
                "chr1",
                2_000_200,
                "G",
                "A",
                ["0/1:15,15:30:99", "0/1:15,15:30:99", GOOD_REF],
            ),
        ],
    );
    let c = candidates(
        d,
        &[
            ("chr1", 2_000_000, "A", "G", "G3"),
            ("chr1", 2_000_100, "C", "T", "G3"),
            ("chr1", 2_000_200, "G", "A", "G3"),
        ],
    );
    (m, vcf, c)
}

fn phases(out: &Path) -> Vec<(String, String, String)> {
    pairs(out)
        .into_iter()
        .map(|r| (r[2].clone(), r[3].clone(), r[6].clone()))
        .collect()
}

#[test]
fn an_unverified_father_leaves_the_phase_unknown() {
    let d = scratch("unverified-father");
    let (m, vcf, c) = one_from_each(&d);
    let out = report_checked(&d, &m, &vcf, Some(&c), ["not_checked", "ok"]);
    let unknown = "unknown (parent-child relationship of dad not verified: not_checked)";
    assert_eq!(
        phases(&out),
        vec![
            (
                "chr1:2000000:A>G".into(),
                "chr1:2000100:C>T".into(),
                unknown.into()
            ),
            (
                "chr1:2000000:A>G".into(),
                "chr1:2000200:G>A".into(),
                unknown.into()
            ),
            (
                "chr1:2000100:C>T".into(),
                "chr1:2000200:G>A".into(),
                unknown.into()
            ),
        ],
        "a father step 38 did not verify places no pair in trans or in cis"
    );
    let md = fs::read_to_string(out.join("family_report.md")).unwrap();
    assert!(
        md.contains(
            "in trans (one from each parent, both copies of the gene hit) 0, in cis (both from one \
             parent) 0, phase unknown because a parent-child relationship is not verified 3, origin \
             unknown 0"
        ) && md.contains("only when step 38 verified each sequenced parent's relationship"),
        "the report counts the held pairs and says why: {md}"
    );
}

#[test]
fn a_mismatched_mother_leaves_the_phase_unknown() {
    // the father's origins also rest on the mother's genotype, so a pair
    // of two father alleles is not placed in cis either
    let d = scratch("mismatched-mother");
    let (m, vcf, c) = one_from_each(&d);
    let out = report_checked(&d, &m, &vcf, Some(&c), ["ok", "mismatch"]);
    let unknown = "unknown (parent-child relationship of mum not verified: mismatch)";
    assert!(
        phases(&out).iter().all(|(_, _, p)| p == unknown),
        "{:?}",
        phases(&out)
    );
}

#[test]
fn verified_parents_keep_trans_and_cis() {
    let d = scratch("verified");
    let (m, vcf, c) = one_from_each(&d);
    let out = report_checked(&d, &m, &vcf, Some(&c), ["ok", "ok"]);
    assert_eq!(
        phases(&out),
        vec![
            (
                "chr1:2000000:A>G".into(),
                "chr1:2000100:C>T".into(),
                "in trans".into()
            ),
            (
                "chr1:2000000:A>G".into(),
                "chr1:2000200:G>A".into(),
                "in cis".into()
            ),
            (
                "chr1:2000100:C>T".into(),
                "chr1:2000200:G>A".into(),
                "in trans".into()
            ),
        ],
        "both parents verified: the origins place the pairs"
    );
}

#[test]
fn a_parent_with_no_check_row_is_not_verified() {
    let d = scratch("no-check-row");
    let (m, vcf, c) = one_from_each(&d);
    let out = report_checked(&d, &m, &vcf, Some(&c), ["ok", "ok"]);
    // step 38's table without the kid-mum row
    let rel = d.join("relationships.tsv");
    let kept: String = fs::read_to_string(&rel)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("kid\tmum"))
        .map(|l| format!("{l}\n"))
        .collect();
    fs::write(&rel, kept).unwrap();
    let _ = fs::remove_dir_all(&out);
    let args: Vec<String> = [
        "report",
        "--members",
        &m,
        "--relationships",
        rel.to_str().unwrap(),
        "--vcf",
        &vcf,
        "--par-bed",
        &par_bed(),
        "--out-dir",
        out.to_str().unwrap(),
        "--candidates",
        &format!("kid={c}"),
    ]
    .iter()
    .map(|s| (*s).to_owned())
    .collect();
    assert_eq!(og_steps::family::cli(&args), 0);
    let unknown = "unknown (parent-child relationship of mum not verified: no check result)";
    assert!(
        phases(&out).iter().all(|(_, _, p)| p == unknown),
        "{:?}",
        phases(&out)
    );
}

#[test]
fn a_two_alt_call_stays_in_trans_with_an_unverified_parent() {
    let d = scratch("two-alt-unverified");
    let m = members(&d, "female");
    let vcf = joint_vcf(
        &d,
        &[(
            "chr1",
            1_000_000,
            "C",
            "A,G",
            [
                "1/2:0,15,15:30:99",
                "0/1:15,15,0:30:99",
                "0/2:15,0,15:30:99",
            ],
        )],
    );
    let c = candidates(
        &d,
        &[
            ("chr1", 1_000_000, "C", "A", "G1"),
            ("chr1", 1_000_000, "C", "G", "G1"),
        ],
    );
    let out = report_checked(&d, &m, &vcf, Some(&c), ["not_checked", "not_checked"]);
    assert_eq!(
        phases(&out),
        vec![(
            "chr1:1000000:C>A".into(),
            "chr1:1000000:C>G".into(),
            "in trans".into()
        )],
        "the two ALTs of one call are on the two copies whatever the pedigree"
    );
}

/// 25 sites on chr2 where only the father is heterozygous, then 25 where only
/// the mother is: the map draws one stretch from each parent.
fn two_stretches(d: &Path) -> (String, String) {
    let m = members(d, "female");
    let mut recs: Vec<(&str, i64, &str, &str, [&str; 3])> = Vec::new();
    for i in 0..25 {
        recs.push((
            "chr2",
            1_000_000 + i * 10_000,
            "A",
            "G",
            ["0/1:15,15:30:99", "0/1:15,15:30:99", GOOD_REF],
        ));
    }
    for i in 0..25 {
        recs.push((
            "chr2",
            5_000_000 + i * 10_000,
            "A",
            "G",
            ["0/1:15,15:30:99", GOOD_REF, "0/1:15,15:30:99"],
        ));
    }
    let vcf = joint_vcf(d, &recs);
    (m, vcf)
}

#[test]
fn origins_from_an_unverified_father_read_as_conditional() {
    // The mother's stretch sites are kid 0/1, mum 0/1 and dad 0/0: her
    // passing the ALT is read from dad's reference call, so her stretches
    // rest on his relationship too.
    let d = scratch("conditional-origins");
    let (m, vcf) = two_stretches(&d);
    let run = |verdicts| report_checked(&d, &m, &vcf, None, verdicts);
    let md = |out: &Path| fs::read_to_string(out.join("family_report.md")).unwrap();
    let line = |md: &str, who: &str| {
        md.lines()
            .find(|l| l.starts_with(&format!("- kid: from the {who} (")))
            .unwrap_or_else(|| panic!("no map line for the {who}: {md}"))
            .to_owned()
    };
    let cond = "; conditional: step 38 did not verify the parent-child relationship of dad \
                (not_checked), so these stretches hold only if it is real";
    let out = run(["not_checked", "ok"]);
    let doubt = md(&out);
    assert!(
        doubt.contains(
            "Conditional origins: step 38 did not verify the parent-child relationship of dad \
             (not_checked). The allele each parent passed on is read from the genotypes of every \
             sequenced parent, so every origin of this child"
        ),
        "the child's section says all its origins are conditional: {doubt}"
    );
    for who in ["father", "mother"] {
        assert!(
            line(&doubt, who).ends_with(cond),
            "the {who}'s stretches rest on dad's relationship too: {doubt}"
        );
    }
    // The map's files carry it: every TSV row names the relationship, the
    // DNA Painter notes say so, and the drawn map marks both colours.
    let rows = read_tsv(&out.join("kid_segments.tsv"));
    assert!(!rows.is_empty());
    for r in &rows {
        assert_eq!(r["unverified"], "dad (not_checked)", "{r:?}");
    }
    let csv = fs::read_to_string(out.join("kid_dnapainter.csv")).unwrap();
    assert_eq!(
        csv.matches(
            "conditional: step 38 did not verify the parent-child relationship of dad (not_checked)"
        )
        .count(),
        rows.len(),
        "{csv}"
    );
    let svg = fs::read_to_string(out.join("kid_segments.svg")).unwrap();
    assert!(
        svg.contains(
            "Not verified: step 38 did not verify the parent-child relationship of dad (not_checked)."
        ),
        "{svg}"
    );
    assert!(
        svg.contains("paternal side, from the parent (not verified)")
            && svg.contains("maternal side, from the parent (not verified)"),
        "{svg}"
    );
    assert_eq!(
        svg.matches(", not verified</title>").count(),
        rows.len(),
        "{svg}"
    );
    // Control: both parents verified, nothing is conditional anywhere.
    let out = run(["ok", "ok"]);
    let sure = md(&out);
    assert!(
        !sure.contains("onditional") && line(&sure, "father").contains("stretches"),
        "verified parents: nothing is conditional: {sure}"
    );
    assert!(
        read_tsv(&out.join("kid_segments.tsv"))
            .iter()
            .all(|r| r["unverified"] == ".")
    );
    assert!(
        !fs::read_to_string(out.join("kid_dnapainter.csv"))
            .unwrap()
            .contains("conditional")
    );
    assert!(
        !fs::read_to_string(out.join("kid_segments.svg"))
            .unwrap()
            .contains("not verified")
    );
}

// ---- 5. what an unverified parent leaves conditional in the exports -------

/// The rows of a gzipped TSV as maps from the header.
fn read_tsv_gz(path: &Path) -> Vec<HashMap<String, String>> {
    use std::io::Read;
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let plain = path.with_extension("plain");
    fs::write(&plain, text).unwrap();
    read_tsv(&plain)
}

/// The step 38 check for dad-kid and kid-mum, as `report_checked` writes it.
fn relationships(d: &Path, verdicts: [&str; 2]) -> String {
    let rel = d.join("relationships.tsv");
    fs::write(
        &rel,
        format!(
            "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0_rate\tsites\tverdict\treason\n\
             dad\tkid\tparent-child\t0.5\t0.49\t0.0004\t5000\t{}\tfirst degree\n\
             kid\tmum\tparent-child\t0.5\t0.51\t0.0002\t5000\t{}\tfirst degree\n",
            verdicts[0], verdicts[1]
        ),
    )
    .unwrap();
    rel.display().to_string()
}

#[test]
fn exported_origins_name_an_unverified_parent() {
    // Every origin is read from the genotypes of every sequenced parent, so
    // the inheritance table and compound_het.tsv name dad beside each origin
    // when step 38 did not verify him, from either parent.
    let d = scratch("exported-origins");
    let (m, vcf, c) = one_from_each(&d);
    let out = report_checked(&d, &m, &vcf, Some(&c), ["not_checked", "ok"]);
    let rows = read_tsv_gz(&out.join("kid_inheritance.tsv.gz"));
    let placed: Vec<_> = rows
        .iter()
        .filter(|r| r["from_father"] != "." || r["from_mother"] != ".")
        .collect();
    assert!(
        placed.iter().any(|r| r["from_mother"] != "."),
        "a maternal origin is exported: {rows:?}"
    );
    for r in &placed {
        assert_eq!(r["unverified"], "dad (not_checked)", "{r:?}");
    }
    for r in rows
        .iter()
        .filter(|r| r["from_father"] == "." && r["from_mother"] == ".")
    {
        assert_eq!(
            r["unverified"], ".",
            "no origin, nothing rests on dad: {r:?}"
        );
    }
    let comp = read_tsv(&out.join("compound_het.tsv"));
    assert_eq!(comp.len(), 3, "{comp:?}");
    for r in &comp {
        assert_eq!(r["unverified"], "dad (not_checked)", "{r:?}");
    }
    // Control: both parents verified, no origin is conditional.
    let out = report_checked(&d, &m, &vcf, Some(&c), ["ok", "ok"]);
    let rows = read_tsv_gz(&out.join("kid_inheritance.tsv.gz"));
    assert!(!rows.is_empty() && rows.iter().all(|r| r["unverified"] == "."));
    let comp = read_tsv(&out.join("compound_het.tsv"));
    assert!(comp.len() == 3 && comp.iter().all(|r| r["unverified"] == "."));
}

#[test]
fn a_two_alt_pair_stays_in_trans_but_its_origins_name_the_unverified_parent() {
    // The two ALTs of one 1/2 call are in trans whatever the pedigree; which
    // parent gave which ALT is read from the parents and rests on them.
    let d = scratch("two-alt-origins");
    let m = members(&d, "female");
    let vcf = joint_vcf(
        &d,
        &[(
            "chr1",
            1_000_000,
            "C",
            "A,G",
            [
                "1/2:0,15,15:30:99",
                "0/1:15,15,0:30:99",
                "0/2:15,0,15:30:99",
            ],
        )],
    );
    let c = candidates(
        &d,
        &[
            ("chr1", 1_000_000, "C", "A", "G1"),
            ("chr1", 1_000_000, "C", "G", "G1"),
        ],
    );
    let out = report_checked(&d, &m, &vcf, Some(&c), ["not_checked", "ok"]);
    let comp = read_tsv(&out.join("compound_het.tsv"));
    assert_eq!(comp.len(), 1, "{comp:?}");
    let r = &comp[0];
    assert!(
        r["phase"] == "in trans"
            && r["a_from"] == "father"
            && r["b_from"] == "mother"
            && r["unverified"] == "dad (not_checked)",
        "{r:?}"
    );
    // Control: both verified, the same pair with nothing conditional.
    let out = report_checked(&d, &m, &vcf, Some(&c), ["ok", "ok"]);
    let comp = read_tsv(&out.join("compound_het.tsv"));
    assert!(
        comp.len() == 1 && comp[0]["phase"] == "in trans" && comp[0]["unverified"] == ".",
        "{comp:?}"
    );
}

#[test]
fn a_de_novo_candidate_names_the_unverified_parents_who_pass_its_site_on() {
    // An allele is new only if the parents who pass the site on are the
    // child's. The read quality stays its own column.
    let d = scratch("de-novo-unverified");
    let m = members(&d, "male");
    let vcf = joint_vcf(
        &d,
        &[
            // an autosome: both parents pass it on
            (
                "chr1",
                3_000_000,
                "A",
                "T",
                ["0/1:15,15:30:99", GOOD_REF, GOOD_REF],
            ),
            // a son's Y: only the father passes it on
            (
                "chrY",
                15_000_000,
                "A",
                "T",
                ["1:0,30:30:99", "0:30,0:30:99", "./.:.:.:."],
            ),
        ],
    );
    let held = |out: &Path| -> Vec<(String, String, String)> {
        read_tsv(&out.join("de_novo.tsv"))
            .into_iter()
            .map(|r| {
                (
                    r["chrom"].clone(),
                    r["quality"].clone(),
                    r["unverified"].clone(),
                )
            })
            .collect()
    };
    let md = |out: &Path| fs::read_to_string(out.join("family_report.md")).unwrap();
    let out = report_checked(&d, &m, &vcf, None, ["not_checked", "ok"]);
    assert_eq!(
        held(&out),
        vec![
            ("chr1".into(), "pass".into(), "dad (not_checked)".into()),
            ("chrY".into(), "pass".into(), "dad (not_checked)".into()),
        ]
    );
    assert!(
        md(&out).contains(
            "Not verified: 2 of these candidates rest on the parent-child relationship of dad \
             (not_checked), which step 38 did not verify."
        ),
        "{}",
        md(&out)
    );
    // An unverified mother holds the autosome, not the son's Y.
    let out = report_checked(&d, &m, &vcf, None, ["ok", "not_checked"]);
    assert_eq!(
        held(&out),
        vec![
            ("chr1".into(), "pass".into(), "mum (not_checked)".into()),
            ("chrY".into(), "pass".into(), ".".into()),
        ]
    );
    assert!(md(&out).contains("Not verified: 1 of these candidates rest on"));
    // Control: both verified, nothing held.
    let out = report_checked(&d, &m, &vcf, None, ["ok", "ok"]);
    assert!(held(&out).iter().all(|(_, q, u)| q == "pass" && u == "."));
    assert!(!md(&out).contains("Not verified"), "{}", md(&out));
}

#[test]
fn the_standalone_map_is_conditional_without_a_relationship_check() {
    // `og family segments` on its own reads the stretches from the declared
    // parents: with no relationship check, every stretch says so, the
    // mother's too (hers are read against the father's genotypes).
    let d = scratch("standalone-segments");
    let (m, vcf) = two_stretches(&d);
    let par = par_bed();
    let run = |rel: Option<String>| {
        let out = d.join(if rel.is_some() {
            "checked"
        } else {
            "unchecked"
        });
        let mut args = vec![
            "segments".to_owned(),
            "--members".into(),
            m.clone(),
            "--vcf".into(),
            vcf.clone(),
            "--par-bed".into(),
            par.clone(),
            "--out-dir".into(),
            out.display().to_string(),
        ];
        if let Some(r) = rel {
            args.extend(["--relationships".into(), r]);
        }
        assert_eq!(
            og_steps::family::cli(&args),
            0,
            "og family segments exits 0"
        );
        out
    };
    let out = run(None);
    let rows = read_tsv(&out.join("kid_segments.tsv"));
    assert!(
        rows.iter().any(|r| r["side"] == "maternal"),
        "a maternal stretch: {rows:?}"
    );
    for r in &rows {
        assert_eq!(
            r["unverified"], "dad (no relationship check); mum (no relationship check)",
            "{r:?}"
        );
    }
    let svg = fs::read_to_string(out.join("kid_segments.svg")).unwrap();
    assert!(
        svg.contains("Not verified: step 38 did not verify the parent-child relationships of dad (no relationship check) and mum (no relationship check)."),
        "{svg}"
    );
    // Control: the check read and both parents verified, nothing conditional.
    let out = run(Some(relationships(&d, ["ok", "ok"])));
    let rows = read_tsv(&out.join("kid_segments.tsv"));
    assert!(!rows.is_empty() && rows.iter().all(|r| r["unverified"] == "."));
    assert!(
        !fs::read_to_string(out.join("kid_segments.svg"))
            .unwrap()
            .contains("not verified")
    );
    // With the check, an unverified father alone is named.
    let out = run(Some(relationships(&d, ["not_checked", "ok"])));
    assert!(
        read_tsv(&out.join("kid_segments.tsv"))
            .iter()
            .all(|r| r["unverified"] == "dad (not_checked)")
    );
}
