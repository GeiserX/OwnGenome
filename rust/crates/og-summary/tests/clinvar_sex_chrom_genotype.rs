//! A ClinVar hit on chrX or chrY outside the pseudoautosomal regions is
//! worded by the measured copies of that chromosome (indexcov), each read
//! on its own. A call with no reference allele is hemizygous on one
//! measured copy. Otherwise it keeps its GT and says what is known of the
//! copies: two measured copies are not two called copies (how the file
//! was called is not recorded, and an imported VCF could be either), and
//! a declared sex alone, or a measure of the other sex chromosome, is not
//! a count. The GT as called stays beside the word (`gt`). A PAR, chrM
//! and an autosome keep their words. The same rule covers the
//! always-report and the conflicting tables. Synthetic genes and
//! positions.

use og_summary::collect::{Group, Input, group_b};
use pycompat::json::Value;
use std::path::{Path, PathBuf};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-sex-chrom-gt-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn put(p: &Path, text: &str) {
    std::fs::create_dir_all(p.parent().unwrap()).unwrap();
    std::fs::write(p, text).unwrap();
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |v, k| match v {
        Value::Object(m) => m
            .get(*k)
            .unwrap_or_else(|| panic!("no {k} in {path:?}: {v:?}")),
        _ => panic!("{path:?} is no object at {k}"),
    })
}

fn items(v: &Value) -> &[Value] {
    match v {
        Value::Array(a) => a,
        _ => panic!("no list: {v:?}"),
    }
}

fn s(v: &Value) -> &str {
    match v {
        Value::Str(x) => x,
        _ => panic!("no string: {v:?}"),
    }
}

const PL: &str =
    "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;CLNSIG=Pathogenic";

fn hits() -> String {
    let row = |chrom: &str, pos: u64, gene: &str, gt: &str| {
        format!("{chrom}\t{pos}\t.\tC\tT\t.\tPASS\tGENEINFO={gene}:1;{PL}\tGT:GQ:DP\t{gt}:50:30\n")
    };
    [
        "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=20,DP=8\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            .to_owned(),
        row("chrX", 101_000_000, "DEMOX", "1/1"),
        row("chrX", 101_000_100, "DEMOH", "1"),
        row("chrX", 100_000, "DEMOP", "1/1"),
        row("chrY", 12_000_000, "DEMOY", "1/1"),
        row("chrM", 3_000, "DEMOM", "1/1"),
        row("chr1", 1_000_000, "DEMOA", "1/1"),
    ]
    .concat()
}

const DEEP: &str = "chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\tcall\tdetail\n\
chrX\t101000200\tG\tA\tDEMOD\tc.1-100G>A\t1\tno reference allele called (GT 1/1)\tGQ 50, DP 30\n\
chr2\t1000\tG\tA\tDEMOE\tc.1-100G>A\t2\thom\tGQ 50, DP 30\n";

const CONFLICTING: &str = "chrom\tpos\tref\talt\tgenotype\tgene\tclinvar_id\tstars\treview_status\tsubmissions\tplp_submissions\tcondition\tcondition_ids\tdp\tgq\tlow_confidence\n\
chrX\t101000300\tC\tT\thom\tDEMOC\t3\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\tDemo condition\t.\t30\t50\tno\n";

/// The ClinVar section's genotype words and the GT kept beside them, by
/// gene, for one declared sex and the measured (X, Y) copies, if any.
fn called(
    name: &str,
    sex: Option<&str>,
    measured: Option<(&str, &str)>,
) -> Vec<(String, String, Option<String>)> {
    let dir = scratch(name);
    if let Some((x, y)) = measured {
        put(
            &dir.join("indexcov/indexcov-indexcov.ped"),
            &format!(
                "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\nS\tS\t-9\t-9\t0\t-9\t{x}\t{y}\n"
            ),
        );
    }
    put(&dir.join("clinvar/S_clinvar_hits.vcf"), &hits());
    put(&dir.join("clinvar/S_clinvar_deep_intronic.tsv"), DEEP);
    put(&dir.join("clinvar/S_clinvar_conflicting.tsv"), CONFLICTING);
    let input = Input {
        sample: "S".into(),
        sample_dir: dir.to_str().unwrap().to_owned(),
        declared_sex: sex.map(str::to_owned),
        assets: repo().join("assets").to_str().unwrap().to_owned(),
        group: Group::B,
        tables: og_summary::collect::group_c::util::default_tables(),
    };
    let v = group_b::collect(&input).unwrap().to_json();
    let data = at(&v, &["sections", "clinvar", "data"]);
    let gt = |h: &Value| match h {
        Value::Object(m) => m.get("gt").map(|g| s(g).to_owned()),
        _ => None,
    };
    let mut out = Vec::new();
    for (path, key) in [
        (&["hits"][..], "genotype"),
        (&["deep_intronic"][..], "call"),
        (&["conflicting", "hits"][..], "genotype"),
    ] {
        for h in items(at(data, path)) {
            out.push((
                s(at(h, &["gene"])).to_owned(),
                s(at(h, &[key])).to_owned(),
                gt(h),
            ));
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    out.sort();
    out
}

/// The genotype words alone, by gene.
fn words(name: &str, sex: Option<&str>, measured: Option<(&str, &str)>) -> Vec<(String, String)> {
    called(name, sex, measured)
        .into_iter()
        .map(|(g, w, _)| (g, w))
        .collect()
}

fn expect(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
    let mut v: Vec<_> = pairs
        .iter()
        .map(|(g, w)| ((*g).to_owned(), (*w).to_owned()))
        .collect();
    v.sort();
    v
}

const UNCHANGED: [(&str, &str); 4] = [
    ("DEMOP", "hom"),
    ("DEMOM", "hom"),
    ("DEMOA", "hom"),
    ("DEMOE", "hom"),
];

fn unknown(gt: &str, chrom: &str) -> String {
    let gt = if gt.is_empty() {
        String::new()
    } else {
        format!("GT {gt}; ")
    };
    format!("no reference allele called ({gt}copies of {chrom} not known)")
}

/// Two measured copies: no copy count from the GT, and the GT kept.
fn two(gt: &str, chrom: &str) -> String {
    let gt = if gt.is_empty() {
        String::new()
    } else {
        format!("GT {gt}; ")
    };
    format!(
        "no reference allele called ({gt}two copies of {chrom} measured, but how the file was called there is not recorded)"
    )
}

fn check(got: Vec<(String, String)>, pairs: Vec<(&str, String)>) {
    let mut want: Vec<(&str, String)> = pairs;
    want.extend(UNCHANGED.map(|(g, w)| (g, w.to_owned())));
    let want: Vec<(&str, &str)> = want.iter().map(|(g, w)| (*g, w.as_str())).collect();
    assert_eq!(got, expect(&want));
}

#[test]
fn one_measured_copy_of_x_and_y_is_hemizygous_with_its_gt_kept() {
    let hemi = || "hemizygous".to_owned();
    let got = called("male", Some("male"), Some(("1.02", "0.97")));
    check(
        got.iter().map(|(g, w, _)| (g.clone(), w.clone())).collect(),
        vec![
            ("DEMOX", hemi()),
            ("DEMOH", hemi()),
            ("DEMOY", hemi()),
            ("DEMOD", hemi()),
            ("DEMOC", hemi()),
        ],
    );
    let gt = |gene: &str| {
        got.iter()
            .find(|(g, _, _)| g == gene)
            .and_then(|(_, _, gt)| gt.clone())
    };
    assert_eq!(gt("DEMOX").as_deref(), Some("1/1"));
    assert_eq!(gt("DEMOH").as_deref(), Some("1"));
    assert_eq!(gt("DEMOY").as_deref(), Some("1/1"));
    assert_eq!(gt("DEMOD").as_deref(), Some("1/1"));
    // An older step 06's `hom` carried no GT, and the PAR, chrM and
    // autosome rows need none beside their word.
    for gene in ["DEMOC", "DEMOP", "DEMOM", "DEMOA", "DEMOE"] {
        assert_eq!(gt(gene), None, "{gene}");
    }
}

/// An imported VCF, or one called before the declared sex changed, may
/// have been called with one copy of X even where two are measured: a
/// declared female is no record of how the file was called, so two
/// measured X never turn a no-reference call into `hom`.
#[test]
fn two_measured_x_are_not_two_called_copies_whatever_the_declared_sex() {
    for (name, sex) in [
        ("female", Some("female")),
        ("imported", None),
        ("male-xx", Some("male")),
    ] {
        let got = called(name, sex, Some(("1.98", "0.01")));
        check(
            got.iter().map(|(g, w, _)| (g.clone(), w.clone())).collect(),
            vec![
                ("DEMOX", two("1/1", "chrX")),
                ("DEMOH", two("1", "chrX")),
                // No Y measured: a declared female does not make two Y.
                ("DEMOY", unknown("1/1", "chrY")),
                ("DEMOD", two("1/1", "chrX")),
                ("DEMOC", two("", "chrX")),
            ],
        );
        let x = got.iter().find(|(g, _, _)| g == "DEMOX").unwrap();
        assert_eq!(x.2.as_deref(), Some("1/1"), "{name}");
    }
}

#[test]
fn a_declared_sex_without_a_measure_gives_no_copy_count() {
    for (name, sex) in [("male-unmeasured", Some("male")), ("unknown", None)] {
        check(
            words(name, sex, None),
            vec![
                ("DEMOX", unknown("1/1", "chrX")),
                ("DEMOH", unknown("1", "chrX")),
                ("DEMOY", unknown("1/1", "chrY")),
                ("DEMOD", unknown("1/1", "chrX")),
                ("DEMOC", unknown("", "chrX")),
            ],
        );
    }
}

#[test]
fn x_and_y_counts_are_read_apart() {
    // XYY: one X, two Y, called with one copy of each.
    check(
        words("xyy", Some("male"), Some(("1.0", "2.0"))),
        vec![
            ("DEMOX", "hemizygous".to_owned()),
            ("DEMOH", "hemizygous".to_owned()),
            ("DEMOY", two("1/1", "chrY")),
            ("DEMOD", "hemizygous".to_owned()),
            ("DEMOC", "hemizygous".to_owned()),
        ],
    );
    // XXY called with haploid X and Y: the 1/1 on two X says no count.
    check(
        words("xxy", Some("male"), Some(("2.0", "1.0"))),
        vec![
            ("DEMOX", two("1/1", "chrX")),
            ("DEMOH", two("1", "chrX")),
            ("DEMOY", "hemizygous".to_owned()),
            ("DEMOD", two("1/1", "chrX")),
            ("DEMOC", two("", "chrX")),
        ],
    );
}
