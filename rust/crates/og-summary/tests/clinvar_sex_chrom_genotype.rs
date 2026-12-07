//! A ClinVar hit on chrX or chrY outside the pseudoautosomal regions is
//! worded by the sample's X copies: a male's `1/1` (DeepVariant's haploid
//! encoding) and a haploid `1` are hemizygous, a female's `1/1` stays hom,
//! and a sample with no known sex gets no copy count. A PAR, chrM and an
//! autosome keep their words. The same rule covers the always-report and
//! the conflicting tables. Synthetic genes and positions.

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
chrX\t101000200\tG\tA\tDEMOD\tc.1-100G>A\t1\thom\tGQ 50, DP 30\n\
chr2\t1000\tG\tA\tDEMOE\tc.1-100G>A\t2\thom\tGQ 50, DP 30\n";

const CONFLICTING: &str = "chrom\tpos\tref\talt\tgenotype\tgene\tclinvar_id\tstars\treview_status\tsubmissions\tplp_submissions\tcondition\tcondition_ids\tdp\tgq\tlow_confidence\n\
chrX\t101000300\tC\tT\thom\tDEMOC\t3\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\tDemo condition\t.\t30\t50\tno\n";

/// The ClinVar section's genotype words, by gene, for one declared sex.
fn words(name: &str, sex: Option<&str>) -> Vec<(String, String)> {
    let dir = scratch(name);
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
    let mut out = Vec::new();
    for h in items(at(data, &["hits"])) {
        out.push((
            s(at(h, &["gene"])).to_owned(),
            s(at(h, &["genotype"])).to_owned(),
        ));
    }
    for h in items(at(data, &["deep_intronic"])) {
        out.push((
            s(at(h, &["gene"])).to_owned(),
            s(at(h, &["call"])).to_owned(),
        ));
    }
    for h in items(at(data, &["conflicting", "hits"])) {
        out.push((
            s(at(h, &["gene"])).to_owned(),
            s(at(h, &["genotype"])).to_owned(),
        ));
    }
    let _ = std::fs::remove_dir_all(&dir);
    out.sort();
    out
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

#[test]
fn a_male_one_copy_x_or_y_call_is_hemizygous() {
    let mut want = vec![
        ("DEMOX", "hemizygous"),
        ("DEMOH", "hemizygous"),
        ("DEMOY", "hemizygous"),
        ("DEMOD", "hemizygous"),
        ("DEMOC", "hemizygous"),
    ];
    want.extend(UNCHANGED);
    assert_eq!(words("male", Some("male")), expect(&want));
}

#[test]
fn a_female_hom_call_stays_hom() {
    let mut want = vec![
        ("DEMOX", "hom"),
        ("DEMOH", "hemizygous"),
        ("DEMOY", "hom"),
        ("DEMOD", "hom"),
        ("DEMOC", "hom"),
    ];
    want.extend(UNCHANGED);
    assert_eq!(words("female", Some("female")), expect(&want));
}

#[test]
fn an_unknown_sex_gives_no_copy_count() {
    let none = "no reference allele called (X and Y copies not known)";
    let mut want = vec![
        ("DEMOX", none),
        ("DEMOH", "hemizygous"),
        ("DEMOY", none),
        ("DEMOD", none),
        ("DEMOC", none),
    ];
    want.extend(UNCHANGED);
    assert_eq!(words("unknown", None), expect(&want));
}
