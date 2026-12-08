//! ExpansionHunter sizes the chrX repeats with the ploidy of the sex it was
//! run with: one copy for `male`, two for `female`. `og summary collect`
//! saves that sex as `chrx_genotyped_as`. When the sample's own checks
//! (step 33's table, step 16's indexcov ped) infer another number of X
//! chromosomes, a chrX count can hide or merge an allele: every chrX locus
//! outside the pseudoautosomal regions is then not assessed, instead of
//! being graded. The counts and the checks are invented.

use og_summary::collect::{Group, Input, collect};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const HEAD: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const FMT: &str = "GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR:LC";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let p = std::env::temp_dir().join(format!(
            "og-summary-chrx-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        Dir(p)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).display().to_string()
    }

    fn put(&self, name: &str, body: &str) {
        let p = self.0.join(name);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// FMR1 on chrX (one count: haploid, two: diploid) and HTT on chr4.
fn records(fmr1_gt: &str, fmr1_cn: &str, fmr1_status: &str) -> String {
    let n = fmr1_cn.split('/').count();
    let each = |v: &str| vec![v; n].join("/");
    let ci = fmr1_cn
        .split('/')
        .map(|c| format!("{c}-{c}"))
        .collect::<Vec<_>>()
        .join("/");
    format!(
        "chrX\t147912050\t.\tC\t<STR30>\t.\tPASS\tEND=147912110;REPID=FMR1;VARID=FMR1;\
         STR_STATUS={fmr1_status};STR_NORMAL_MAX=44;STR_PATHOLOGIC_MIN=201\t{FMT}\t\
         {fmr1_gt}:{}:{fmr1_cn}:{ci}:{}:{}:{}:30.0\n\
         chr4\t3074877\t.\tC\t<STR17>\t.\tPASS\tEND=3074940;REPID=HTT;VARID=HTT;\
         STR_STATUS=normal,normal;STR_NORMAL_MAX=26;STR_PATHOLOGIC_MIN=36\t{FMT}\t\
         0/1:SPANNING/SPANNING:17/19:17-17/19-19:12/12:0/0:0/0:30.0\n",
        each("SPANNING"),
        each("12"),
        each("0"),
        each("0"),
    )
}

/// The expansions section of one sample folder: `qc` is step 33's table.
fn expansions(tag: &str, vcf: &str, qc: Option<&str>) -> Value {
    let d = Dir::new(tag);
    let vcf = format!("{HEAD}{vcf}");
    d.put("S/expansion_hunter/S_eh.vcf", &vcf);
    d.put("S/expansion_hunter/S_eh_stranger.vcf", &vcf);
    if let Some(q) = qc {
        d.put("S/qc/S_sample_qc.tsv", q);
    }
    let input = Input {
        sample: "S".into(),
        sample_dir: d.path("S"),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::C,
        tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
    };
    let v = collect(&input).unwrap().to_json();
    let sec = at(&v, &["sections", "expansions"]).clone();
    assert_eq!(at(&sec, &["state"]), &Value::Str("ok".into()), "{sec:?}");
    at(&sec, &["data"]).clone()
}

fn at<'a>(v: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k).unwrap_or_else(|| panic!("no {k} in {v:?}")),
        _ => panic!("{k} of {v:?}"),
    })
}

fn get<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(k),
        _ => None,
    }
}

fn text(v: &Value) -> &str {
    match v {
        Value::Str(s) => s,
        other => panic!("not a string: {other:?}"),
    }
}

fn locus<'a>(d: &'a Value, name: &str) -> &'a Value {
    match at(d, &["loci"]) {
        Value::Array(xs) => xs
            .iter()
            .find(|x| text(at(x, &["locus"])) == name)
            .unwrap_or_else(|| panic!("no {name}")),
        other => panic!("loci: {other:?}"),
    }
}

fn flagged(d: &Value) -> Vec<String> {
    match get(d, "flagged") {
        Some(Value::Array(xs)) => xs.iter().map(|x| text(at(x, &["locus"])).into()).collect(),
        _ => Vec::new(),
    }
}

const FEMALE: &str = "key\tvalue\ninferred_sex\tfemale\n";
const MALE: &str = "key\tvalue\ninferred_sex\tmale\n";
/// somalier's depth ratios of two X and one Y (one copy reads 0.5).
const XXY: &str =
    "key\tvalue\ninferred_sex\tmale\nx_depth_ratio\t1.0\ny_depth_ratio\t0.5\nx_sites\t500\n";

/// A sample whose checks infer two X, genotyped as male (one FMR1 copy):
/// FMR1 is not assessed and leaves the flagged list; HTT is graded.
#[test]
fn a_female_sample_genotyped_as_male_leaves_chrx_unassessed() {
    let d = expansions(
        "female-as-male",
        &records("1", "60", "pre_mutation"),
        Some(FEMALE),
    );
    assert_eq!(text(at(&d, &["chrx_genotyped_as"])), "male");
    let why = text(at(&d, &["chrx_not_assessed"]));
    assert!(why.contains("as male (one copy)"), "{why}");
    assert!(why.contains("female (2 X)"), "{why}");
    let fmr1 = locus(&d, "FMR1");
    assert_eq!(text(at(fmr1, &["clinical_status"])), "not_graded");
    assert_eq!(text(at(fmr1, &["status"])), "");
    assert_eq!(text(at(fmr1, &["not_graded"])), why);
    assert_eq!(text(at(fmr1, &["zone"])), "");
    assert!(
        !flagged(&d).contains(&"FMR1".to_owned()),
        "{:?}",
        flagged(&d)
    );
    let htt = locus(&d, "HTT");
    assert_eq!(text(at(htt, &["status"])), "normal,normal");
    assert!(get(htt, "not_graded").is_none(), "{htt:?}");
}

/// Controls: a male genotyped as male, a female as female, and a sample
/// with no sex check keep their grades, and say how chrX was genotyped.
#[test]
fn a_matching_or_unknown_sex_keeps_the_chrx_grades() {
    for (tag, gt, cn, qc, sex) in [
        ("male-as-male", "1", "60", Some(MALE), "male"),
        ("female-as-female", "0/1", "30/60", Some(FEMALE), "female"),
        ("no-check", "1", "60", None, "male"),
    ] {
        let d = expansions(tag, &records(gt, cn, "pre_mutation"), qc);
        assert_eq!(text(at(&d, &["chrx_genotyped_as"])), sex, "{tag}");
        assert!(get(&d, "chrx_not_assessed").is_none(), "{tag}: {d:?}");
        let fmr1 = locus(&d, "FMR1");
        assert_eq!(text(at(fmr1, &["status"])), "pre_mutation", "{tag}");
        assert_ne!(text(at(fmr1, &["clinical_status"])), "not_graded", "{tag}");
        assert!(flagged(&d).contains(&"FMR1".to_owned()), "{tag}");
    }
}

/// 47,XXY: two X although the inferred sex is male. Genotyped as male, its
/// chrX loci are not assessed, and the reason names the karyotype. One X
/// genotyped as female is not assessed either.
#[test]
fn a_karyotype_or_one_x_that_disagrees_is_not_assessed() {
    let d = expansions("xxy", &records("1", "30", "normal"), Some(XXY));
    let why = text(at(&d, &["chrx_not_assessed"]));
    assert!(why.contains("47,XXY (2 X)"), "{why}");
    assert_eq!(
        text(at(locus(&d, "FMR1"), &["clinical_status"])),
        "not_graded"
    );

    let d = expansions(
        "male-as-female",
        &records("0/1", "30/30", "normal"),
        Some(MALE),
    );
    assert_eq!(text(at(&d, &["chrx_genotyped_as"])), "female");
    let why = text(at(&d, &["chrx_not_assessed"]));
    assert!(why.contains("as female (two copies)"), "{why}");
    assert!(why.contains("male (1 X)"), "{why}");
    assert_eq!(text(at(locus(&d, "FMR1"), &["status"])), "");
}
