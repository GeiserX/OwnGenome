//! ExpansionHunter sizes the chrX repeats with the ploidy of the sex it was
//! run with: one count for `male`, two for `female`. When one of the
//! sample's own checks (step 33's table, step 16's indexcov ped) reads
//! another number of X chromosomes, a chrX count can hide or merge a copy.
//! A count in the usual range is then not graded, and a count outside it
//! stays in the list to review, as uncertain. The counts and the checks are
//! invented.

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
    with_checks(tag, vcf, qc, None)
}

/// `ped` is step 16's indexcov ped.
fn with_checks(tag: &str, vcf: &str, qc: Option<&str>, ped: Option<&str>) -> Value {
    let d = Dir::new(tag);
    let vcf = format!("{HEAD}{vcf}");
    d.put("S/expansion_hunter/S_eh.vcf", &vcf);
    d.put("S/expansion_hunter/S_eh_stranger.vcf", &vcf);
    if let Some(q) = qc {
        d.put("S/qc/S_sample_qc.tsv", q);
    }
    if let Some(p) = ped {
        d.put("S/indexcov/indexcov-indexcov.ped", p);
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
/// somalier's depth ratios of two X and one Y (one copy reads 0.5), over
/// enough chrY sites (MIN_Y_SITES) to name a karyotype.
const XXY: &str = "key\tvalue\ninferred_sex\tmale\nx_depth_ratio\t1.0\ny_depth_ratio\t0.5\nx_sites\t500\n\
     y_sites\t20\n";
/// Three X and no Y.
const XXX: &str = "key\tvalue\ninferred_sex\tfemale\nx_depth_ratio\t1.5\ny_depth_ratio\t0.0\nx_sites\t500\n\
     y_sites\t20\n";
const PED: &str =
    "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\n";

/// The held locus shows no grade, no threshold and no range.
fn not_graded(d: &Value, tag: &str) {
    let fmr1 = locus(d, "FMR1");
    assert_eq!(text(at(fmr1, &["clinical_status"])), "not_graded", "{tag}");
    let note = text(at(fmr1, &["clinical_note"]));
    assert!(note.starts_with("Not assessed: the number of X"), "{note}");
    for k in ["status", "normal_max", "pathologic_min", "zone"] {
        assert_eq!(text(at(fmr1, &[k])), "", "{tag} {k}: {fmr1:?}");
    }
    assert!(!flagged(d).contains(&"FMR1".to_owned()), "{tag}");
}

/// Two X by the checks, one count: a usual count is not graded, and the
/// reason names both sides and the way out. HTT on chr4 keeps its grade.
#[test]
fn a_usual_chrx_count_under_a_contradicted_sex_is_not_graded() {
    for (tag, gt, cn, qc, parts) in [
        (
            "female-as-male",
            "1",
            "30",
            FEMALE,
            ["one copy", "female (2 X chromosomes)", "as `female`"],
        ),
        (
            "xxy-as-male",
            "1",
            "30",
            XXY,
            ["one copy", "47,XXY (2 X chromosomes)", "as `female`"],
        ),
        (
            "male-as-female",
            "0/1",
            "30/30",
            MALE,
            ["two copies", "male (1 X chromosome)", "as `male`"],
        ),
        (
            "xxx-as-female",
            "0/1",
            "29/30",
            XXX,
            [
                "two copies",
                "47,XXX (3 X chromosomes)",
                "at most two copies",
            ],
        ),
    ] {
        let status = vec!["normal"; cn.split('/').count()].join(",");
        let d = expansions(tag, &records(gt, cn, &status), Some(qc));
        let why = text(at(&d, &["chrx_not_assessed"]));
        for part in parts {
            assert!(why.contains(part), "{tag} {part}: {why}");
        }
        not_graded(&d, tag);
        let htt = locus(&d, "HTT");
        assert_eq!(text(at(htt, &["status"])), "normal,normal");
        assert!(get(htt, "clinical_status").is_none(), "{htt:?}");
    }
}

/// A count outside the usual range is not dropped with the grades: a woman
/// sized as a man still shows her 60 CGG allele, as uncertain, in the list
/// to review. Stranger's word stays; the size reading made for one copy goes.
#[test]
fn an_expanded_chrx_count_under_a_contradicted_sex_stays_to_review() {
    for (tag, gt, cn, st, qc) in [
        ("premutation", "1", "60", "pre_mutation", FEMALE),
        ("gray-zone", "1", "50", "pre_mutation", FEMALE),
        ("full", "1", "250", "full_mutation", FEMALE),
        ("man-as-woman", "0/1", "30/60", "normal,pre_mutation", MALE),
    ] {
        let d = expansions(tag, &records(gt, cn, st), Some(qc));
        let fmr1 = locus(&d, "FMR1");
        assert_eq!(text(at(fmr1, &["clinical_status"])), "uncertain", "{tag}");
        assert_eq!(text(at(fmr1, &["status"])), st, "{tag}");
        assert_eq!(text(at(fmr1, &["zone"])), "", "{tag}");
        let note = text(at(fmr1, &["clinical_note"]));
        assert!(
            note.starts_with("A count at this locus is or may be outside the usual range"),
            "{tag}: {note}"
        );
        assert!(
            note.contains("clinical test") && note.contains("X chromosome"),
            "{note}"
        );
        assert!(get(fmr1, "clinical_allele_status").is_none(), "{fmr1:?}");
        assert!(flagged(&d).contains(&"FMR1".to_owned()), "{tag}");
    }
}

/// Controls: a sex that every check confirms, and no check at all, keep the
/// grades.
#[test]
fn a_confirmed_or_unchecked_sex_keeps_the_chrx_grades() {
    let both = format!("{PED}F\tS\t0\t0\t2\t-9\t2.0\t0.0\n");
    for (tag, gt, cn, qc, ped) in [
        ("male-as-male", "1", "60", Some(MALE), None),
        (
            "female-as-female",
            "0/1",
            "30/60",
            Some(FEMALE),
            Some(both.as_str()),
        ),
        ("no-check", "1", "60", None, None),
    ] {
        let d = with_checks(tag, &records(gt, cn, "pre_mutation"), qc, ped);
        assert!(get(&d, "chrx_not_assessed").is_none(), "{tag}: {d:?}");
        let fmr1 = locus(&d, "FMR1");
        assert_eq!(text(at(fmr1, &["clinical_status"])), "review", "{tag}");
        assert_eq!(text(at(fmr1, &["normal_max"])), "44", "{tag}");
        assert!(flagged(&d).contains(&"FMR1".to_owned()), "{tag}");
    }
}

/// Two checks that disagree settle nothing, so the count is held as well,
/// and the reason asks to settle the sex first.
#[test]
fn checks_that_disagree_hold_the_chrx_grades() {
    let ped = format!("{PED}F\tS\t0\t0\t2\t-9\t2.0\t0.0\n");
    let vcf = records("1", "30", "normal");
    let d = with_checks("checks-disagree", &vcf, Some(MALE), Some(&ped));
    let why = text(at(&d, &["chrx_not_assessed"]));
    assert!(why.contains("do not agree"), "{why}");
    not_graded(&d, "checks-disagree");
    // Control: the ped alone is enough to contradict the run.
    let d = with_checks("ped-alone", &vcf, None, Some(&ped));
    assert!(text(at(&d, &["chrx_not_assessed"])).contains("female (2 X chromosomes)"));
}

/// The TAF1 record is no gradable repeat and keeps its own reason; a locus
/// in a pseudoautosomal region has two copies in every sex.
#[test]
fn other_chrx_records_keep_their_own_reading() {
    let fmr1 = records("1", "30", "normal");
    let taf1 = fmr1
        .replace("=FMR1;", "=TAF1;")
        .replace("147912050", "71453054");
    let par = fmr1
        .replace("=FMR1;", "=PARX;")
        .replace("147912050", "2000000");
    let d = expansions("taf1-par", &format!("{fmr1}{taf1}{par}"), Some(FEMALE));
    assert!(text(at(locus(&d, "TAF1"), &["clinical_note"])).contains("TAF1 SVA insertion"));
    let par = locus(&d, "PARX");
    assert_eq!(text(at(par, &["status"])), "normal");
    assert!(get(par, "clinical_status").is_none(), "{par:?}");
}
