//! `og locityper report`: the authors' filter reads pass or fail only at
//! the HLA and KIR loci they calibrated it on. At CYP2D6 and FCGR it reads
//! "uncalibrated", never a green pass, and the reason says what the rule
//! alone would give there.
//!
//! Red first: before the fix a clean CYP2D6 call read "pass" and a far
//! one "fail", the same as at HLA-DQB1.

use std::fs;
use std::io::Write as _;
use std::num::NonZero;
use std::path::PathBuf;

/// The five loci of `assets/locityper_loci.bed`.
const BED: &str = "# the shipped loci
chr1\t161506761\t161681047\tFCGR
chr6\t32484347\t32593538\tHLA-DRB1
chr6\t32652603\t32669077\tHLA-DQB1
chr19\t54723153\t54868521\tKIR
chr22\t42122284\t42152960\tCYP2D6
";

/// A clean call: no warning, weighted distance 0.2, 12 of 900 reads
/// unexplained, with no `dist_type`: the minimizer distance the authors'
/// filter was set on (Locityper before 1.7.0).
const CLEAN: &str = r#"{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 0.2, "options": 120}"#;
/// The same call with a weighted distance of 31.5, above the authors' 30.
const FAR: &str = r#"{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 31.5, "options": 120}"#;
/// [`CLEAN`] and [`FAR`] as Locityper 1.7.0 and later write them from a
/// database with haplotype alignments: an edit distance.
const CLEAN_EDIT: &str = r#"{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 0.2, "options": 120, "dist_type": "edit"}"#;
const FAR_EDIT: &str = r#"{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 31.5, "options": 120, "dist_type": "edit"}"#;
/// [`CLEAN`] and [`FAR`] as Locityper 1.8.2 writes them when it uses
/// minimizer distances (`dist_type: "minim-div"`).
const CLEAN_MINIM_DIV: &str = r#"{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 0.2, "options": 120, "dist_type": "minim-div"}"#;
const FAR_MINIM_DIV: &str = r#"{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 31.5, "options": 120, "dist_type": "minim-div"}"#;

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let p =
            std::env::temp_dir().join(format!("og-i411-locityper-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p).unwrap();
        Dir(p)
    }

    fn p(&self, s: &str) -> String {
        self.0.join(s).to_str().unwrap().to_owned()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// `res.json.gz` and `success` of one locus, as Locityper 1.7.14 writes
/// them.
fn locus(root: &str, name: &str, json: &str) {
    let d = PathBuf::from(root).join("loci").join(name);
    fs::create_dir_all(&d).unwrap();
    let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::new(1).unwrap()).unwrap();
    w.write_all(json.as_bytes()).unwrap();
    fs::write(d.join("res.json.gz"), w.finish().unwrap()).unwrap();
    fs::write(d.join("success"), "").unwrap();
}

/// The verb on the five loci, each with `json(locus)`: (stdout, rows as
/// (locus, filter, reason)).
fn report(d: &Dir, json: fn(&str) -> &'static str) -> (String, Vec<[String; 3]>) {
    let bed = d.p("loci.bed");
    fs::write(&bed, BED).unwrap();
    let root = d.p("gt");
    for name in ["FCGR", "HLA-DRB1", "HLA-DQB1", "KIR", "CYP2D6"] {
        locus(&root, name, json(name));
    }
    let out = d.p("out.tsv");
    let args: Vec<String> = ["--gt-dir", &root, "--loci", &bed, "--out", &out]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = og_reports::locityper::cli(Some("report"), &args, &mut o, &mut e);
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&e));
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let (f, r) = (col("filter"), col("reason"));
    let rows = lines
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            assert_eq!(c.len(), 13, "{l}");
            [c[0].to_owned(), c[f].to_owned(), c[r].to_owned()]
        })
        .collect();
    (String::from_utf8(o).unwrap(), rows)
}

fn filters(rows: &[[String; 3]]) -> Vec<(&str, &str)> {
    rows.iter()
        .map(|r| (r[0].as_str(), r[1].as_str()))
        .collect()
}

#[test]
fn red_first_a_clean_cyp2d6_call_reads_uncalibrated_not_pass() {
    let d = Dir::new("clean");
    let (stdout, rows) = report(&d, |_| CLEAN);
    assert_eq!(
        filters(&rows),
        [
            ("FCGR", "uncalibrated"),
            ("HLA-DRB1", "pass"),
            ("HLA-DQB1", "pass"),
            ("KIR", "pass"),
            ("CYP2D6", "uncalibrated"),
        ]
    );
    for r in rows.iter().filter(|r| r[1] == "pass") {
        assert_eq!(r[2], ".", "{r:?}");
    }
    for r in rows.iter().filter(|r| r[1] == "uncalibrated") {
        assert_eq!(
            r[2],
            "the authors calibrated this filter on HLA and KIR loci only; by its rule alone it passes",
            "{r:?}"
        );
    }
    assert_eq!(
        stdout,
        "5 of 5 loci called, 3 pass the authors' filter, 2 uncalibrated (outside HLA and KIR)\n"
    );
}

#[test]
fn a_far_call_fails_at_hla_and_kir_and_reads_uncalibrated_elsewhere() {
    let d = Dir::new("far");
    let (stdout, rows) = report(&d, |_| FAR);
    assert_eq!(
        filters(&rows),
        [
            ("FCGR", "uncalibrated"),
            ("HLA-DRB1", "fail"),
            ("HLA-DQB1", "fail"),
            ("KIR", "fail"),
            ("CYP2D6", "uncalibrated"),
        ]
    );
    for r in &rows {
        let why = "weighted distance 31.50 is above 30";
        if r[1] == "fail" {
            assert_eq!(r[2], why, "{r:?}");
        } else {
            assert_eq!(
                r[2],
                format!(
                    "the authors calibrated this filter on HLA and KIR loci only; by its rule alone it fails: {why}"
                ),
                "{r:?}"
            );
        }
    }
    assert_eq!(
        stdout,
        "5 of 5 loci called, 0 pass the authors' filter, 2 uncalibrated (outside HLA and KIR)\n"
    );
}

#[test]
fn only_the_shipped_hla_and_kir_loci_by_name_and_region() {
    use og_reports::locityper::{CALIBRATED_LOCI, calibrated};
    for (l, r) in [
        ("HLA-DRB1", "chr6:32484348-32593538"),
        ("HLA-DQB1", "chr6:32652604-32669077"),
        ("KIR", "chr19:54723154-54868521"),
    ] {
        assert!(calibrated(l, r), "{l} {r}");
    }
    for (l, r) in [
        ("HLA-DRB1", "chr6:32484347-32593538"),
        ("HLA-A", "chr6:29941260-29945884"),
        ("HLA-X", "chr1:1000001-1050000"),
        ("KIR2DL1", "chr19:54723154-54868521"),
        ("CYP2D6", "chr22:42122285-42152960"),
        ("FCGR", "chr1:161506762-161681047"),
        ("", ""),
    ] {
        assert!(!calibrated(l, r), "{l} {r}");
    }
    // The list is the HLA and KIR rows of the shipped BED, no more, no less.
    let bed = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../assets/locityper_loci.bed"
    );
    let shipped: Vec<(String, String)> = fs::read_to_string(bed)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            let start: u64 = c[1].parse().unwrap();
            (c[3].to_owned(), format!("{}:{}-{}", c[0], start + 1, c[2]))
        })
        .filter(|(n, _)| n.starts_with("HLA-") || n.starts_with("KIR"))
        .collect();
    let listed: Vec<(String, String)> = CALIBRATED_LOCI
        .iter()
        .map(|(n, r)| ((*n).to_owned(), (*r).to_owned()))
        .collect();
    assert_eq!(listed, shipped);
}

#[test]
fn only_hla_and_kir_calls_count_as_passing() {
    // With every locus clean, HLA-DQB1 alone passes: the CYP2D6 row adds
    // nothing to the pass count.
    let d = Dir::new("mixed");
    let (stdout, rows) = report(&d, |l| if l == "HLA-DQB1" { CLEAN } else { FAR });
    assert_eq!(
        filters(&rows),
        [
            ("FCGR", "uncalibrated"),
            ("HLA-DRB1", "fail"),
            ("HLA-DQB1", "pass"),
            ("KIR", "fail"),
            ("CYP2D6", "uncalibrated"),
        ]
    );
    assert!(
        stdout.starts_with("5 of 5 loci called, 1 pass the authors' filter, 2 uncalibrated"),
        "{stdout}"
    );
}

/// The cut of 30 was set on a minimizer distance: an edit distance at HLA
/// and KIR reads uncalibrated, never a pass, saying what the rule alone gives.
#[test]
fn an_edit_distance_leaves_hla_and_kir_uncalibrated() {
    let d = Dir::new("edit");
    let (stdout, rows) = report(&d, |_| CLEAN_EDIT);
    assert!(rows.iter().all(|r| r[1] == "uncalibrated"), "{rows:?}");
    let edit = "the authors set this filter on a minimizer distance, and this weighted distance is an edit distance (dist_type edit)";
    for r in rows
        .iter()
        .filter(|r| r[0].starts_with("HLA-") || r[0] == "KIR")
    {
        assert_eq!(
            r[2],
            format!("{edit}; by its rule alone it passes"),
            "{r:?}"
        );
    }
    assert_eq!(
        stdout,
        "5 of 5 loci called, 0 pass the authors' filter, 2 uncalibrated (outside HLA and KIR), \
         3 uncalibrated (HLA and KIR on another distance)\n"
    );
    let d = Dir::new("edit-far");
    let (_, rows) = report(&d, |_| FAR_EDIT);
    let hla = rows.iter().find(|r| r[0] == "HLA-DQB1").unwrap();
    assert_eq!(hla[1], "uncalibrated");
    assert_eq!(
        hla[2],
        format!("{edit}; by its rule alone it fails: weighted distance 31.50 is above 30")
    );
}

/// Locityper 1.8.2 writes `dist_type: "minim-div"` for minimizer distances:
/// keep `uncalibrated` at HLA and KIR, and explain that this output has not
/// been validated against the 0.17.3 cut rather than claiming it is not a
/// distance the authors used.
#[test]
fn minim_div_reads_uncalibrated_as_unvalidated_minimizer_distance() {
    let d = Dir::new("minim-div");
    let (_, rows) = report(&d, |_| CLEAN_MINIM_DIV);
    assert!(rows.iter().all(|r| r[1] == "uncalibrated"), "{rows:?}");
    let minim = "the authors calibrated this filter on Locityper 0.17.3, and this minimizer distance (dist_type minim-div) has not been validated against that cut";
    for r in rows
        .iter()
        .filter(|r| r[0].starts_with("HLA-") || r[0] == "KIR")
    {
        assert!(!r[2].contains("not one the authors used"), "{r:?}");
        assert_eq!(
            r[2],
            format!("{minim}; by its rule alone it passes"),
            "{r:?}"
        );
    }
    let d = Dir::new("minim-div-far");
    let (_, rows) = report(&d, |_| FAR_MINIM_DIV);
    let hla = rows.iter().find(|r| r[0] == "HLA-DQB1").unwrap();
    assert_eq!(hla[1], "uncalibrated");
    assert_eq!(
        hla[2],
        format!("{minim}; by its rule alone it fails: weighted distance 31.50 is above 30")
    );
}

/// A locus of the user's own list (`LOCITYPER_LOCI`) is calibrated only when
/// its name and coordinates are those of a shipped HLA or KIR locus: an HLA
/// name on another region, or a shipped name moved, reads uncalibrated.
#[test]
fn a_custom_locus_with_an_hla_or_kir_name_is_not_calibrated() {
    let d = Dir::new("custom");
    let bed = d.p("loci.bed");
    fs::write(
        &bed,
        "chr6\t32484347\t32593538\tHLA-DRB1\n\
         chr1\t1000000\t1050000\tHLA-X\n\
         chr6\t32700000\t32710000\tHLA-DQB1\n\
         chr19\t54723153\t54868521\tKIR2DL1\n",
    )
    .unwrap();
    let root = d.p("gt");
    for name in ["HLA-DRB1", "HLA-X", "HLA-DQB1", "KIR2DL1"] {
        locus(&root, name, CLEAN);
    }
    let out = d.p("out.tsv");
    let args: Vec<String> = ["--gt-dir", &root, "--loci", &bed, "--out", &out]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = og_reports::locityper::cli(Some("report"), &args, &mut o, &mut e);
    assert_eq!(code, 0, "{}", String::from_utf8_lossy(&e));
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let f = head.iter().position(|h| *h == "filter").unwrap();
    let got: Vec<(String, String)> = lines
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[0].to_owned(), c[f].to_owned())
        })
        .collect();
    let want = [
        ("HLA-DRB1", "pass"),
        ("HLA-X", "uncalibrated"),
        ("HLA-DQB1", "uncalibrated"),
        ("KIR2DL1", "uncalibrated"),
    ];
    assert_eq!(
        got,
        want.map(|(l, f)| (l.to_owned(), f.to_owned())).to_vec()
    );
    assert_eq!(
        String::from_utf8(o).unwrap(),
        "4 of 4 loci called, 1 pass the authors' filter, 3 uncalibrated (outside HLA and KIR)\n"
    );
}
