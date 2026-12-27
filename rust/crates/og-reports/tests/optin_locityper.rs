//! `og locityper report` (step 53): the table from what Locityper genotype
//! wrote. Moved from tests/test_locityper_report.py (its cases 1 to 4 and
//! 6); the summary's reading is in og-summary's `tests/optin_summary.rs`,
//! the report lines in og-render's `tests/optin_report.rs`, and run-all.sh's
//! plan and the DONE guards (cases 7 to 9) in the fake-docker case
//! `tests/fake-docker/port-report-optin-locityper.sh`.
//!
//! The output folders are made up per case, in the layout Locityper 1.7.14
//! writes (`loci/<locus>/res.json.gz`, a `success` file beside each
//! finished locus).

use std::collections::HashMap;
use std::fs;
use std::io::Write as _;
use std::num::NonZero;
use std::path::PathBuf;

const COLUMNS: &str = "locus\tregion\tstatus\tgenotype\thaplotype_1\thaplotype_2\tquality\ttotal_reads\tunexplained_reads\tweighted_distance\twarnings\tfilter\treason";
const BED: &str = "# a comment line
chr6\t32652603\t32669077\tHLA-DQB1
chr22\t42122284\t42152960\tCYP2D6
chr1\t161506761\t161681047\tFCGR
";

/// A gzip file, as Locityper writes `res.json.gz`.
fn gz(data: &[u8]) -> Vec<u8> {
    let mut w = og_io::bgzf::Writer::new(Vec::new(), NonZero::new(1).unwrap()).unwrap();
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

/// One `res.json.gz` body; `None` leaves a key out.
struct Res {
    genotype: &'static str,
    total: Option<&'static str>,
    unexpl: Option<&'static str>,
    wd: Option<&'static str>,
    warnings: Option<&'static str>,
}

fn res() -> Res {
    Res {
        genotype: "HG00733.1,NA19240.2",
        total: Some("900"),
        unexpl: Some("12"),
        wd: Some("0.2"),
        warnings: None,
    }
}

impl Res {
    fn json(&self, pad: bool) -> String {
        let mut f = vec![
            format!("\"genotype\": \"{}\"", self.genotype),
            "\"quality\": 27.8".into(),
        ];
        for (k, v) in [
            ("total_reads", self.total),
            ("unexpl_reads", self.unexpl),
            ("weight_dist", self.wd),
            ("warnings", self.warnings),
        ] {
            if let Some(v) = v {
                f.push(format!("\"{k}\": {v}"));
            }
        }
        f.push("\"options\": 120".into());
        if pad {
            f.push(format!("\"pad\": \"{}\"", "x".repeat(4000)));
        }
        format!("{{{}}}", f.join(", "))
    }
}

/// What `res.json.gz` holds.
enum Body {
    None,
    Res(Res),
    Raw(&'static [u8]),
    /// Cut in half, as a full disk leaves it.
    Truncated(Res),
    /// Its deflate body corrupt.
    Damaged(Res),
}

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d =
            std::env::temp_dir().join(format!("og-optin-locityper-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn p(&self, n: &str) -> String {
        self.0.join(n).to_str().unwrap().to_owned()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn gt_dir(root: &str, locus: &str, body: Body, success: bool) {
    let d = PathBuf::from(root).join("loci").join(locus);
    fs::create_dir_all(&d).unwrap();
    let bytes = match body {
        Body::None => None,
        Body::Res(r) => Some(gz(r.json(false).as_bytes())),
        Body::Raw(b) => Some(gz(b)),
        Body::Truncated(r) => {
            let w = gz(r.json(false).as_bytes());
            Some(w[..w.len() / 2].to_vec())
        }
        Body::Damaged(r) => {
            let mut w = gz(r.json(true).as_bytes());
            // Past the 18-byte BGZF header: the deflate data itself.
            for b in &mut w[20..40] {
                *b ^= 0xFF;
            }
            Some(w)
        }
    };
    if let Some(b) = bytes {
        fs::write(d.join("res.json.gz"), b).unwrap();
    }
    if success {
        fs::write(d.join("success"), "").unwrap();
    }
}

fn og(args: &[&str]) -> (u8, String, String) {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = og_reports::locityper::cli(Some("report"), &args, &mut o, &mut e);
    (
        code,
        String::from_utf8(o).unwrap(),
        String::from_utf8(e).unwrap(),
    )
}

type Row = HashMap<String, String>;

fn table(text: &str) -> Vec<Row> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            head.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| ((*k).to_owned(), v.to_owned()))
                .collect()
        })
        .collect()
}

/// The verb on HLA-DQB1 alone, a locus the authors calibrated their
/// filter on: its row. (CYP2D6 and FCGR read "uncalibrated", tested in
/// `i411_locityper_uncalibrated.rs`.)
fn og_row(d: &Dir, n: usize, body: Body, success: bool, exit_code: i64) -> Row {
    let root = d.p(&format!("c{n}"));
    gt_dir(&root, "HLA-DQB1", body, success);
    let bed = d.p(&format!("c{n}.bed"));
    fs::write(&bed, "chr6\t32652603\t32669077\tHLA-DQB1\n").unwrap();
    let out = d.p(&format!("c{n}.tsv"));
    let (code, _, err) = og(&[
        "--gt-dir",
        &root,
        "--loci",
        &bed,
        "--exit-code",
        &exit_code.to_string(),
        "--out",
        &out,
    ]);
    assert_eq!(code, 0, "{err}");
    table(&fs::read_to_string(&out).unwrap()).remove(0)
}

/// The control: a reading whose filter passes every called locus.
fn pass_everything(d: &Dir, n: usize, body: Body, success: bool, exit_code: i64) -> Row {
    let mut r = og_row(d, n, body, success, exit_code);
    if r["status"] == "called" {
        r.insert("filter".into(), "pass".into());
        r.insert("reason".into(), ".".into());
    }
    r
}

type Read = fn(&Dir, usize, Body, bool, i64) -> Row;

/// At a locus where the authors' filter is calibrated, a passing row reads
/// as a result, so it needs Locityper's own quality of the genotype: no
/// quality, one that is no number, and a quality of 0 give no call. A locus
/// of the user's own list keeps what Locityper gave, as "uncalibrated".
#[test]
fn a_calibrated_locus_without_a_positive_quality_is_not_called() {
    use og_reports::locityper::{LocusRow, row_for};
    let body = |quality: &str| {
        format!(
            r#"{{"genotype": "HG00733.1,NA19240.2"{quality}, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 0.2, "options": 120}}"#
        )
    };
    let d = Dir::new("quality");
    let row = |n: usize, locus: &str, region: &str, quality: &str| {
        let root = d.p(&format!("gt{n}"));
        let dir = PathBuf::from(&root).join("loci").join(locus);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("res.json.gz"), gz(body(quality).as_bytes())).unwrap();
        fs::write(dir.join("success"), "").unwrap();
        row_for(locus, region, &root, 0)
    };
    let hla = ("HLA-DQB1", "chr6:32652604-32669077");
    let own = ("CYP2D6", "chr22:42122285-42152960");
    for (n, (quality, shown)) in [
        ("", "none"),
        (r#", "quality": null"#, "none"),
        (r#", "quality": "high""#, "none"),
        (r#", "quality": NaN"#, "none"),
        (r#", "quality": 0"#, "0.0"),
        (r#", "quality": 0.0"#, "0.0"),
        (r#", "quality": "0""#, "0.0"),
        (r#", "quality": -3"#, "-3.0"),
    ]
    .into_iter()
    .enumerate()
    {
        match row(n, hla.0, hla.1, quality) {
            LocusRow::NotCalled { reason, .. } => assert_eq!(
                reason,
                format!(
                    "Locityper gave no genotype quality above 0 at this locus ({shown}), so its genotype is not a result"
                ),
                "{quality}"
            ),
            other => panic!("{quality}: {other:?}"),
        }
        // The same result at a locus of the user's own list stays a row.
        assert!(
            matches!(row(100 + n, own.0, own.1, quality), LocusRow::Called { .. }),
            "{quality}"
        );
    }
    // The control: a quality above 0, however low, is Locityper's call.
    for (n, quality) in [
        r#", "quality": 5.4"#,
        r#", "quality": 0.1"#,
        r#", "quality": "27.8""#,
    ]
    .into_iter()
    .enumerate()
    {
        assert!(
            matches!(row(200 + n, hla.0, hla.1, quality), LocusRow::Called { .. }),
            "{quality}"
        );
    }
}

/// JSON `true` is not the number 1 and `false` is not 0: a Boolean is no
/// quality and no distance. At each calibrated locus a Boolean quality is
/// no call, and a Boolean distance is no pass.
#[test]
fn a_boolean_is_no_quality_and_no_distance() {
    use og_reports::locityper::{Filter, LocusRow, row_for};
    let body = |quality: &str, dist: &str| {
        format!(
            r#"{{"genotype": "HG00733.1,NA19240.2", "quality": {quality}, "total_reads": 900, "unexpl_reads": 12, "weight_dist": {dist}, "options": 120}}"#
        )
    };
    let d = Dir::new("boolean");
    let mut n = 0;
    let mut row = |locus: &str, region: &str, body: String| {
        n += 1;
        let root = d.p(&format!("gt{n}"));
        let dir = PathBuf::from(&root).join("loci").join(locus);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("res.json.gz"), gz(body.as_bytes())).unwrap();
        fs::write(dir.join("success"), "").unwrap();
        row_for(locus, region, &root, 0)
    };
    for (locus, region) in [
        ("HLA-DRB1", "chr6:32484348-32593538"),
        ("HLA-DQB1", "chr6:32652604-32669077"),
        ("KIR", "chr19:54723154-54868521"),
    ] {
        for boolean in ["true", "false"] {
            match row(locus, region, body(boolean, "0.2")) {
                LocusRow::NotCalled { reason, .. } => assert_eq!(
                    reason,
                    "Locityper gave no genotype quality above 0 at this locus (none), so its genotype is not a result",
                    "{locus} {boolean}"
                ),
                other => panic!("{locus} quality {boolean}: {other:?}"),
            }
            match row(locus, region, body("27.8", boolean)) {
                LocusRow::Called {
                    weight_dist,
                    filter,
                    ..
                } => {
                    assert_eq!(weight_dist, ".", "{locus} {boolean}");
                    assert!(matches!(filter, Filter::Fail(_)), "{locus}: {filter:?}");
                }
                other => panic!("{locus} distance {boolean}: {other:?}"),
            }
        }
        // The control: the numbers a Boolean was read as.
        match row(locus, region, body("1", "1")) {
            LocusRow::Called {
                quality,
                weight_dist,
                filter,
                ..
            } => {
                assert_eq!((quality.as_str(), weight_dist.as_str()), ("1.0", "1.000"));
                assert!(matches!(filter, Filter::Pass), "{locus}: {filter:?}");
            }
            other => panic!("{locus}: {other:?}"),
        }
    }
}

/// A distance is a finite number, zero or more. A negative one, or an
/// infinity, is no pass at any calibrated locus: it is below the limit by
/// the comparison alone. The control is the distances 0 and 1.
#[test]
fn a_distance_below_zero_or_infinite_is_no_pass() {
    use og_reports::locityper::{Filter, LocusRow, row_for};
    let body = |dist: &str| {
        format!(
            r#"{{"genotype": "HG00733.1,NA19240.2", "quality": 27.8, "total_reads": 900, "unexpl_reads": 12, "weight_dist": {dist}, "options": 120}}"#
        )
    };
    let d = Dir::new("distance");
    let mut n = 0;
    let mut row = |locus: &str, region: &str, body: String| {
        n += 1;
        let root = d.p(&format!("gt{n}"));
        let dir = PathBuf::from(&root).join("loci").join(locus);
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("res.json.gz"), gz(body.as_bytes())).unwrap();
        fs::write(dir.join("success"), "").unwrap();
        row_for(locus, region, &root, 0)
    };
    for (locus, region) in [
        ("HLA-DRB1", "chr6:32484348-32593538"),
        ("HLA-DQB1", "chr6:32652604-32669077"),
        ("KIR", "chr19:54723154-54868521"),
    ] {
        for dist in ["-1", "-0.001", "-1e300", r#""-inf""#, r#""inf""#, r#""-1""#] {
            match row(locus, region, body(dist)) {
                LocusRow::Called {
                    filter: Filter::Fail(why),
                    ..
                } => assert!(
                    why.iter()
                        .any(|w| w.ends_with("is not a finite number, zero or more")),
                    "{locus} {dist}: {why:?}"
                ),
                other => panic!("{locus} distance {dist}: {other:?}"),
            }
        }
        for dist in ["0", "1", "0.0", "-0.0", r#""0.5""#, "30"] {
            match row(locus, region, body(dist)) {
                LocusRow::Called { filter, .. } => {
                    assert!(matches!(filter, Filter::Pass), "{locus} {dist}: {filter:?}");
                }
                other => panic!("{locus} distance {dist}: {other:?}"),
            }
        }
    }
}

/// A called row never shows the quality of a row that is not called: a
/// quality above 0 that one decimal would show as `0.0` keeps the decimals
/// that show its first digit. Every other quality keeps one decimal.
#[test]
fn a_small_positive_quality_is_shown_with_its_first_digit() {
    use og_reports::locityper::{Filter, LocusRow, row_for};
    let d = Dir::new("small-quality");
    for (n, (given, shown)) in [
        ("0.001", "0.001"),
        ("0.04", "0.04"),
        ("0.0004", "0.0004"),
        ("0.00123", "0.001"),
        ("1e-9", "0.000000001"),
        ("1e-300", "1e-300"),
        (r#""0.001""#, "0.001"),
        ("0.1", "0.1"),
        ("0.26", "0.3"),
        ("5.44", "5.4"),
        ("27.8", "27.8"),
        ("3", "3.0"),
    ]
    .into_iter()
    .enumerate()
    {
        let root = d.p(&format!("gt{n}"));
        let locus = "HLA-DQB1";
        let dir = PathBuf::from(&root).join("loci").join(locus);
        fs::create_dir_all(&dir).unwrap();
        let body = format!(
            r#"{{"genotype": "HG00733.1,NA19240.2", "quality": {given}, "total_reads": 900, "unexpl_reads": 12, "weight_dist": 0.2, "options": 120}}"#
        );
        fs::write(dir.join("res.json.gz"), gz(body.as_bytes())).unwrap();
        fs::write(dir.join("success"), "").unwrap();
        match row_for(locus, "chr6:32652604-32669077", &root, 0) {
            LocusRow::Called {
                quality, filter, ..
            } => {
                assert_eq!(quality, shown, "{given}");
                assert!(matches!(filter, Filter::Pass), "{given}: {filter:?}");
            }
            other => panic!("{given}: {other:?}"),
        }
    }
}

/// (description, held) of cases 1 to 3, read with `read`.
fn cases(read: Read, d: &Dir) -> Vec<(&'static str, bool, Row)> {
    let mut n = 0;
    let mut row = |body: Body, success: bool, exit_code: i64| {
        n += 1;
        read(d, n, body, success, exit_code)
    };
    let mut out = Vec::new();
    let r = row(Body::Res(res()), true, 0);
    out.push((
        "1. a clean call is called and passes, both haplotypes in their columns",
        r["status"] == "called"
            && r["filter"] == "pass"
            && r["haplotype_1"] == "HG00733.1"
            && r["haplotype_2"] == "NA19240.2"
            && r["quality"] == "27.8"
            && r["weighted_distance"] == "0.200"
            && r["reason"] == ".",
        r,
    ));
    let r = row(
        Body::Res(Res {
            wd: Some("31.5"),
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "2. a weighted distance above 30 fails, saying so",
        r["filter"] == "fail" && r["reason"].contains("weighted distance 31.50"),
        r,
    ));
    let r = row(
        Body::Res(Res {
            total: Some("3000"),
            unexpl: Some("1200"),
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "2. 1200 of 3000 unexplained reads fails",
        r["filter"] == "fail" && r["reason"].contains("1200 of 3000"),
        r,
    ));
    let r = row(
        Body::Res(Res {
            total: Some("10000"),
            unexpl: Some("1500"),
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "2. 1500 of 10000 unexplained reads passes (under 20%)",
        r["filter"] == "pass",
        r,
    ));
    let r = row(
        Body::Res(Res {
            warnings: Some("[\"UnexplainedReads\"]"),
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "2. a Locityper warning fails, naming it",
        r["filter"] == "fail"
            && r["warnings"] == "UnexplainedReads"
            && r["reason"].contains("UnexplainedReads"),
        r,
    ));
    let r = row(Body::Res(Res { wd: None, ..res() }), true, 0);
    out.push((
        "2. no weighted distance fails, pointing at locityper augment",
        r["filter"] == "fail" && r["reason"].contains("augment") && r["weighted_distance"] == ".",
        r,
    ));
    let r = row(
        Body::Res(Res {
            total: None,
            unexpl: None,
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "2. no read counts fails, saying so, and the counts read '.' (not 0 of 0)",
        r["filter"] == "fail"
            && r["reason"].contains("no read counts")
            && r["total_reads"] == "."
            && r["unexplained_reads"] == ".",
        r,
    ));
    let r = row(
        Body::Res(Res {
            total: Some("null"),
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "2. a null total_reads fails too",
        r["filter"] == "fail" && r["reason"].contains("no read counts"),
        r,
    ));
    let r = row(Body::Res(res()), false, 101);
    out.push((
        "3. no success file: not called, with Locityper's exit code",
        r["status"] == "not called"
            && r["reason"].contains("exit code 101")
            && r["genotype"] == "."
            && r["filter"] == ".",
        r,
    ));
    let r = row(Body::None, true, 0);
    out.push((
        "3. no res.json.gz: not called",
        r["status"] == "not called" && r["reason"].contains("no result"),
        r,
    ));
    let r = row(
        Body::Res(Res {
            genotype: "HG00733.1",
            ..res()
        }),
        true,
        0,
    );
    out.push((
        "3. one haplotype only: not called",
        r["status"] == "not called" && r["reason"].contains("no diploid"),
        r,
    ));
    for (what, body) in [
        (
            "3. an unreadable res.json.gz: not called",
            Body::Raw(b"{not json"),
        ),
        (
            "3. a truncated res.json.gz: not called, the table still written",
            Body::Truncated(res()),
        ),
        (
            "3. a corrupt deflate body: not called, the table still written",
            Body::Damaged(res()),
        ),
    ] {
        let r = row(body, true, 0);
        out.push((
            what,
            r["status"] == "not called" && r["reason"].contains("cannot be read"),
            r,
        ));
    }
    out
}

#[test]
fn the_filter_and_what_is_not_called() {
    let d = Dir::new("cases");
    let failed: Vec<String> = cases(og_row, &d)
        .into_iter()
        .filter(|c| !c.1)
        .map(|c| format!("{}: {:?}", c.0, c.2))
        .collect();
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn control_a_reading_that_passes_everything_fails_the_filter_cases() {
    let d = Dir::new("control");
    let failed: Vec<&str> = cases(pass_everything, &d)
        .into_iter()
        .filter(|c| !c.1)
        .map(|c| c.0)
        .collect();
    assert!(failed.iter().any(|x| x.starts_with("2.")), "{failed:?}");
}

#[test]
fn the_cli_writes_a_row_per_bed_locus_in_order() {
    let d = Dir::new("cli");
    let bed = d.p("loci.bed");
    fs::write(&bed, BED).unwrap();
    let root = d.p("gt");
    gt_dir(
        &root,
        "CYP2D6",
        Body::Res(Res {
            wd: Some("50"),
            ..res()
        }),
        true,
    );
    gt_dir(&root, "HLA-DQB1", Body::Res(res()), true);
    let out = d.p("cli.tsv");
    let (code, stdout, err) = og(&[
        "--gt-dir",
        &root,
        "--loci",
        &bed,
        "--exit-code",
        "0",
        "--out",
        &out,
    ]);
    assert_eq!(code, 0, "{err}");
    let text = fs::read_to_string(&out).unwrap();
    let lines: Vec<Vec<&str>> = text.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(lines[0].join("\t"), COLUMNS);
    let names: Vec<&str> = lines[1..].iter().map(|r| r[0]).collect();
    assert_eq!(names, ["HLA-DQB1", "CYP2D6", "FCGR"]);
    assert!(lines.iter().all(|r| r.len() == 13));
    assert_eq!(lines[1][1], "chr6:32652604-32669077");
    let st: Vec<&str> = lines[1..].iter().map(|r| r[2]).collect();
    assert_eq!(st, ["called", "called", "not called"]);
    assert!(
        stdout.contains("2 of 3 loci called, 1 pass the authors' filter, 1 uncalibrated"),
        "{stdout}"
    );
    let bad = d.p("bad.bed");
    fs::write(&bad, "chr6\tx\t10\tA\n").unwrap();
    let (code, _, err) = og(&["--gt-dir", &root, "--loci", &bad, "--out", &d.p("bad.tsv")]);
    assert!(code == 1 && err.contains("ERROR"), "{code} {err}");
}

/// A genotype is two haplotype names. A placeholder in either place, an
/// empty place, or a result from no reads at the locus is no call, on a
/// calibrated locus and on an uncalibrated one.
#[test]
fn a_genotype_of_placeholders_or_from_no_reads_is_not_called() {
    let d = Dir::new("placeholders");
    let mut n = 100;
    let mut row = |r: Res| {
        n += 1;
        og_row(&d, n, Body::Res(r), true, 0)
    };
    // Control: the clean call.
    let r = row(res());
    assert_eq!(
        (r["status"].as_str(), r["filter"].as_str()),
        ("called", "pass"),
        "{r:?}"
    );
    for genotype in [
        ".,.",
        "?,?",
        "*,*",
        "NA,NA",
        "None,None",
        "HG00733.1,.",
        ".,NA19240.2",
        "HG00733.1,",
        ",NA19240.2",
        "HG00733.1,,NA19240.2",
    ] {
        let r = row(Res { genotype, ..res() });
        assert_eq!(r["status"], "not called", "{genotype}: {r:?}");
        assert_eq!(
            (
                r["haplotype_1"].as_str(),
                r["haplotype_2"].as_str(),
                r["filter"].as_str()
            ),
            (".", ".", "."),
            "{genotype}: {r:?}"
        );
        assert!(
            r["reason"].contains("no diploid genotype") && r["reason"].contains(genotype),
            "{genotype}: {r:?}"
        );
    }
    // No read at the locus: the two names rest on nothing.
    let r = row(Res {
        total: Some("0"),
        unexpl: Some("0"),
        ..res()
    });
    assert_eq!(r["status"], "not called", "{r:?}");
    assert!(r["reason"].contains("no read at this locus"), "{r:?}");
    // More unexplained reads than reads: the counts are not a result.
    let r = row(Res {
        total: Some("10"),
        unexpl: Some("12"),
        ..res()
    });
    assert_eq!(r["status"], "not called", "{r:?}");
    assert!(r["reason"].contains("12 unexplained reads of 10"), "{r:?}");
    // One read is a call the filter judges as before.
    let r = row(Res {
        total: Some("1"),
        unexpl: Some("0"),
        ..res()
    });
    assert_eq!(r["status"], "called", "{r:?}");
    // The same on a locus outside the authors' calibration.
    let root = d.p("uncalibrated");
    for (i, (r, called)) in [
        (res(), true),
        (
            Res {
                genotype: ".,.",
                ..res()
            },
            false,
        ),
        (
            Res {
                total: Some("0"),
                unexpl: Some("0"),
                ..res()
            },
            false,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let root = format!("{root}{i}");
        gt_dir(&root, "CYP2D6", Body::Res(r), true);
        let got = og_reports::locityper::row_for("CYP2D6", "chr22:42122285-42152960", &root, 0);
        assert_eq!(
            matches!(got, og_reports::locityper::LocusRow::Called { .. }),
            called,
            "{got:?}"
        );
    }
}
