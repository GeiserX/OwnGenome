//! `og exomiser prepare` and `og exomiser report` (step 48): the proband's
//! sex.
//!
//! With no pedigree Exomiser builds a one-person pedigree whose sex is
//! unknown, and Jannovar's X-linked recessive check accepts a heterozygous
//! chrX call whenever the sex is not female. A woman's single heterozygous
//! variant in an X-linked recessive gene then ranks as a full X-linked
//! recessive explanation. So a single-sample `prepare` writes a one-line PED
//! with the sex it is given, and `report` says beside each X-linked
//! recessive rank when the sex was not given, in the words and in the
//! table's `caveat` column. It reads the proband's own call, and a
//! one-person run with two heterozygous calls gets the compound
//! heterozygous caveat (Jannovar's singleton rule for it reads a sex that is
//! not male as female). The family mode keeps its PED.
//!
//! Every input is synthetic: one- and three-sample VCF headers, a pedigree,
//! and an Exomiser variants TSV with one X-linked recessive and one
//! dominant rank.

use og_reports::exomiser::{
    CAVEAT, HTML_NOTE_END, HTML_NOTE_START, NEED, OUT_HEADER, PROBAND_SEX, XR_SEX_UNKNOWN,
    XR_SEX_UNKNOWN_TWO, cli,
};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("og-exomiser-sex-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn p(&self, n: &str) -> String {
        self.0.join(n).to_str().unwrap().to_owned()
    }
    fn put(&self, n: &str, t: &str) -> String {
        fs::write(self.p(n), t).unwrap();
        self.p(n)
    }
    fn read(&self, n: &str) -> String {
        fs::read_to_string(self.p(n)).unwrap()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn og(verb: &str, args: &[&str]) -> (u8, String) {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = cli(Some(verb), &args, &mut o, &mut e);
    (code, String::from_utf8(e).unwrap())
}

/// A VCF with these samples (the VCF's own names, not `--sample`).
fn vcf(d: &Dir, samples: &[&str]) -> String {
    let mut text =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT".to_owned();
    for s in samples {
        text += &format!("\t{s}");
    }
    text += "\nchrX\t100\t.\tA\tG\t50\tPASS\t.\tGT";
    for _ in samples {
        text += "\t0/1";
    }
    text += "\n";
    d.put("in.vcf", &text)
}

/// `prepare` of S1 on a VCF of `samples` with `extra` arguments.
fn prepare(d: &Dir, samples: &[&str], extra: &[&str]) -> (u8, String) {
    let v = vcf(d, samples);
    let (a, t) = (d.p("a.yml"), d.p("terms.tsv"));
    let mut args = vec![
        "--hpo",
        "HP:0003560",
        "--sample",
        "S1",
        "--vcf",
        &v,
        "--out-dir",
        "results",
        "--analysis",
        &a,
        "--terms",
        &t,
    ];
    args.extend(extra);
    og("prepare", &args)
}

fn analysis(d: &Dir) -> (String, String) {
    let doc = pycompat::json::loads(&d.read("a.yml")).unwrap();
    let get = |k: &str| match &doc {
        Value::Object(m) => match m.get("analysis") {
            Some(Value::Object(a)) => match a.get(k) {
                Some(Value::Str(s)) => s.clone(),
                _ => String::new(),
            },
            _ => String::new(),
        },
        _ => String::new(),
    };
    (get("ped"), get("proband"))
}

/// The `proband_sex` cell of the terms TSV's first row.
fn terms_sex(d: &Dir) -> String {
    let text = d.read("terms.tsv");
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let i = head.iter().position(|h| *h == PROBAND_SEX).expect("column");
    row[i].to_owned()
}

/// Rank 1 DMD under XR (a heterozygous stop-gain), rank 2 GENEB under AD.
fn variants(d: &Dir) -> String {
    variant_rows(
        d,
        &[
            ("1", "DMD", "XR", "X", "100", "0/1"),
            ("2", "GENEB", "AD", "1", "100", "0/1"),
        ],
    )
}

/// An Exomiser variants TSV of `(rank, gene, moi, contig, start, genotype)`
/// rows, each contributing.
fn variant_rows(d: &Dir, rows: &[(&str, &str, &str, &str, &str, &str)]) -> String {
    let mut head: Vec<&str> = NEED.to_vec();
    head.push("CONTRIBUTING_VARIANT");
    let row =
        |&(rank, gene, moi, contig, start, gt): &(&str, &str, &str, &str, &str, &str)| -> String {
            head.iter()
                .map(|k| match *k {
                    "#RANK" => rank,
                    "GENE_SYMBOL" => gene,
                    "MOI" => moi,
                    "EXOMISER_GENE_COMBINED_SCORE" => "0.95",
                    "EXOMISER_GENE_PHENO_SCORE" => "0.9",
                    "EXOMISER_GENE_VARIANT_SCORE" => "1.0",
                    "CONTRIBUTING_VARIANT" => "1",
                    "CONTIG" => contig,
                    "START" => start,
                    "REF" => "A",
                    "ALT" => "G",
                    "GENOTYPE" => gt,
                    "FUNCTIONAL_CLASS" => "stop_gained",
                    _ => "",
                })
                .collect::<Vec<_>>()
                .join("\t")
        };
    let mut text = head.join("\t") + "\n";
    for r in rows {
        text += &row(r);
        text.push('\n');
    }
    d.put("variants.tsv", &text)
}

/// `report` on the terms `prepare` wrote: the text's rank lines.
fn report(d: &Dir) -> Vec<String> {
    variants(d);
    report_on(d)
}

/// The `caveat` cell of each row of the table `report` wrote, with its
/// gene.
fn top_caveats(d: &Dir) -> Vec<(String, String)> {
    let text = d.read("top.tsv");
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    assert_eq!(
        head[..OUT_HEADER.len()],
        OUT_HEADER,
        "the columns before it stay"
    );
    assert_eq!(head.last(), Some(&CAVEAT), "{head:?}");
    lines
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            assert_eq!(c.len(), head.len(), "{l}");
            (c[1].to_owned(), c[head.len() - 1].to_owned())
        })
        .collect()
}

/// `report` of S1 on the variants TSV already written: the text's rank
/// lines.
fn report_on(d: &Dir) -> Vec<String> {
    let v = d.p("variants.tsv");
    let (t, o, x) = (d.p("terms.tsv"), d.p("top.tsv"), d.p("out.txt"));
    let (code, err) = og(
        "report",
        &[
            "--sample",
            "S1",
            "--variants",
            &v,
            "--terms",
            &t,
            "--out",
            &o,
            "--text",
            &x,
        ],
    );
    assert_eq!(code, 0, "{err}");
    d.read("out.txt")
        .lines()
        .filter(|l| {
            l.split_once(". ")
                .is_some_and(|(n, _)| n.parse::<u32>().is_ok())
        })
        .map(str::to_owned)
        .collect()
}

/// Red first: a woman's single-sample run gives Exomiser her sex in a PED,
/// named by the VCF's sample, and the proband is that sample.
#[test]
fn red_first_a_single_sample_run_gives_exomiser_the_sex() {
    let d = Dir::new("female");
    let ped = d.p("S1_exomiser.ped");
    let (code, err) = prepare(&d, &["VCF_NAME"], &["--sex", "female", "--ped", &ped]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(
        d.read("S1_exomiser.ped"),
        "VCF_NAME\tVCF_NAME\t0\t0\t2\t2\n"
    );
    assert_eq!(analysis(&d), (ped.clone(), "VCF_NAME".into()));
    assert_eq!(terms_sex(&d), "female");
    let lines = report(&d);
    assert!(
        lines[0].starts_with("1. DMD (X-linked recessive)"),
        "{lines:?}"
    );
    assert!(
        lines.iter().all(|l| !l.contains(XR_SEX_UNKNOWN)),
        "the sex is known: {lines:?}"
    );
    assert_eq!(
        top_caveats(&d),
        [("DMD".into(), ".".into()), ("GENEB".into(), ".".into())]
    );

    let (code, err) = prepare(&d, &["VCF_NAME"], &["--sex", "male", "--ped", &ped]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(
        d.read("S1_exomiser.ped"),
        "VCF_NAME\tVCF_NAME\t0\t0\t1\t2\n"
    );
    assert_eq!(terms_sex(&d), "male");
}

/// Red first: with the sex unknown the X-linked recessive rank says the
/// heterozygous call was scored as if hemizygous; the dominant rank does not.
#[test]
fn red_first_an_unknown_sex_puts_a_caveat_beside_each_xr_rank() {
    let d = Dir::new("unknown");
    let ped = d.p("S1_exomiser.ped");
    let (code, err) = prepare(&d, &["S1"], &["--sex", "unknown", "--ped", &ped]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(d.read("S1_exomiser.ped"), "S1\tS1\t0\t0\t0\t2\n");
    assert_eq!(terms_sex(&d), "unknown");
    let lines = report(&d);
    assert!(
        lines[0].starts_with("1. DMD (X-linked recessive)") && lines[0].ends_with(XR_SEX_UNKNOWN),
        "{lines:?}"
    );
    assert!(!lines[1].contains(XR_SEX_UNKNOWN), "{lines:?}");
    // The table carries it too, on the X-linked recessive rank only.
    assert_eq!(
        top_caveats(&d),
        [
            ("DMD".into(), XR_SEX_UNKNOWN.into()),
            ("GENEB".into(), ".".into())
        ]
    );

    // No --sex and no --ped: no PED, the sex unknown, the same caveat.
    let (code, err) = prepare(&d, &["S1"], &[]);
    assert_eq!(code, 0, "{err}");
    assert_eq!(analysis(&d), (String::new(), String::new()));
    assert_eq!(terms_sex(&d), "unknown");
    assert!(report(&d)[0].ends_with(XR_SEX_UNKNOWN));

    // A terms file from before the column: the sex was not given.
    d.put(
        "terms.tsv",
        "hpo_id\tlabel\tgiven_as\nHP:0003560\t\tHP:0003560\n",
    );
    assert!(report(&d)[0].ends_with(XR_SEX_UNKNOWN));
}

#[test]
fn a_sex_exomiser_would_not_see_stops() {
    let d = Dir::new("stops");
    let (code, err) = prepare(&d, &["S1"], &["--sex", "female"]);
    assert!(code == 1 && err.contains("--sex needs --ped"), "{err}");
    let (code, _) = prepare(&d, &["S1"], &["--sex", "woman"]);
    assert_eq!(code, 2, "an unknown sex is refused");
}

const PEDIGREE: &str = "sample\tsex\tfather\tmother\tpartner
S1\tfemale\tDAD\tMUM\t.
DAD\tmale\t.\t.\tMUM
MUM\tfemale\t.\t.\tDAD
";

/// The family mode keeps its PED; the proband's sex comes from the pedigree.
#[test]
fn the_family_mode_takes_the_sex_from_the_pedigree() {
    let d = Dir::new("family");
    let pedigree = d.put("pedigree.tsv", PEDIGREE);
    let ped = d.p("fam.ped");
    let fam = ["--pedigree", pedigree.as_str(), "--ped", ped.as_str()];
    let (code, err) = prepare(&d, &["S1", "DAD", "MUM"], &fam);
    assert_eq!(code, 0, "{err}");
    assert_eq!(
        d.read("fam.ped"),
        "family\tS1\tDAD\tMUM\t2\t2\nfamily\tDAD\t0\t0\t1\t0\nfamily\tMUM\t0\t0\t2\t0\n"
    );
    assert_eq!(analysis(&d), (ped.clone(), "S1".into()));
    assert_eq!(terms_sex(&d), "female");
    let mut with_sex = fam.to_vec();
    with_sex.extend(["--sex", "male"]);
    let (code, err) = prepare(&d, &["S1", "DAD", "MUM"], &with_sex);
    assert!(code == 1 && err.contains("come from --pedigree"), "{err}");
}

/// Red first: a one-person run with the sex unknown and two heterozygous
/// calls in an X-linked recessive gene. Jannovar's compound heterozygous
/// check for one person reads a sex that is not male as female, so the two
/// calls were scored as one on each X: the caveat says so, not "as if
/// hemizygous". One heterozygous call beside a homozygous one keeps the
/// hemizygous caveat; homozygous or hemizygous calls alone get none.
#[test]
fn red_first_two_heterozygous_calls_of_one_person_get_the_compound_caveat() {
    let d = Dir::new("two-het");
    let ped = d.p("S1_exomiser.ped");
    let (code, err) = prepare(&d, &["S1"], &["--sex", "unknown", "--ped", &ped]);
    assert_eq!(code, 0, "{err}");
    variant_rows(
        &d,
        &[
            ("1", "DMD", "XR", "X", "100", "0/1"),
            ("1", "DMD", "XR", "X", "200", "0|1"),
            ("2", "F8", "XR", "X", "300", "1/1"),
            ("2", "F8", "XR", "X", "400", "0/1"),
            ("3", "F9", "XR", "X", "500", "1/1"),
            ("4", "OTC", "XR", "X", "600", "1"),
        ],
    );
    let lines = report_on(&d);
    assert!(lines[0].ends_with(XR_SEX_UNKNOWN_TWO), "{lines:?}");
    assert!(!lines[0].contains(XR_SEX_UNKNOWN), "{lines:?}");
    assert!(lines[1].ends_with(XR_SEX_UNKNOWN), "{lines:?}");
    assert!(
        !lines[2].contains("The sex was not given") && !lines[3].contains("The sex was not given"),
        "{lines:?}"
    );
    let two = || XR_SEX_UNKNOWN_TWO.to_owned();
    let one = || XR_SEX_UNKNOWN.to_owned();
    assert_eq!(
        top_caveats(&d),
        [
            ("DMD".into(), two()),
            ("DMD".into(), two()),
            ("F8".into(), one()),
            ("F8".into(), one()),
            ("F9".into(), ".".into()),
            ("OTC".into(), ".".into()),
        ]
    );
}

const PEDIGREE_NO_SEX: &str = "sample\tsex\tfather\tmother\tpartner
S1\t.\tDAD\tMUM\t.
DAD\tmale\t.\t.\tMUM
MUM\tfemale\t.\t.\tDAD
";

/// Red first: in a family run whose pedigree has no sex for the proband,
/// the caveat follows the proband's own call (the PED's member order), not
/// any member's. Jannovar's family check counts an affected member of
/// unknown sex with a heterozygous call as hemizygous; it does not run the
/// compound heterozygous check on chrX calls, so two heterozygous calls get
/// the hemizygous caveat.
#[test]
fn red_first_a_family_run_reads_the_probands_own_call() {
    let d = Dir::new("family-no-sex");
    let pedigree = d.put("pedigree.tsv", PEDIGREE_NO_SEX);
    let ped = d.p("S1_exomiser.ped");
    let fam = ["--pedigree", pedigree.as_str(), "--ped", ped.as_str()];
    let (code, err) = prepare(&d, &["S1", "DAD", "MUM"], &fam);
    assert_eq!(code, 0, "{err}");
    assert_eq!(terms_sex(&d), "unknown");
    variant_rows(
        &d,
        &[
            // The proband homozygous, her mother heterozygous: no caveat.
            ("1", "DMD", "XR", "X", "100", "1/1:0/0:0/1"),
            // The proband heterozygous: the caveat.
            ("2", "F8", "XR", "X", "200", "0/1:0/0:0/1"),
            // Two heterozygous calls of the proband: still hemizygous.
            ("3", "F9", "XR", "X", "300", "0/1:0/0:0/1"),
            ("3", "F9", "XR", "X", "400", "0/1:0/0:0/0"),
        ],
    );
    let lines = report_on(&d);
    assert!(!lines[0].contains("The sex was not given"), "{lines:?}");
    assert!(lines[1].ends_with(XR_SEX_UNKNOWN), "{lines:?}");
    assert!(lines[2].ends_with(XR_SEX_UNKNOWN), "{lines:?}");
    assert_eq!(
        top_caveats(&d),
        [
            ("DMD".into(), ".".into()),
            ("F8".into(), XR_SEX_UNKNOWN.into()),
            ("F9".into(), XR_SEX_UNKNOWN.into()),
            ("F9".into(), XR_SEX_UNKNOWN.into()),
        ]
    );
}

/// Exomiser's own HTML report as its 15.1.0 template (results.html) renders
/// it, cut down: the head, the `<body>` tag, the content block and one gene
/// panel per rank with its mode of inheritance.
const NATIVE_HTML: &str = "<!--\n  ~ The Exomiser - A tool to annotate and prioritize genomic variants\n  -->\n\n<!DOCTYPE html>\n\
<html lang=\"es\" xmlns=\"http://www.w3.org/1999/xhtml\">\n<head>\n    <title>The Exomiser - A Tool to Annotate and Prioritise Whole-Exome Sequencing Data</title>\n\
    <meta charset=\"utf-8\"/>\n</head>\n<body>\n    <div id=\"content\">\n\
        <div class=\"accordion-item mb-1 mt-1\"><h2>DMD</h2><span>X_RECESSIVE</span></div>\n\
        <div class=\"accordion-item mb-1 mt-1\"><h2>GENEB</h2><span>AUTOSOMAL_DOMINANT</span></div>\n\
        <div class=\"accordion-item mb-1 mt-1\"><h2>OTC</h2><span>X_RECESSIVE</span></div>\n\
    </div>\n</body>\n</html>\n";

/// `report` of S1 with `--top top` and Exomiser's HTML report from
/// `native.html` to `html_in`'s report at `out.html`: the exit code.
fn report_html(d: &Dir, top: &str, html_in: &str) -> u8 {
    let (v, t, o, x) = (
        d.p("variants.tsv"),
        d.p("terms.tsv"),
        d.p("top.tsv"),
        d.p("out.txt"),
    );
    let h = d.p("out.html");
    let (code, err) = og(
        "report",
        &[
            "--sample",
            "S1",
            "--variants",
            &v,
            "--terms",
            &t,
            "--out",
            &o,
            "--text",
            &x,
            "--top",
            top,
            "--html",
            html_in,
            "--html-out",
            &h,
        ],
    );
    assert_eq!(code, 0, "{err}");
    code
}

/// Red first: Exomiser's own HTML report, which step 48 points to and the
/// Nextflow module publishes, lists X-linked recessive ranks of a person
/// whose sex it was not given. `report --html` writes it with a note after
/// `<body>` that names each such rank, the ones past the table's `--top`
/// too, with its caveat; the dominant rank is not named. The rest of the
/// report is Exomiser's, byte for byte; a second run on the written report
/// does not repeat the note; a known sex leaves the report as it was.
#[test]
fn red_first_exomisers_own_html_report_carries_the_unknown_sex_caveat() {
    let d = Dir::new("html");
    let ped = d.p("S1_exomiser.ped");
    let (code, err) = prepare(&d, &["S1"], &["--sex", "unknown", "--ped", &ped]);
    assert_eq!(code, 0, "{err}");
    variant_rows(
        &d,
        &[
            ("1", "DMD", "XR", "X", "100", "0/1"),
            ("2", "GENEB", "AD", "1", "100", "0/1"),
            ("3", "OTC", "XR", "X", "300", "0/1"),
        ],
    );
    let native = d.put("native.html", NATIVE_HTML);
    report_html(&d, "1", &native);
    let html = d.read("out.html");
    let at = html.find("<body>\n").expect("body") + "<body>\n".len();
    assert!(html[at..].starts_with(HTML_NOTE_START), "{html}");
    let note = &html[at..html.find(HTML_NOTE_END).unwrap() + HTML_NOTE_END.len()];
    assert!(
        note.contains("Exomiser was not given this person's sex."),
        "{note}"
    );
    let caveat = pycompat::text::html_escape(XR_SEX_UNKNOWN).into_owned();
    assert!(
        note.contains(&format!("<li>Rank 1, DMD: {caveat}</li>")),
        "{note}"
    );
    // Rank 3 is past --top 1, so not in the table, but in Exomiser's report.
    assert!(
        note.contains(&format!("<li>Rank 3, OTC: {caveat}</li>")),
        "{note}"
    );
    assert!(!note.contains("GENEB"), "{note}");
    assert_eq!(top_caveats(&d), [("DMD".into(), XR_SEX_UNKNOWN.into())]);
    // Without the note it is Exomiser's report.
    assert_eq!(html.replacen(&format!("\n{note}"), "", 1), NATIVE_HTML);
    // Again on the written report: one note.
    let again = d.put("again.html", &html);
    report_html(&d, "1", &again);
    assert_eq!(d.read("out.html"), html);

    // A known sex: Exomiser's report as it was, and a note of an earlier
    // run is taken out.
    let (code, err) = prepare(&d, &["S1"], &["--sex", "female", "--ped", &ped]);
    assert_eq!(code, 0, "{err}");
    report_html(&d, "1", &native);
    assert_eq!(d.read("out.html"), NATIVE_HTML);
    report_html(&d, "1", &again);
    assert_eq!(d.read("out.html"), NATIVE_HTML);

    // One of --html and --html-out alone is refused.
    let (v, t) = (d.p("variants.tsv"), d.p("terms.tsv"));
    let (o, x) = (d.p("top.tsv"), d.p("out.txt"));
    let (code, _) = og(
        "report",
        &[
            "--sample",
            "S1",
            "--variants",
            &v,
            "--terms",
            &t,
            "--out",
            &o,
            "--text",
            &x,
            "--html",
            &native,
        ],
    );
    assert_eq!(code, 2, "--html alone is refused");
}
