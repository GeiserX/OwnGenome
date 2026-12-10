//! `og exomiser prepare` and `og exomiser report` (step 48): the proband's
//! sex.
//!
//! With no pedigree Exomiser builds a one-person pedigree whose sex is
//! unknown, and Jannovar's X-linked recessive check accepts a heterozygous
//! chrX call whenever the sex is not female. A woman's single heterozygous
//! variant in an X-linked recessive gene then ranks as a full X-linked
//! recessive explanation. So a single-sample `prepare` writes a one-line PED
//! with the sex it is given, and `report` says beside each X-linked
//! recessive rank when the sex was not given. The family mode keeps its PED.
//!
//! Every input is synthetic: one- and three-sample VCF headers, a pedigree,
//! and an Exomiser variants TSV with one X-linked recessive and one
//! dominant rank.

use og_reports::exomiser::{NEED, PROBAND_SEX, XR_SEX_UNKNOWN, cli};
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
    let mut head: Vec<&str> = NEED.to_vec();
    head.push("CONTRIBUTING_VARIANT");
    let row = |rank: &str, gene: &str, moi: &str, contig: &str| -> String {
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
                "START" => "100",
                "REF" => "A",
                "ALT" => "G",
                "GENOTYPE" => "0/1",
                "FUNCTIONAL_CLASS" => "stop_gained",
                _ => "",
            })
            .collect::<Vec<_>>()
            .join("\t")
    };
    d.put(
        "variants.tsv",
        &format!(
            "{}\n{}\n{}\n",
            head.join("\t"),
            row("1", "DMD", "XR", "X"),
            row("2", "GENEB", "AD", "1")
        ),
    )
}

/// `report` on the terms `prepare` wrote: the text's rank lines.
fn report(d: &Dir) -> Vec<String> {
    let v = variants(d);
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
        .filter(|l| l.starts_with("1. ") || l.starts_with("2. "))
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
