//! `og pgx cpic-report` and `og pgx step36-outside`, the one PharmCAT
//! reader (step 27 and the CPIC_LOOKUP module run the same verbs), run
//! through [`og_pgx::main`] as the `og` binary runs them. The
//! function-level rules (the phenotype classes, the layouts, the activity
//! score bands) are this crate's unit tests; these run the verbs.
//!
//! 1. The real PharmCAT `report.json` of the HG002 fixture, from each
//!    PharmCAT release in [`REAL_REPORTS`]
//!    (`tests/fixtures/pharmcat/report-<version>.json`), parses to genes; a
//!    gene PharmCAT lists several possible diplotypes for, with different
//!    phenotypes (CYP2C19, 528 of them), is 'ambiguous' and never read as
//!    its first diplotype; a report that parses to zero genes exits 1 with a
//!    PARSING FAILED report, never an all-clear.
//! 2. On PharmCAT's own example report exactly 3 genes count as non-normal
//!    (CYP2D6, HLA-B, NAT2); the 7 whose phenotype is n/a, 'no phenotype
//!    assigned', a genotype or 'Uncertain Susceptibility' are
//!    'unclassified', listed on their own and given no drug list; every
//!    non-normal gene gets a drug list, with the recommendation for its own
//!    diplotype; synthetic genes check the fallbacks: the report's `drugs`
//!    section first, then `relatedDrugs`, then the static table, and
//!    otherwise a line saying it is not in the drug table.
//! 3. The flat (3.x), nested (2.x) and list layouts all parse.
//! 4. A gene PharmCAT could not call (or could not resolve) while pypgx did
//!    prints a warning naming every drug PharmCAT links to the gene, or a
//!    note when pypgx's call is normal, and the comparison marks it 'pypgx
//!    only'; an unreadable pypgx summary is reported, not fatal, and makes
//!    no comparison.
//! 5. A gene PharmCAT leaves 'Indeterminate' at gene level while its drug
//!    annotations give it one phenotype shows that phenotype, with a note,
//!    and takes its status; with no annotation, two that disagree, one that
//!    is Indeterminate itself, or possible diplotypes whose guidance
//!    differs, it stays Indeterminate and unclassified.
//! 6. A single-position gene PharmCAT labels 'rsX reference (C)/rsX variant
//!    (T)' matches pypgx's 'Reference/rsX', and a real difference still does
//!    not; the comparison carries both tools' phenotypes; a CPIC
//!    recommendation over 200 characters prints whole; CYP4F2 (and VKORC1)
//!    with no PharmCAT result takes the genotype PharmCAT read at the *3
//!    (-1639) position as a labelled single-position fallback, and a
//!    position with no genotype is 'not callable'.
//! 7. An MT-RNR1 outside call is not checked against step 36's consensus
//!    table, which never lists it, while an unconfirmed CYP2D6 outside call
//!    is still held back; `step36-outside` lists the step 36 genes the
//!    report calls from an outside call and never MT-RNR1.
//! 8. Phenoconversion (opt-in `--medications` with
//!    `assets/pgx_inhibitors.tsv`): the table's shape, a strong and a
//!    moderate CYP2D6 inhibitor, CYP2C19, CYP2C9 and CYP3A notes, a name not
//!    in the table, an empty list, and the control: the inhibitor's factor
//!    set to 1 must not give a poor metabolizer.
//! 9. Disease-variant contraindications (`--contraindications` with
//!    `assets/pgx_contraindications.tsv` and step 06's `--clinvar-hits`):
//!    the table's shape, a pathogenic POLG hit and the hits that add
//!    nothing, no or an unreadable hits table, and the control: the table
//!    without its POLG row gives no valproic acid line for the same hit.
//! 10. `html-warning` puts the array warning at the top of PharmCAT's own
//!     HTML report for a chip-to-vcf.sh input, and the unknown-source one
//!     for an unreadable header; a sequencing VCF leaves the page as it was.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use pycompat::json::{Dump, Value, dumps, loads};

/// One real HG002 report per PharmCAT release the reader is tested on: the
/// version, and the genes it lists more than one possible diplotype for,
/// with how many.
const REAL_REPORTS: [(&str, [(&str, usize); 2]); 2] = [
    ("3.2.0", [("CYP2B6", 4), ("CYP2C19", 528)]),
    ("3.4.0", [("CYP2B6", 4), ("CYP2C19", 528)]),
];
const PHENOCONVERSION_GENES: [&str; 5] = ["CYP2D6", "CYP2C19", "CYP2C9", "CYP3A4", "CYP3A5"];
const CONTRA_COLUMNS: [&str; 8] = [
    "Gene",
    "Drug",
    "Names",
    "CPIC_level",
    "Note",
    "Pair_source",
    "Label_source",
    "Report_if",
];
const FDA_TABLE: &str = "https://www.fda.gov/drugs/drug-interactions-labeling/\
                         healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn repo_path(rel: &str) -> String {
    repo().join(rel).to_string_lossy().into_owned()
}

fn inhibitors() -> String {
    repo_path("assets/pgx_inhibitors.tsv")
}

fn contra() -> String {
    repo_path("assets/pgx_contraindications.tsv")
}

fn fixture(name: &str) -> Value {
    loads(&fs::read_to_string(repo().join("tests/fixtures/pharmcat").join(name)).unwrap()).unwrap()
}

/// A scratch directory of one test: emptied when made, removed when
/// dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pgx-cpic-{name}"));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    fn file(&self, name: &str, text: &str) -> String {
        let p = self.path(name);
        fs::write(&p, text).unwrap();
        p
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// --- JSON built as Python's dicts are -----------------------------------------

fn s(x: &str) -> Value {
    Value::Str(x.to_owned())
}

fn o(pairs: Vec<(&str, Value)>) -> Value {
    Value::Object(pairs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

fn a(items: Vec<Value>) -> Value {
    Value::Array(items)
}

/// `dict(v, key=val)`.
fn with(mut v: Value, key: &str, val: Value) -> Value {
    if let Value::Object(m) = &mut v {
        m.insert(key.to_owned(), val);
    }
    v
}

fn at<'a>(v: &'a mut Value, key: &str) -> &'a mut Value {
    match v {
        Value::Object(m) => m.get_mut(key).unwrap(),
        other => panic!("not an object: {other:?}"),
    }
}

/// A gene PharmCAT called itself from the VCF (`callSource` `MATCHER`).
fn dip(a1: &str, a2: &str, phen: &str) -> Value {
    o(vec![
        ("callSource", s("MATCHER")),
        (
            "sourceDiplotypes",
            a(vec![o(vec![
                ("allele1", o(vec![("name", s(a1))])),
                ("allele2", o(vec![("name", s(a2))])),
                ("label", s(&format!("{a1}/{a2}"))),
                ("phenotypes", a(vec![s(phen)])),
            ])]),
        ),
    ])
}

fn genes(pairs: Vec<(&str, Value)>) -> Value {
    o(vec![("genes", o(pairs))])
}

/// `{"CPIC Guideline Annotation": {drug: {"name": drug, "guidelines":
/// [{"annotations": anns}]}}}`.
fn cpic_drugs(drug: &str, anns: Vec<Value>) -> Value {
    o(vec![(
        "CPIC Guideline Annotation",
        o(vec![(
            drug,
            o(vec![
                ("name", s(drug)),
                ("guidelines", a(vec![o(vec![("annotations", a(anns))])])),
            ]),
        )]),
    )])
}

// --- one run of the verb --------------------------------------------------------

#[derive(Default)]
struct Opts<'a> {
    pypgx: Option<Vec<(&'a str, &'a str, &'a str)>>,
    consensus: Option<Vec<(&'a str, &'a str, &'a str)>>,
    medications: Option<&'a str>,
    inhibitors: Option<String>,
    contraindications: Option<String>,
    hits: Option<String>,
    /// pypgx's CNV_call by gene (`.` for the others).
    cnv: Vec<(&'a str, &'a str)>,
    /// The header of PharmCAT's input VCF, given with --vcf.
    vcf: Option<&'a str>,
    /// A --vcf path given as it is (a missing or corrupt file).
    vcf_path: Option<String>,
    /// PharmCAT's HTML report, given with --pharmcat-html.
    pharmcat_html: Option<String>,
}

/// What one run wrote: exit code, recommendations text, phenotypes rows,
/// comparison rows.
struct Report {
    rc: u8,
    rec: String,
    rows: Vec<Vec<String>>,
    comp: Vec<Vec<String>>,
}

fn og(args: &[&str]) -> u8 {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    og_pgx::main(&args)
}

fn rows_of(path: &str) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .map(|t| {
            t.lines()
                .skip(1)
                .map(|l| l.split('\t').map(str::to_owned).collect())
                .collect()
        })
        .unwrap_or_default()
}

fn run_report(work: &Scratch, name: &str, data: &Value, o: &Opts) -> Report {
    let d = work.0.join(name);
    fs::create_dir_all(&d).unwrap();
    let p = |n: &str| d.join(n).to_string_lossy().into_owned();
    let rep = p("report.json");
    fs::write(&rep, dumps(data, &Dump::default()).unwrap()).unwrap();
    let mut args: Vec<String> = [
        "cpic-report",
        "--sample",
        name,
        "--report",
        &rep,
        "--outdir",
    ]
    .map(str::to_owned)
    .to_vec();
    args.push(d.to_string_lossy().into_owned());
    let mut opt = |k: &str, v: String| {
        args.push(k.to_owned());
        args.push(v);
    };
    if let Some(rows) = &o.consensus {
        let mut text = "Gene\tResult\tOutside_call\tReason\tEvidence\n".to_owned();
        for (g, res, out) in rows {
            text.push_str(&format!("{g}\t{res}\t{out}\ttest\ttest\n"));
        }
        fs::write(p("consensus.tsv"), text).unwrap();
        opt("--consensus", p("consensus.tsv"));
    }
    if let Some(m) = o.medications {
        fs::write(p("medications.txt"), m).unwrap();
        opt("--medications", p("medications.txt"));
        opt(
            "--inhibitors",
            o.inhibitors.clone().unwrap_or_else(inhibitors),
        );
    }
    if let Some(c) = &o.contraindications {
        opt("--contraindications", c.clone());
    }
    if let Some(h) = &o.hits {
        let path = if h.starts_with("##fileformat=VCF") {
            p(&format!("{name}_clinvar_hits.vcf"))
        } else {
            p("clinvar_hits.tsv")
        };
        fs::write(&path, h).unwrap();
        opt("--clinvar-hits", path);
    }
    if let Some(v) = o.vcf {
        fs::write(p("input.vcf"), v).unwrap();
        opt("--vcf", p("input.vcf"));
    }
    if let Some(v) = &o.vcf_path {
        opt("--vcf", v.clone());
    }
    if let Some(v) = &o.pharmcat_html {
        opt("--pharmcat-html", v.clone());
    }
    let comp = p("comparison.tsv");
    if let Some(rows) = &o.pypgx {
        let mut text = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\n".to_owned();
        for (g, dl, ph) in rows {
            let cnv = o.cnv.iter().find(|(c, _)| c == g).map_or(".", |(_, v)| *v);
            text.push_str(&format!("{g}\t{dl}\t{ph}\t{cnv}\tbam\n"));
        }
        fs::write(p("pypgx.tsv"), text).unwrap();
        opt("--pypgx", p("pypgx.tsv"));
        opt("--comparison", comp.clone());
    }
    let rc = og_pgx::main(&args);
    Report {
        rc,
        rec: fs::read_to_string(p(&format!("{name}_cpic_recommendations.txt"))).unwrap(),
        rows: rows_of(&p(&format!("{name}_phenotypes.tsv"))),
        comp: rows_of(&comp),
    }
}

fn plain(work: &Scratch, name: &str, data: &Value) -> Report {
    run_report(work, name, data, &Opts::default())
}

fn row<'a>(rows: &'a [Vec<String>], gene: &str) -> Option<&'a Vec<String>> {
    rows.iter().find(|r| r[0] == gene)
}

fn cell(rows: &[Vec<String>], gene: &str, i: usize) -> String {
    row(rows, gene)
        .and_then(|r| r.get(i).cloned())
        .unwrap_or_default()
}

fn strs(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| (*s).to_owned()).collect()
}

/// The medications block of one gene in the recommendations text.
fn block(rec: &str, gene: &str) -> String {
    let mut lines = Vec::new();
    let mut on = false;
    for line in rec.lines() {
        if line.starts_with(&format!("  {gene} -- ")) {
            on = true;
        }
        if on {
            lines.push(line);
            if line.contains("Action:") {
                break;
            }
        }
    }
    lines.join("\n")
}

/// The text after the first `start` and before the first `end` after it.
fn between<'a>(text: &'a str, start: &str, end: &str) -> &'a str {
    match text.split_once(start) {
        Some((_, rest)) => rest.split(end).next().unwrap_or_default(),
        None => "",
    }
}

/// The Affected Medications section of a recommendations text (the whole
/// text when it has none).
fn medications(text: &str) -> &str {
    let rest = text
        .split_once("Affected Medications:")
        .map_or(text, |(_, r)| r);
    rest.split("Calls From Other Tools")
        .next()
        .unwrap_or_default()
}

fn genes_named(rows: &[Vec<String>], status: &str) -> Vec<String> {
    let mut g: Vec<String> = rows
        .iter()
        .filter(|r| r[3] == status)
        .map(|r| r[0].clone())
        .collect();
    g.sort();
    g
}

// --- 1. the real reports, one per PharmCAT release -------------------------------

#[test]
fn real_hg002_reports_parse_and_ambiguous_genes_stay_ambiguous() {
    let work = Scratch::new("real");
    for (version, ambiguous) in REAL_REPORTS {
        let real = fixture(&format!("report-{version}.json"));
        let tag = format!("{version}:");
        let r = plain(&work, &format!("HG002_{version}"), &real);
        let Value::Object(m) = &real else {
            panic!("not an object")
        };
        assert_eq!(
            m.get("pharmcatVersion"),
            Some(&s(version)),
            "{tag} the report is PharmCAT {version}"
        );
        assert_eq!(r.rc, 0, "{tag} cpic-report on the HG002 report exits 0");
        assert!(
            r.rows.len() >= 10,
            "{tag} the HG002 report yields genes: {}",
            r.rows.len()
        );
        assert!(
            r.rows.iter().any(|r| r[3] != "not called"),
            "{tag} the HG002 report calls at least one gene"
        );
        let mut names: Vec<&str> = r.rows.iter().map(|r| r[0].as_str()).collect();
        names.sort_unstable();
        names.dedup();
        assert!(
            names.len() == r.rows.len() && r.rows.iter().all(|r| r.len() == 4),
            "{tag} one phenotypes row per gene, with a Status"
        );
        let mut several: Vec<(String, usize)> = r
            .rows
            .iter()
            .filter(|r| r[1].contains(" possible)"))
            .map(|r| {
                let (_, n) = r[1].rsplit_once("(1 of ").unwrap();
                (
                    r[0].clone(),
                    n.split_whitespace().next().unwrap().parse().unwrap(),
                )
            })
            .collect();
        several.sort();
        let want: Vec<(String, usize)> = ambiguous
            .iter()
            .map(|(g, n)| ((*g).to_owned(), *n))
            .collect();
        assert_eq!(
            several, want,
            "{tag} the genes with more than one possible diplotype are CYP2B6, CYP2C19"
        );
        for (gene, n) in ambiguous {
            let g = row(&r.rows, gene);
            assert_eq!(
                g.map(|g| g[3].as_str()),
                Some("ambiguous"),
                "{tag} HG002 {gene}: {n} possible diplotypes, status ambiguous"
            );
            assert!(
                g.is_some_and(|g| g[2].starts_with("ambiguous: ")
                    && g[1].contains(&format!("(1 of {n} possible)"))),
                "{tag} HG002 {gene}: not reported as its first diplotype's phenotype: {g:?}"
            );
            assert!(
                r.rec.contains("Genes With More Than One Possible Result:")
                    && r.rec
                        .contains(&format!("  {gene} -- {n} possible diplotypes")),
                "{tag} the recommendations list {gene} with the ambiguous genes"
            );
            let phenotypes = if gene == "CYP2B6" { 3 } else { 9 };
            assert!(
                r.rec.contains(&format!(
                    "  {gene} -- {n} possible diplotypes, {phenotypes} different phenotypes ("
                )),
                "{tag} HG002 {gene}: {phenotypes} distinct phenotypes among {n} diplotypes"
            );
        }
    }
}

#[test]
fn a_report_with_no_gene_fails_loud() {
    let work = Scratch::new("empty");
    let real = fixture("report-3.4.0.json");
    let names: Vec<String> = match &real {
        Value::Object(m) => match m.get("genes") {
            Some(Value::Object(g)) => g.keys().cloned().collect(),
            _ => panic!("no genes"),
        },
        _ => panic!("not an object"),
    };
    let stripped = with(
        real,
        "genes",
        Value::Object(
            names
                .iter()
                .map(|g| (g.clone(), o(vec![("geneSymbol", s(g))])))
                .collect(),
        ),
    );
    let r = plain(&work, "EMPTY", &stripped);
    assert_eq!(r.rc, 1, "a report whose genes carry no diplotype exits 1");
    assert!(
        r.rec.contains("PARSING FAILED")
            && !r.rec.contains("all genes were successfully called")
            && r.rows.is_empty(),
        "and writes PARSING FAILED, never an all-clear"
    );
    let r = plain(&work, "NOKEYS", &o(vec![("metadata", o(vec![]))]));
    assert!(
        r.rc == 1 && r.rec.contains("PARSING FAILED"),
        "a report with no gene section at all exits 1"
    );
}

/// The reports read the step by its phenotypes table, so the table comes last:
/// a run that ends before the recommendations or the comparison are written
/// leaves no table that looks like a finished result without its warnings.
#[test]
fn a_run_that_ends_early_leaves_no_phenotypes_table() {
    let work = Scratch::new("ends-early");
    let example = fixture("pharmcat-docs-example.json");
    for blocked in ["recommendations", "comparison", "nothing"] {
        let d = work.0.join(blocked);
        fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_string_lossy().into_owned();
        fs::write(p("r.json"), dumps(&example, &Dump::default()).unwrap()).unwrap();
        fs::write(
            p("pypgx.tsv"),
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2C19\t*1/*1\tNormal Metabolizer\t.\tbam\n",
        )
        .unwrap();
        // A folder in the file's place: the write fails there.
        match blocked {
            "recommendations" => fs::create_dir(p("S_cpic_recommendations.txt")).unwrap(),
            "comparison" => fs::create_dir(p("comparison.tsv")).unwrap(),
            _ => {}
        }
        let rc = og(&[
            "cpic-report",
            "--sample",
            "S",
            "--report",
            &p("r.json"),
            "--outdir",
            &p(""),
            "--pypgx",
            &p("pypgx.tsv"),
            "--comparison",
            &p("comparison.tsv"),
        ]);
        let done = blocked == "nothing";
        assert_eq!(rc == 0, done, "{blocked}: exit {rc}");
        assert_eq!(d.join("S_phenotypes.tsv").exists(), done, "{blocked}");
    }
}

// --- 2. PharmCAT's example report and the drug-list fallbacks -----------------------

const UNCLASSIFIED: [&str; 7] = [
    "CACNA1S", "CFTR", "CYP4F2", "IFNL3", "MT-RNR1", "RYR1", "VKORC1",
];

#[test]
fn the_example_report_has_three_non_normal_and_seven_unclassified_genes() {
    let work = Scratch::new("example");
    let example = fixture("pharmcat-docs-example.json");
    // The example's CYP2D6 and HLA-B are outside calls: they stand with the
    // step 36 table that passed them on.
    let confirmed = Opts {
        consensus: Some(vec![
            ("CYP2D6", "*1/*3", "yes"),
            ("HLA-B", "*15:02/*57:01", "yes"),
        ]),
        ..Opts::default()
    };
    // Without the table nothing confirms them, and only PharmCAT's own
    // non-normal call is left.
    let unconfirmed = plain(&work, "EXAMPLE_NO_TABLE", &example);
    assert_eq!(unconfirmed.rc, 0);
    assert_eq!(
        genes_named(&unconfirmed.rows, "non-normal"),
        ["NAT2"],
        "example report without a consensus table: no outside call of step 36 stands"
    );
    let listed = between(
        &unconfirmed.rec,
        "Affected Medications:",
        "Uncallable Genes:",
    );
    assert!(listed.contains("  NAT2 -- "), "{listed}");
    for gene in ["CYP2D6", "HLA-B"] {
        assert!(
            !listed.contains(&format!("  {gene} -- ")),
            "{gene}: no drug list: {listed}"
        );
        assert!(
            unconfirmed.rec.contains(&format!(
                "  {gene} -- outside call not confirmed by step 36 (not callable from available data)"
            )),
            "{gene}: listed as not callable"
        );
    }
    assert!(
        unconfirmed
            .rec
            .contains("No consensus table was given, so no outside call is confirmed."),
        "example report without a consensus table says why"
    );
    let r = run_report(&work, "EXAMPLE", &example, &confirmed);
    assert_eq!(r.rc, 0, "cpic-report on the example report exits 0");
    assert_eq!(
        genes_named(&r.rows, "non-normal"),
        ["CYP2D6", "HLA-B", "NAT2"],
        "example report: 3 genes with a non-normal phenotype (CYP2D6, HLA-B, NAT2)"
    );
    assert_eq!(
        genes_named(&r.rows, "unclassified"),
        UNCLASSIFIED,
        "example report: n/a, 'no phenotype assigned', a genotype and 'Uncertain Susceptibility' are unclassified"
    );
    let after = r.rec.split("Affected Medications:").nth(1).unwrap();
    let meds = after
        .split_once("\n\n")
        .unwrap()
        .1
        .split("Called Genes Without")
        .next()
        .unwrap();
    let mut listed: Vec<&str> = meds
        .lines()
        .filter(|l| l.starts_with("  ") && l.contains(" -- ") && !l.starts_with("   "))
        .map(|l| l.split(" -- ").next().unwrap().trim())
        .collect();
    listed.sort_unstable();
    assert_eq!(
        listed,
        ["CYP2D6", "HLA-B", "NAT2"],
        "example: the medications section lists only the 3 non-normal genes"
    );
    let own = r
        .rec
        .rsplit("Called Genes Without a Function Phenotype:")
        .next()
        .unwrap()
        .split("Uncallable Genes:")
        .next()
        .unwrap();
    assert!(
        UNCLASSIFIED
            .iter()
            .all(|g| own.contains(&format!("  {g} -- ")))
            && own.contains("  VKORC1 -- -1639 GG ("),
        "example: the unclassified genes are listed in their own section, VKORC1 with its genotype"
    );
    assert_eq!(
        genes_named(&r.rows, "unclassified"),
        UNCLASSIFIED,
        "example: the phenotypes table says unclassified for them"
    );
    for gene in ["CYP2D6", "HLA-B", "NAT2"] {
        let b = block(&r.rec, gene);
        assert!(
            b.contains("    Drugs") && !b.contains("not in the drug table"),
            "example {gene}: a drug list: {b}"
        );
    }
    assert!(
        block(&r.rec, "CYP2D6").contains(
            "- codeine [CPIC, Moderate]: Use codeine label recommended age- or weight-specific dosing. \
             If no response and opioid use is warranted, consider a non-tramadol opioid."
        ),
        "example CYP2D6 *1/*3 (Intermediate): codeine's recommendation for that diplotype"
    );
}

/// PharmCAT 3.4.0 writes `phenotypes: []` for every VKORC1 call (its
/// VKORC1 phenotype file went in 3.3.0). Step 27 reads the -1639 genotype
/// from the called alleles, so an A allele still reaches the warfarin
/// guidance (CPIC warfarin guideline, Johnson et al. 2017).
#[test]
fn a_pharmcat_3_4_vkorc1_call_without_a_phenotype_reads_its_genotype() {
    let work = Scratch::new("vkorc1-3.4.0");
    let base = fixture("pharmcat-3.4.0-vkorc1-cyp4f2.json");
    let reference = "rs9923231 reference (C)";
    let variant = "rs9923231 variant (T)";
    for (a1, a2, genotype, status) in [
        (reference, variant, "-1639 GA", "non-normal"),
        (variant, variant, "-1639 AA", "non-normal"),
        (reference, reference, "-1639 GG", "unclassified"),
    ] {
        let mut data = base.clone();
        let first = match at(at(at(&mut data, "genes"), "VKORC1"), "sourceDiplotypes") {
            Value::Array(v) => &mut v[0],
            other => panic!("{other:?}"),
        };
        assert_eq!(
            at(first, "phenotypes"),
            &a(vec![]),
            "the fixture keeps PharmCAT 3.4.0's empty VKORC1 phenotype"
        );
        *at(first, "label") = s(&format!("{a1}/{a2}"));
        *at(at(first, "allele1"), "name") = s(a1);
        *at(at(first, "allele2"), "name") = s(a2);
        let name = genotype.replace(' ', "");
        let r = plain(&work, &name, &data);
        assert_eq!(r.rc, 0, "{genotype}: exit 0");
        assert_eq!(cell(&r.rows, "VKORC1", 3), status, "{genotype}: status");
        let phenotype = cell(&r.rows, "VKORC1", 2);
        assert!(
            phenotype.starts_with(genotype)
                && phenotype.contains("PharmCAT 3.3 and later assign VKORC1 no phenotype"),
            "{genotype}: the phenotype says it was derived: {phenotype}"
        );
        let b = block(&r.rec, "VKORC1");
        let meds = between(
            &r.rec,
            "Affected Medications:",
            "Called Genes Without a Function Phenotype:",
        );
        if status == "non-normal" {
            assert!(
                b.contains("    Drugs") && b.contains("warfarin") && meds.contains("VKORC1"),
                "{genotype}: VKORC1 is under Affected Medications with warfarin: {b}"
            );
        } else {
            assert!(
                !meds.contains("VKORC1") && r.rec.contains("  VKORC1 -- -1639 GG ["),
                "{genotype}: listed without a drug list"
            );
        }
    }
}

/// PharmCAT 3.1 and 3.2 write one A allele at VKORC1 -1639 as `AG`; step 27
/// writes `GA`. Both count as non-normal and list warfarin with the same
/// guidance, in PharmCAT 3.2.0's own report of a heterozygous rs9923231.
#[test]
fn a_heterozygous_vkorc1_lists_warfarin_in_either_spelling() {
    let work = Scratch::new("vkorc1-3.2.0");
    let base = fixture("pharmcat-3.2.0-vkorc1-het.json");
    let mut blocks = Vec::new();
    for genotype in ["-1639 AG", "-1639 GA"] {
        let mut data = base.clone();
        let first = match at(at(at(&mut data, "genes"), "VKORC1"), "sourceDiplotypes") {
            Value::Array(v) => &mut v[0],
            other => panic!("{other:?}"),
        };
        if genotype == "-1639 AG" {
            assert_eq!(
                at(first, "phenotypes"),
                &a(vec![s(genotype)]),
                "the fixture keeps PharmCAT 3.2.0's spelling"
            );
        }
        *at(first, "phenotypes") = a(vec![s(genotype)]);
        let r = plain(&work, &genotype.replace(' ', ""), &data);
        assert_eq!(r.rc, 0, "{genotype}: exit 0");
        assert_eq!(cell(&r.rows, "VKORC1", 2), genotype);
        assert_eq!(cell(&r.rows, "VKORC1", 3), "non-normal", "{genotype}");
        let meds = between(&r.rec, "Affected Medications:", "Uncallable Genes:");
        assert!(
            meds.contains(&format!("  VKORC1 -- {genotype}:"))
                && meds.contains("- warfarin [CPIC]"),
            "{genotype}: warfarin is under Affected Medications: {meds}"
        );
        assert!(
            !r.rec.contains("no function phenotype"),
            "{genotype}: not listed as a gene without a phenotype"
        );
        blocks.push(meds.replace(genotype, "GENOTYPE"));
    }
    assert_eq!(blocks[0], blocks[1], "one genotype, one guidance");
}

#[test]
fn drug_list_fallbacks() {
    let work = Scratch::new("fallback");
    let data = with(
        genes(vec![
            ("CYP2C19", dip("*2", "*2", "Poor Metabolizer")),
            (
                "ABCG2",
                with(
                    dip(
                        "rs2231142 variant (T)",
                        "rs2231142 variant (T)",
                        "Poor Function",
                    ),
                    "relatedDrugs",
                    a(vec![o(vec![("name", s("rosuvastatin"))])]),
                ),
            ),
            ("NEWGENE", dip("*1", "*7", "Decreased Function")),
            ("CYP4F2", dip("*1", "*3", "Decreased Function")),
            ("SLCO1B1", dip("*1", "*1", "Normal Function")),
        ]),
        "drugs",
        cpic_drugs(
            "warfarin",
            vec![o(vec![
                ("phenotypes", o(vec![("CYP4F2", s("Decreased Function"))])),
                ("classification", s("Optional")),
                ("drugRecommendation", s("Increase the dose by 5-10%.")),
            ])],
        ),
    );
    let r = plain(&work, "FALLBACK", &data);
    assert_eq!(r.rc, 0, "fallbacks: exits 0");
    assert!(
        block(&r.rec, "CYP4F2")
            .contains("- warfarin [CPIC, Optional]: Increase the dose by 5-10%."),
        "CYP4F2: the report's own guidance (warfarin, CPIC Optional)"
    );
    let b = block(&r.rec, "ABCG2");
    assert!(
        b.contains("Drugs PharmCAT links to ABCG2") && b.contains("rosuvastatin"),
        "ABCG2: relatedDrugs when the report has no guidance for it"
    );
    let b = block(&r.rec, "CYP2C19");
    assert!(
        b.contains("pipeline fallback table") && b.contains("clopidogrel"),
        "CYP2C19: the static table when the report names no drug"
    );
    assert!(
        block(&r.rec, "NEWGENE")
            .contains("NEWGENE has a non-normal phenotype but is not in the drug table"),
        "NEWGENE: a line saying it is not in the drug table, not silence"
    );
    assert_eq!(
        block(&r.rec, "SLCO1B1"),
        "",
        "SLCO1B1 normal: no medications block"
    );
}

/// PharmCAT lists an annotation for every diplotype the sample may have:
/// the recommendation shown must be the one for the called diplotype.
#[test]
fn the_recommendation_is_the_called_diplotypes() {
    let work = Scratch::new("match");
    let ann = |label: &str, phen: &str, text: &str| {
        o(vec![
            ("phenotypes", o(vec![("CYP2C19", s(phen))])),
            ("classification", s("Strong")),
            ("drugRecommendation", s(text)),
            (
                "genotypes",
                a(vec![o(vec![(
                    "diplotypes",
                    a(vec![o(vec![("gene", s("CYP2C19")), ("label", s(label))])]),
                )])]),
            ),
        ])
    };
    let data = with(
        genes(vec![(
            "CYP2C19",
            dip("*1", "*2", "Intermediate Metabolizer"),
        )]),
        "drugs",
        cpic_drugs(
            "clopidogrel",
            vec![
                ann("*1/*1", "Normal Metabolizer", "Standard dose."),
                ann(
                    "*1/*2",
                    "Intermediate Metabolizer",
                    "Use an alternative antiplatelet.",
                ),
                ann("*2/*2", "Poor Metabolizer", "Avoid clopidogrel."),
            ],
        ),
    );
    let r = plain(&work, "MATCH", &data);
    let b = block(&r.rec, "CYP2C19");
    assert!(
        b.contains("- clopidogrel [CPIC, Strong]: Use an alternative antiplatelet.")
            && !b.contains("Standard dose.")
            && !b.contains("Avoid clopidogrel."),
        "the recommendation is the called diplotype's (*1/*2), not another possible one's: {b}"
    );

    // The phenotype fallback (annotations naming no diplotype) matches the
    // called phenotype exactly.
    let pann = |phen: &str, text: &str| {
        o(vec![
            ("phenotypes", o(vec![("CYP2C19", s(phen))])),
            ("classification", s("Strong")),
            ("drugRecommendation", s(text)),
        ])
    };
    let data = with(
        genes(vec![(
            "CYP2C19",
            dip("*1", "*9", "Likely Intermediate Metabolizer"),
        )]),
        "drugs",
        cpic_drugs(
            "clopidogrel",
            vec![
                pann("Intermediate Metabolizer", "Guidance for IM."),
                pann("Likely Intermediate Metabolizer", "Guidance for likely IM."),
            ],
        ),
    );
    let r = plain(&work, "PHENMATCH", &data);
    let b = block(&r.rec, "CYP2C19");
    assert!(
        b.contains("Guidance for likely IM.") && !b.contains("Guidance for IM."),
        "phenotype fallback: the exact phenotype's guidance only, not a substring match: {b}"
    );
}

/// CPIC's NAT2 hydralazine rows carry PharmCAT's population `general`, but
/// the guideline's doses are for oral hydralazine in adults with resistant
/// hypertension, and CPIC gives no NAT2 dosing for heart failure. The row
/// does not say `(general)`, and a line names the scope.
#[test]
fn the_hydralazine_row_names_the_indication_cpic_doses_for() {
    let work = Scratch::new("hydralazine");
    let rapid = "Consider a starting total daily dose of at least 75 mg.";
    let data = with(
        genes(vec![("NAT2", dip("*4", "*4", "Rapid Metabolizer"))]),
        "drugs",
        cpic_drugs(
            "hydralazine",
            vec![o(vec![
                ("phenotypes", o(vec![("NAT2", s("Rapid Metabolizer"))])),
                ("population", s("general")),
                ("classification", s("Moderate")),
                ("drugRecommendation", s(rapid)),
            ])],
        ),
    );
    let r = plain(&work, "HYDRALAZINE", &data);
    let b = block(&r.rec, "NAT2");
    assert!(
        b.contains(&format!("- hydralazine [CPIC, Moderate]: {rapid}")),
        "{b}"
    );
    assert!(!b.contains("(general)"), "{b}");
    assert!(
        b.contains("oral hydralazine in adults with resistant hypertension")
            && b.contains("too little evidence for NAT2-based dosing in heart failure"),
        "{b}"
    );
}

// --- 3. layouts ----------------------------------------------------------------

#[test]
fn flat_nested_list_and_recommendation_layouts_parse() {
    let work = Scratch::new("layouts");
    let g2 = || {
        o(vec![
            ("CYP2C19", dip("*1", "*2", "Intermediate Metabolizer")),
            ("CYP2D6", dip("*1", "*1", "Normal Metabolizer")),
        ])
    };
    let cases = [
        ("flat 3.x", o(vec![("genes", g2())]), 2),
        (
            "nested 2.x",
            o(vec![("genes", o(vec![("CPIC", g2()), ("DPWG", g2())]))]),
            2,
        ),
        (
            "list",
            o(vec![(
                "genes",
                a(vec![with(
                    dip("*1", "*2", "Intermediate Metabolizer"),
                    "gene",
                    s("CYP2C19"),
                )]),
            )]),
            1,
        ),
        (
            "recommendationDiplotypes",
            genes(vec![(
                "DPYD",
                o(vec![(
                    "recommendationDiplotypes",
                    a(vec![o(vec![
                        ("label", s("c.1905+1G>A/Reference")),
                        ("phenotypes", a(vec![s("Intermediate Metabolizer")])),
                    ])]),
                )]),
            )]),
            1,
        ),
    ];
    for (label, d, want) in cases {
        let r = plain(&work, &format!("LAYOUT{}", label.len()), &d);
        assert!(
            r.rc == 0 && r.rows.len() == want,
            "layout {label}: {want} gene(s): {} {:?}",
            r.rc,
            r.rows
        );
    }
}

// --- 4. PharmCAT no result, a pypgx call -------------------------------------------

#[test]
fn pypgx_call_where_pharmcat_has_no_result() {
    let work = Scratch::new("pypgx");
    let data = with(
        genes(vec![
            (
                "CYP2D6",
                with(
                    dip("Unknown", "Unknown", "No Result"),
                    "relatedDrugs",
                    a(vec![
                        o(vec![("name", s("codeine"))]),
                        o(vec![("name", s("tramadol"))]),
                    ]),
                ),
            ),
            ("CYP2C9", dip("Unknown", "Unknown", "No Result")),
            ("CYP2C19", dip("*1", "*1", "Normal Metabolizer")),
        ]),
        // a two-gene annotation that names CYP2D6 for one drug only
        "drugs",
        cpic_drugs(
            "amitriptyline",
            vec![o(vec![
                (
                    "phenotypes",
                    o(vec![
                        ("CYP2C19", s("Normal Metabolizer")),
                        ("CYP2D6", s("No Result")),
                    ]),
                ),
                ("drugRecommendation", s("x")),
                ("classification", s("Optional")),
            ])],
        ),
    );
    let r = run_report(
        &work,
        "PYPGX",
        &data,
        &Opts {
            pypgx: Some(vec![
                ("CYP2D6", "*1/*4", "Intermediate Metabolizer"),
                ("CYP2C9", "*1/*1", "Normal Metabolizer"),
                ("CYP2C19", "*1/*1", "Normal Metabolizer"),
            ]),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0, "pypgx: exits 0");
    assert!(
        r.rec.contains(
            "WARNING: PharmCAT has no result for CYP2D6, but pypgx (step 32) called *1/*4"
        ),
        "pypgx: the warning names CYP2D6 and pypgx's call"
    );
    assert!(
        r.rec
            .contains("Drugs affected by CYP2D6: codeine, tramadol"),
        "pypgx: the warning lists every drug PharmCAT links to CYP2D6, not only the one another gene matched"
    );
    assert!(
        r.rec.contains(
            "NOTE: PharmCAT has no result for CYP2C9; pypgx (step 32) called *1/*1 (Normal Metabolizer), unconfirmed: pypgx reads a position missing from the VCF as reference"
        ) && !r.rec.contains("WARNING: PharmCAT has no result for CYP2C9"),
        "pypgx: a normal pypgx call is a NOTE that says it is unconfirmed, not a WARNING"
    );
    assert!(
        r.rec.contains("CYP2D6 -- No Result (not callable"),
        "pypgx: CYP2D6 is in the uncallable list"
    );
    assert!(
        r.comp.contains(&strs(&[
            "CYP2D6",
            "Unknown/Unknown",
            "*1/*4",
            "pypgx only",
            "pypgx only",
            "No Result",
            "Intermediate Metabolizer"
        ])) && r.comp.contains(&strs(&[
            "CYP2C19",
            "*1/*1",
            "*1/*1",
            "Yes",
            "both",
            "Normal Metabolizer",
            "Normal Metabolizer"
        ])),
        "pypgx: comparison marks CYP2D6 'pypgx only' and CYP2C19 concordant: {:?}",
        r.comp
    );
}

/// An ambiguous PharmCAT gene is not compared as if it were its first
/// diplotype.
#[test]
fn an_ambiguous_gene_is_compared_as_ambiguous() {
    let work = Scratch::new("ambig");
    let one = |a2: &str, phen: &str| {
        o(vec![
            ("allele1", o(vec![("name", s("*1"))])),
            ("allele2", o(vec![("name", s(a2))])),
            ("label", s(&format!("*1/{a2}"))),
            ("phenotypes", a(vec![s(phen)])),
        ])
    };
    let data = genes(vec![(
        "CYP2C19",
        o(vec![(
            "sourceDiplotypes",
            a(vec![
                one("*1", "Normal Metabolizer"),
                one("*2", "Intermediate Metabolizer"),
            ]),
        )]),
    )]);
    let r = run_report(
        &work,
        "AMBIG",
        &data,
        &Opts {
            pypgx: Some(vec![("CYP2C19", "*1/*2", "Intermediate Metabolizer")]),
            ..Opts::default()
        },
    );
    assert_eq!(
        r.rows.first().map(|r| r[3].as_str()),
        Some("ambiguous"),
        "ambiguous: the phenotypes row says ambiguous"
    );
    assert!(
        r.comp
            .first()
            .is_some_and(|c| c[1] == "ambiguous (2 possible diplotypes)" && c[3] == "pypgx only")
            && r.rec.contains(
                "WARNING: PharmCAT has no single result (2 possible diplotypes) for CYP2C19"
            ),
        "ambiguous: compared as ambiguous, pypgx's call warned about: {:?}",
        r.comp
    );
}

/// An unreadable pypgx summary: the CPIC report is still written, it says
/// the comparison could not be made, and no comparison file is written.
#[test]
fn an_unreadable_pypgx_summary_is_reported_not_fatal() {
    let work = Scratch::new("badpypgx");
    let rep = work.file(
        "report.json",
        &dumps(
            &genes(vec![("CYP2C19", dip("*2", "*2", "Poor Metabolizer"))]),
            &Dump::default(),
        )
        .unwrap(),
    );
    let bad = work.path("pypgx.tsv");
    fs::write(&bad, b"Gene\tDiplotype\n\xff\xfe\x00broken\n").unwrap();
    // a comparison left by an earlier run
    let comp = work.file(
        "comparison.tsv",
        "Gene\tPharmCAT_diplotype\tpypgx_diplotype\tMatch\tCalled_by\nCYP2C19\t*1/*1\t*1/*1\tYes\tboth\n",
    );
    let outdir = work.0.to_string_lossy().into_owned();
    let rc = og(&[
        "cpic-report",
        "--sample",
        "BADPYPGX",
        "--report",
        &rep,
        "--outdir",
        &outdir,
        "--pypgx",
        &bad,
        "--comparison",
        &comp,
    ]);
    let rec =
        fs::read_to_string(work.path("BADPYPGX_cpic_recommendations.txt")).unwrap_or_default();
    assert!(
        rc == 0 && rec.contains("CYP2C19 -- Poor"),
        "unreadable pypgx summary: exits 0 with the CPIC report written: {rc}"
    );
    assert!(
        rec.contains("Could not read the pypgx summary") && !Path::new(&comp).exists(),
        "unreadable pypgx summary: the report says no comparison was made, and an earlier one is removed"
    );
}

// --- 5. Indeterminate at gene level, a phenotype in the drug annotations ------------

const INDET_NOTE: &str = "[gene level Indeterminate; phenotype from PharmCAT's drug annotations]";

fn iann(phen: &str, label: &str, rec: Option<&str>) -> Value {
    o(vec![
        ("phenotypes", o(vec![("UGT1A1", s(phen))])),
        ("classification", s("Strong")),
        (
            "drugRecommendation",
            s(&rec.map_or_else(|| format!("Guidance for {phen}."), str::to_owned)),
        ),
        (
            "genotypes",
            a(vec![o(vec![(
                "diplotypes",
                a(vec![o(vec![("gene", s("UGT1A1")), ("label", s(label))])]),
            )])]),
        ),
    ])
}

fn ugt1a1_report(gene: Value, anns: Option<Vec<Value>>) -> Value {
    let g = genes(vec![("UGT1A1", gene)]);
    match anns {
        Some(anns) => with(g, "drugs", cpic_drugs("atazanavir", anns)),
        None => g,
    }
}

#[test]
fn an_indeterminate_gene_takes_one_drug_level_phenotype() {
    let work = Scratch::new("indet");
    let gene = || {
        with(
            dip("*1", "*80", "Indeterminate"),
            "relatedDrugs",
            a(vec![o(vec![("name", s("atazanavir"))])]),
        )
    };
    let r = plain(
        &work,
        "INDET",
        &ugt1a1_report(
            gene(),
            Some(vec![iann("Intermediate Metabolizer", "*1/*80", None)]),
        ),
    );
    assert_eq!(
        r.rc, 0,
        "Indeterminate gene, one drug-level phenotype: exits 0"
    );
    let note = format!("Intermediate Metabolizer {INDET_NOTE}");
    assert_eq!(
        r.rows,
        [strs(&["UGT1A1", "*1/*80", &note, "non-normal"])],
        "Indeterminate gene: the table shows the drug-level phenotype with its note, and its status"
    );
    assert!(
        r.rec
            .split("Affected Medications:")
            .next()
            .unwrap()
            .contains(&note),
        "Indeterminate gene: the gene results show the note"
    );
    assert!(
        r.rec.contains(&format!("  UGT1A1 -- {note}:"))
            && block(&r.rec, "UGT1A1")
                .contains("- atazanavir [CPIC, Strong]: Guidance for Intermediate Metabolizer."),
        "Indeterminate gene: listed with its drugs, the guidance for the called diplotype"
    );
    assert!(
        !r.rec.contains("Called Genes Without a Function Phenotype:"),
        "Indeterminate gene: not in the section of genes without a function phenotype"
    );
    let cases: [(&str, Option<Vec<Value>>); 4] = [
        ("no drug annotation", None),
        (
            "two drug annotations that disagree",
            Some(vec![
                iann("Intermediate Metabolizer", "*1/*80", None),
                iann("Poor Metabolizer", "*1/*80", None),
            ]),
        ),
        (
            "a drug annotation that is Indeterminate too",
            Some(vec![iann("Indeterminate", "*1/*80", None)]),
        ),
        (
            "one drug annotation with a phenotype and one Indeterminate",
            Some(vec![
                iann("Intermediate Metabolizer", "*1/*80", None),
                iann("Indeterminate", "*1/*80", None),
            ]),
        ),
    ];
    for (label, anns) in cases {
        let r = plain(
            &work,
            &format!("INDET{}", label.len()),
            &ugt1a1_report(gene(), anns),
        );
        assert!(
            r.rc == 0
                && r.rows == [strs(&["UGT1A1", "*1/*80", "Indeterminate", "unclassified"])]
                && !r.rec.contains(INDET_NOTE),
            "Indeterminate gene, {label}: stays Indeterminate and unclassified, no note: {:?}",
            r.rows
        );
    }
    let r = plain(
        &work,
        "INDETNORMAL",
        &ugt1a1_report(
            gene(),
            Some(vec![iann("Normal Metabolizer", "*1/*80", None)]),
        ),
    );
    assert_eq!(
        r.rows,
        [strs(&[
            "UGT1A1",
            "*1/*80",
            &format!("Normal Metabolizer {INDET_NOTE}"),
            "normal"
        ])],
        "Indeterminate gene, drug level Normal Metabolizer: normal, with the note"
    );
}

#[test]
fn an_indeterminate_gene_with_two_possible_diplotypes() {
    let work = Scratch::new("indettwo");
    let two = || {
        let mut d = dip("*1", "*80", "Indeterminate");
        let extra = match dip("*80", "*80", "Indeterminate") {
            Value::Object(mut m) => m.shift_remove("sourceDiplotypes").unwrap(),
            _ => unreachable!(),
        };
        if let (Value::Array(v), Value::Array(x)) = (at(&mut d, "sourceDiplotypes"), extra) {
            v.extend(x);
        }
        d
    };
    let undecided = strs(&[
        "UGT1A1",
        "*1/*80 (1 of 2 possible)",
        "Indeterminate",
        "unclassified",
    ]);
    // two possible diplotypes, both Indeterminate, whose drug annotations
    // disagree: the gene is undecided and is not read as its first one
    let r = plain(
        &work,
        "INDETTWO",
        &ugt1a1_report(
            two(),
            Some(vec![
                iann("Intermediate Metabolizer", "*1/*80", None),
                iann("Normal Metabolizer", "*80/*80", None),
            ]),
        ),
    );
    assert!(
        r.rc == 0 && r.rows == [undecided.clone()] && !r.rec.contains(INDET_NOTE),
        "Indeterminate gene, two possible diplotypes whose drug annotations disagree: stays Indeterminate, no note: {:?}",
        r.rows
    );
    // the same phenotype for both, but different guidance: the drug list
    // would show the first diplotype's, so the gene stays undecided
    let r = plain(
        &work,
        "INDETTWOREC",
        &ugt1a1_report(
            two(),
            Some(vec![
                iann("Intermediate Metabolizer", "*1/*80", None),
                iann(
                    "Intermediate Metabolizer",
                    "*80/*80",
                    Some("Other guidance."),
                ),
            ]),
        ),
    );
    assert!(
        r.rc == 0 && r.rows == [undecided] && !r.rec.contains(INDET_NOTE),
        "Indeterminate gene, two possible diplotypes with one phenotype but different guidance: stays Indeterminate: {:?}",
        r.rows
    );
    // the same phenotype and the same guidance for both: it takes the phenotype
    let r = plain(
        &work,
        "INDETTWOSAME",
        &ugt1a1_report(
            two(),
            Some(vec![
                iann("Intermediate Metabolizer", "*1/*80", None),
                iann("Intermediate Metabolizer", "*80/*80", None),
            ]),
        ),
    );
    assert_eq!(
        r.rows,
        [strs(&[
            "UGT1A1",
            "*1/*80 (1 of 2 possible)",
            &format!("Intermediate Metabolizer {INDET_NOTE}"),
            "non-normal"
        ])],
        "Indeterminate gene, two possible diplotypes with the same phenotype and guidance: takes it, with the note"
    );
}

// --- 6. label-only differences, long text, single-position fallback ------------------

#[test]
fn single_position_labels_compare_by_meaning() {
    let work = Scratch::new("labels");
    let vk = "rs9923231 reference (C)/rs9923231 variant (T)";
    let one = |label: &str, phen: &str| {
        o(vec![(
            "sourceDiplotypes",
            a(vec![o(vec![
                ("label", s(label)),
                ("phenotypes", a(vec![s(phen)])),
            ])]),
        )])
    };
    let data = genes(vec![
        ("VKORC1", one(vk, "-1639 GA")),
        (
            "IFNL3",
            one(
                "rs12979860 variant (T)/rs12979860 variant (T)",
                "unfavorable response genotype",
            ),
        ),
    ]);
    let r = run_report(
        &work,
        "LABELS",
        &data,
        &Opts {
            pypgx: Some(vec![
                ("VKORC1", "Reference/rs9923231", "no pypgx phenotype rule"),
                ("IFNL3", "Reference/rs12979860", "Unfavorable Response"),
            ]),
            ..Opts::default()
        },
    );
    assert!(
        r.comp.contains(&strs(&[
            "VKORC1",
            vk,
            "Reference/rs9923231",
            "Yes",
            "both",
            "-1639 GA",
            "no pypgx phenotype rule"
        ])),
        "VKORC1 'rsX reference (C)/rsX variant (T)' against pypgx 'Reference/rsX' is a Match: {:?}",
        r.comp
    );
    let ifnl3: Vec<&str> = r
        .comp
        .iter()
        .filter(|c| c[0] == "IFNL3")
        .map(|c| c[3].as_str())
        .collect();
    assert_eq!(
        ifnl3,
        ["No"],
        "IFNL3 'rsX variant (T)/rsX variant (T)' against pypgx 'Reference/rsX' is still a conflict"
    );
    assert!(
        r.comp
            .iter()
            .all(|c| !c.join("\t").contains("Indeterminate")),
        "the comparison shows PharmCAT's phenotype beside pypgx's 'no pypgx phenotype rule', no Indeterminate"
    );
    let text = fs::read_to_string(work.0.join("LABELS/comparison.tsv")).unwrap();
    let head: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
    assert_eq!(
        head,
        [
            "Gene",
            "PharmCAT_diplotype",
            "pypgx_diplotype",
            "Match",
            "Called_by",
            "PharmCAT_phenotype",
            "pypgx_phenotype"
        ],
        "the comparison header ends with the two phenotype columns"
    );
}

#[test]
fn a_long_recommendation_prints_whole() {
    let work = Scratch::new("long");
    let long = format!(
        "{}If plasma concentrations are not available, consider a lower dose of a tricyclic in this patient.",
        "Initiate therapy with 50% of the starting dose followed by titration of dose based on \
         toxicity or therapeutic drug monitoring. "
            .repeat(4)
    );
    let data = with(
        genes(vec![("CYP2C19", dip("*2", "*2", "Poor Metabolizer"))]),
        "drugs",
        cpic_drugs(
            "amitriptyline",
            vec![o(vec![
                ("phenotypes", o(vec![("CYP2C19", s("Poor Metabolizer"))])),
                ("classification", s("Optional")),
                ("drugRecommendation", s(&long)),
            ])],
        ),
    );
    let r = plain(&work, "LONG", &data);
    assert!(
        long.len() > 400
            && r.rec
                .contains(&format!("- amitriptyline [CPIC, Optional]: {long}"))
            && !block(&r.rec, "CYP2C19").contains("..."),
        "a recommendation of {} characters prints whole",
        long.len()
    );
}

/// A gene PharmCAT leaves Unknown/Unknown, with the genotypes it read.
/// The call comes before the rsID: an rsID next to a genotype reads as a
/// leak.
fn variants(call: Option<&str>, rsid: &str) -> Value {
    o(vec![
        (
            "sourceDiplotypes",
            a(vec![o(vec![
                ("allele1", o(vec![("name", s("Unknown"))])),
                ("allele2", o(vec![("name", s("Unknown"))])),
                ("label", s("Unknown/Unknown")),
                ("phenotypes", a(vec![])),
            ])]),
        ),
        (
            "variants",
            a(vec![
                o(vec![
                    ("position", Value::Int(1)),
                    ("dbSnpId", s("rs0000001")),
                    ("call", s("G/A")),
                ]),
                o(vec![
                    ("position", Value::Int(2)),
                    ("dbSnpId", s(rsid)),
                    ("call", call.map_or(Value::Null, s)),
                    ("referenceAllele", s("C")),
                ]),
            ]),
        ),
    ])
}

const FB: &str = "Single-Position Fallback (not a PharmCAT call):";

#[test]
fn cyp4f2_and_vkorc1_single_position_fallback() {
    let work = Scratch::new("fallback1");
    let r = plain(
        &work,
        "CYP4F2HET",
        &genes(vec![("CYP4F2", variants(Some("C/T"), "rs2108622"))]),
    );
    let tail = r.rec.rsplit(FB).next().unwrap();
    assert!(
        r.rc == 0
            && r.rec.contains(FB)
            && tail.contains(
                "WARNING: PharmCAT has no result for CYP4F2; single-position fallback, not a PharmCAT call: \
                 rs2108622 reads C/T, one copy of the *3 variant (T, p.V433M)."
            )
            && tail.contains("Warfarin (CPIC): the CPIC warfarin dosing algorithm")
            && tail.contains("5-10%"),
        "CYP4F2 No Result with C/T at rs2108622: the fallback names the genotype and the *3 rule, labelled"
    );
    assert_eq!(
        r.rows,
        [strs(&[
            "CYP4F2",
            "Unknown/Unknown",
            "No Result",
            "not called"
        ])],
        "CYP4F2 fallback: PharmCAT's own result stays not called in the phenotypes table"
    );
    let r = plain(
        &work,
        "CYP4F2HOM",
        &genes(vec![("CYP4F2", variants(Some("T|T"), "rs2108622"))]),
    );
    assert!(
        r.rec
            .contains("rs2108622 reads T|T, two copies of the *3 variant"),
        "CYP4F2 T|T (phased): two copies"
    );
    let r = plain(
        &work,
        "CYP4F2REF",
        &genes(vec![("CYP4F2", variants(Some("C/C"), "rs2108622"))]),
    );
    assert!(
        r.rec.contains(
            "rs2108622 reads C/C, no copy of the *3 variant (T, p.V433M). The CPIC warfarin rule for this position does not apply."
        ) && !r.rec.contains("WARNING: PharmCAT has no result for CYP4F2"),
        "CYP4F2 C/C: no copy, the rule does not apply, and no WARNING"
    );
    let r = plain(
        &work,
        "CYP4F2MISS",
        &genes(vec![("CYP4F2", variants(None, "rs2108622"))]),
    );
    assert!(
        r.rec.contains(
            "CYP4F2 -- PharmCAT has no result; rs2108622 has no genotype in the VCF PharmCAT read: not callable."
        ) && !r.rec.rsplit(FB).next().unwrap().contains("WARNING"),
        "CYP4F2 with no genotype at rs2108622: not callable"
    );
    let r = plain(
        &work,
        "VKORC1HET",
        &genes(vec![("VKORC1", variants(Some("C/T"), "rs9923231"))]),
    );
    assert!(
        r.rec.contains(
            "WARNING: PharmCAT has no result for VKORC1; single-position fallback, not a PharmCAT call: \
             rs9923231 reads C/T, -1639 GA."
        ) && r.rec.contains(
            "Warfarin (CPIC): the CPIC warfarin guideline doses by a pharmacogenetic algorithm \
             that takes VKORC1 -1639G>A with CYP2C9; each A allele lowers the expected dose."
        ),
        "VKORC1 No Result with C/T at rs9923231: a WARNING reads -1639 GA, with the VKORC1 warfarin rule"
    );
    let r = plain(
        &work,
        "VKORC1REF",
        &genes(vec![("VKORC1", variants(Some("C/C"), "rs9923231"))]),
    );
    assert!(
        r.rec.contains(
            "rs9923231 reads C/C, -1639 GG. This is the reference input to the CPIC warfarin \
             dosing algorithm: no VKORC1 dose reduction, and the algorithm still uses it with CYP2C9."
        ) && !r.rec.contains("-1639 GG. The CPIC warfarin rule for this position does not apply")
            && !r.rec.contains("WARNING: PharmCAT has no result for VKORC1"),
        "VKORC1 C/C: GG is an input to the dosing algorithm, not a rule that does not apply, and no WARNING: {}",
        r.rec
    );
    let called = genes(vec![(
        "CYP4F2",
        with(
            dip("*1", "*3", "Decreased Function"),
            "variants",
            a(vec![o(vec![
                ("dbSnpId", s("rs2108622")),
                ("call", s("C/T")),
            ])]),
        ),
    )]);
    let r = plain(&work, "CYP4F2CALLED", &called);
    assert!(
        !r.rec.contains(FB),
        "CYP4F2 called by PharmCAT: no fallback section"
    );
}

/// A CYP4F2 diplotype PharmCAT called, in the shape it writes: no
/// phenotype (`phenotypes: []`), and the genotype it read at rs2108622.
fn cyp4f2_called(a1: &str, a2: &str, call: Option<&str>) -> Value {
    let mut g = vec![(
        "sourceDiplotypes",
        a(vec![o(vec![
            ("allele1", o(vec![("name", s(a1))])),
            ("allele2", o(vec![("name", s(a2))])),
            ("label", s(&format!("{a1}/{a2}"))),
            ("phenotypes", a(vec![])),
        ])]),
    )];
    if let Some(call) = call {
        g.push((
            "variants",
            a(vec![o(vec![
                ("position", Value::Int(2)),
                ("dbSnpId", s("rs2108622")),
                ("call", s(call)),
                ("referenceAllele", s("C")),
            ])]),
        ));
    }
    genes(vec![("CYP4F2", o(g))])
}

#[test]
fn a_called_cyp4f2_star3_carrier_gets_the_warfarin_rule() {
    let work = Scratch::new("cyp4f2called");
    for (sample, a1, a2, call, copies) in [
        ("C4F2HET", "*1", "*3", "C/T", "one copy"),
        ("C4F2HOM", "*3", "*3", "T/T", "two copies"),
    ] {
        let r = plain(&work, sample, &cyp4f2_called(a1, a2, Some(call)));
        let b = block(&r.rec, "CYP4F2");
        assert!(
            r.rc == 0
                && r.rec.contains(&format!(
                    "WARNING: PharmCAT calls CYP4F2 {a1}/{a2} with no function phenotype, so no \
                     drug list is given for it; rs2108622 reads {call}, {copies} of the *3 \
                     variant (T, p.V433M)."
                ))
                && r.rec.contains("Warfarin (CPIC): the CPIC warfarin dosing algorithm for patients not of African ancestry")
                && !r.rec.contains(FB),
            "called CYP4F2 {a1}/{a2}: the *3 warfarin rule under the called gene, not as a fallback\n{b}"
        );
        assert_eq!(
            r.rows,
            [strs(&[
                "CYP4F2",
                &format!("{a1}/{a2}"),
                "no phenotype assigned",
                "unclassified"
            ])],
            "the phenotypes table keeps PharmCAT's call as it is"
        );
    }
    // No genotype listed at the position: the called diplotype's *3 counts.
    let r = plain(&work, "C4F2DIP", &cyp4f2_called("*1", "*3", None));
    assert!(
        r.rec.contains("WARNING: PharmCAT calls CYP4F2 *1/*3")
            && r.rec
                .contains("the diplotype names *3, one copy of the *3 variant"),
        "called CYP4F2 *1/*3 without a listed genotype: counted from the diplotype"
    );
    // No *3: no warning.
    let r = plain(&work, "C4F2REF", &cyp4f2_called("*1", "*1", Some("C/C")));
    assert!(
        !r.rec.contains("WARNING: PharmCAT calls CYP4F2"),
        "called CYP4F2 *1/*1 with C/C: no warning"
    );
}

fn cyp4f2_candidates(pairs: &[(&str, &str)]) -> Value {
    let d = pairs
        .iter()
        .map(|(a1, a2)| {
            o(vec![
                ("allele1", o(vec![("name", s(a1))])),
                ("allele2", o(vec![("name", s(a2))])),
                ("label", s(&format!("{a1}/{a2}"))),
                ("phenotypes", a(vec![])),
            ])
        })
        .collect();
    genes(vec![("CYP4F2", o(vec![("sourceDiplotypes", a(d))]))])
}

#[test]
fn a_cyp4f2_star3_shared_by_every_candidate_diplotype_counts() {
    let work = Scratch::new("cyp4f2candidates");
    // Every candidate carries *3: one copy is certain.
    let r = plain(
        &work,
        "C4F2BOTH",
        &cyp4f2_candidates(&[("*1", "*3"), ("*2", "*3")]),
    );
    assert!(
        r.rc == 0
            && r.rec
                .contains("every candidate diplotype names *3, one copy of the *3 variant"),
        "candidates *1/*3 and *2/*3: the shared *3 counts once\n{}",
        block(&r.rec, "CYP4F2")
    );
    // One candidate without *3: no warning.
    let r = plain(
        &work,
        "C4F2SOME",
        &cyp4f2_candidates(&[("*1", "*3"), ("*1", "*2")]),
    );
    assert!(
        !r.rec.contains("WARNING: PharmCAT calls CYP4F2"),
        "candidates *1/*3 and *1/*2: no warning\n{}",
        block(&r.rec, "CYP4F2")
    );
}

// --- 7. MT-RNR1 from step 20's chrM calls next to step 36's consensus ---------------

const CHILD: &str = "OG_PORT_TESTS_PGX_CHILD";
const MARK: &str = "\u{1e}og-child\u{1e}";

/// Not a test of its own: the child [`og_out`] starts runs `og pgx ARGV`
/// here, then exits with the verb's code. In the normal test run it
/// returns at once.
#[test]
fn og_child() {
    let Some(argv) = std::env::var_os(CHILD) else {
        return;
    };
    let argv: Vec<String> = argv
        .to_string_lossy()
        .split('\u{1f}')
        .map(str::to_owned)
        .collect();
    print!("{MARK}");
    eprint!("{MARK}");
    let code = og_pgx::main(&argv);
    let _ = std::io::stdout().flush();
    let _ = std::io::stderr().flush();
    std::process::exit(i32::from(code));
}

/// `og pgx ARGV` in a child copy of this test binary: (exit code, stdout).
fn og_out(argv: &[&str]) -> (i32, String) {
    let (code, out, _) = og_output(argv);
    (code, out)
}

fn og_output(argv: &[&str]) -> (i32, String, String) {
    let child = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "og_child",
            "--nocapture",
            "--test-threads=1",
            "-q",
        ])
        .env(CHILD, argv.join("\u{1f}"))
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let done = child.wait_with_output().unwrap();
    let code = done.status.code().unwrap_or(-1);
    let out = String::from_utf8_lossy(&done.stdout);
    let err = String::from_utf8_lossy(&done.stderr);
    match out.split_once(MARK) {
        Some((_, rest)) => (code, rest.to_owned(), err.to_string()),
        None => panic!("the child never reached the verb: {out}"),
    }
}

#[test]
fn an_mt_rnr1_outside_call_is_not_checked_against_step36() {
    let work = Scratch::new("mtrnr1");
    let outside = |a1: &str, a2: Option<&str>, phen: &str, drugs: &[&str]| {
        let g = match a2 {
            Some(a2) => dip(a1, a2, phen),
            None => o(vec![(
                "sourceDiplotypes",
                a(vec![o(vec![
                    ("allele1", o(vec![("name", s(a1))])),
                    ("allele2", Value::Null),
                    ("label", s(a1)),
                    ("phenotypes", a(vec![s(phen)])),
                ])]),
            )]),
        };
        let g = with(g, "callSource", s("OUTSIDE"));
        with(
            g,
            "relatedDrugs",
            a(drugs.iter().map(|n| o(vec![("name", s(n))])).collect()),
        )
    };
    let mt = outside(
        "m.1555A>G",
        None,
        "increased risk of aminoglycoside-induced hearing loss",
        &["amikacin", "gentamicin"],
    );
    let mito = genes(vec![
        ("MT-RNR1", mt.clone()),
        (
            "CYP2D6",
            outside("*1", Some("*4"), "Intermediate Metabolizer", &["codeine"]),
        ),
    ]);
    let r = run_report(
        &work,
        "MTRNR1CONS",
        &mito,
        &Opts {
            consensus: Some(vec![("CYP2D6", "*1/*1", "yes")]),
            ..Opts::default()
        },
    );
    assert_eq!(
        r.rc, 0,
        "MT-RNR1 outside call, consensus without it: exits 0"
    );
    assert!(
        r.rows.contains(&strs(&[
            "MT-RNR1",
            "m.1555A>G",
            "increased risk of aminoglycoside-induced hearing loss",
            "non-normal"
        ])),
        "MT-RNR1 outside call, consensus without it: stays called and non-normal: {:?}",
        r.rows
    );
    let b = block(&r.rec, "MT-RNR1");
    assert!(
        r.rec.contains("  MT-RNR1 -- ") && b.contains("amikacin") && b.contains("gentamicin"),
        "MT-RNR1 outside call, consensus without it: listed with its drugs: {b}"
    );
    assert!(
        !r.rec.contains("outside call MT-RNR1"),
        "MT-RNR1 outside call, consensus without it: no stale warning for MT-RNR1"
    );
    assert!(
        r.rec
            .contains("WARNING: PharmCAT's report has the outside call CYP2D6 *1/*4")
            && !medications(&r.rec).contains("  CYP2D6 -- "),
        "control: the CYP2D6 outside call the consensus passes as another diplotype is still held back"
    );
    let rep = work.0.join("MTRNR1CONS/report.json");
    let (rc, out) = og_out(&["step36-outside", "--report", &rep.to_string_lossy()]);
    assert!(
        rc == 0 && out.split_whitespace().collect::<Vec<_>>() == ["CYP2D6"],
        "step36-outside lists CYP2D6 and not MT-RNR1: {rc} {out:?}"
    );
    let only = work.file(
        "MTRNR1ONLY.json",
        &dumps(&genes(vec![("MT-RNR1", mt)]), &Dump::default()).unwrap(),
    );
    let (rc, out) = og_out(&["step36-outside", "--report", &only]);
    assert!(
        rc == 0 && out.is_empty(),
        "step36-outside lists nothing for a report whose only outside call is MT-RNR1: {rc} {out:?}"
    );
}

// --- 8. phenoconversion --------------------------------------------------------------

/// A synthetic report: CYP2D6 *1/*2 normal metabolizer (activity score
/// `nm_score`, none for `None`) and CYP2C19 *1/*1 normal metabolizer.
fn pheno_report(nm_score: Option<&str>) -> Value {
    let mut d6 = dip("*1", "*2", "Normal Metabolizer");
    if let Value::Array(v) = at(&mut d6, "sourceDiplotypes")
        && let Value::Object(m) = &mut v[0]
    {
        m.insert("activityScore".to_owned(), nm_score.map_or(Value::Null, s));
    }
    o(vec![
        ("pharmcatVersion", s("3.4.0")),
        (
            "genes",
            o(vec![
                ("CYP2D6", d6),
                ("CYP2C19", dip("*1", "*1", "Normal Metabolizer")),
            ]),
        ),
    ])
}

/// The phenoconversion section of the recommendations text.
fn section(rec: &str) -> &str {
    between(
        rec,
        "Medications and Phenoconversion (CYP2D6, CYP2C19, CYP2C9, CYP3A4, CYP3A5):",
        "Affected Medications:",
    )
}

fn meds<'a>(m: &'a str) -> Opts<'a> {
    Opts {
        medications: Some(m),
        ..Opts::default()
    }
}

fn meds_with<'a>(m: &'a str, table: String) -> Opts<'a> {
    Opts {
        medications: Some(m),
        inhibitors: Some(table),
        ..Opts::default()
    }
}

/// The non-comment lines of a shipped table: its header and its rows.
fn table_rows(path: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    let rows = lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect();
    (header, rows)
}

/// The inhibitor table with `from` replaced by `to` on every line.
fn edited_inhibitors(work: &Scratch, name: &str, from: &str, to: &str) -> String {
    let text = fs::read_to_string(inhibitors()).unwrap();
    work.file(name, &text.replace(from, to))
}

#[test]
fn inhibitor_table_has_the_shape_the_reader_reads() {
    let work = Scratch::new("inhibitors");
    let (header, rows) = table_rows(&inhibitors());
    assert_eq!(
        header,
        [
            "Drug",
            "Gene",
            "Strength",
            "Activity_score_factor",
            "Class_source",
            "Rule_source"
        ],
        "inhibitors: the header"
    );
    // The strengths each gene has rows for: the FDA's table lists no strong
    // CYP2C9 inhibitor, and the CYP3A rows are its strong inhibitors only.
    let strengths: [(&str, &[&str]); 5] = [
        ("CYP2D6", &["strong", "moderate"]),
        ("CYP2C19", &["strong", "moderate"]),
        ("CYP2C9", &["moderate"]),
        ("CYP3A4", &["strong"]),
        ("CYP3A5", &["strong"]),
    ];
    let factor = |g: &str, st: &str| -> Option<&'static str> {
        let known = strengths
            .iter()
            .any(|(k, sts)| *k == g && sts.contains(&st));
        known.then_some(match (g, st) {
            ("CYP2D6", "strong") => "0",
            ("CYP2D6", _) => "0.5",
            _ => "-",
        })
    };
    let bad: Vec<&Vec<String>> = rows
        .iter()
        .filter(|r| {
            r.len() != 6
                || factor(&r[1], &r[2]) != Some(r[3].as_str())
                || r[0] != r[0].trim().to_lowercase()
                || r[0].is_empty()
                || r[4] != FDA_TABLE
                || r[5]
                    != if r[1] == "CYP2D6" {
                        "https://cpicpgx.org/guidelines/guideline-for-codeine-and-cyp2d6/"
                    } else {
                        "-"
                    }
        })
        .collect();
    assert!(
        bad.is_empty(),
        "inhibitors: every row has a gene, a strength, CPIC's factor for it and its sources: {bad:?}"
    );
    let keys: Vec<(&str, &str)> = rows
        .iter()
        .map(|r| (r[0].as_str(), r[1].as_str()))
        .collect();
    let mut unique = keys.clone();
    unique.sort_unstable();
    unique.dedup();
    assert_eq!(
        unique.len(),
        keys.len(),
        "inhibitors: no drug twice for one gene"
    );
    let mut table_genes: Vec<&str> = strengths.iter().map(|(g, _)| *g).collect();
    table_genes.sort_unstable();
    let mut parser_genes = PHENOCONVERSION_GENES.to_vec();
    parser_genes.sort_unstable();
    assert_eq!(
        table_genes, parser_genes,
        "inhibitors: the genes of the table are the parser's"
    );
    for (gene, sts) in strengths {
        for st in sts {
            assert!(
                rows.iter().any(|r| r[1] == gene && r[2] == *st),
                "inhibitors: {gene} has {st} inhibitors"
            );
        }
    }
    let drugs_of = |g: &str| -> std::collections::BTreeSet<&str> {
        rows.iter()
            .filter(|r| r[1] == g)
            .map(|r| r[0].as_str())
            .collect()
    };
    assert_eq!(
        drugs_of("CYP3A4"),
        drugs_of("CYP3A5"),
        "inhibitors: CYP3A4 and CYP3A5 list the same strong inhibitors"
    );
    let r = run_report(
        &work,
        "PHENOREAD",
        &pheno_report(Some("2.0")),
        &meds("paroxetine\n"),
    );
    let sec = section(&r.rec);
    assert!(
        !sec.contains("Could not read") && sec.contains("phenoconverted by paroxetine"),
        "inhibitors: the parser reads the table: {sec}"
    );
    let boosted = [
        "elvitegravir",
        "indinavir",
        "lopinavir",
        "paritaprevir",
        "saquinavir",
        "tipranavir",
    ];
    assert!(
        boosted.iter().all(|d| ["CYP3A4", "CYP3A5"]
            .iter()
            .all(|g| keys.contains(&(*d, *g)))),
        "inhibitors: each ritonavir-boosted partner the FDA classes as strong has a CYP3A4 and a CYP3A5 row"
    );
}

#[test]
fn a_strong_cyp2d6_inhibitor_phenoconverts_and_cyp2c19_gets_a_note() {
    let work = Scratch::new("pheno");
    let r = run_report(
        &work,
        "PHENO",
        &pheno_report(Some("2.0")),
        &meds("Paroxetine 20 mg daily\nfluconazole\nnotadrug\n# a comment\n\n"),
    );
    assert_eq!(r.rc, 0, "phenoconversion: exits 0");
    assert_eq!(
        cell(&r.rows, "CYP2D6", 4),
        "Poor Metabolizer (phenoconverted by paroxetine)",
        "phenoconversion: strong CYP2D6 inhibitor turns the NM into 'Poor Metabolizer (phenoconverted by paroxetine)'"
    );
    assert_eq!(
        row(&r.rows, "CYP2D6").map(|r| r[2..4].to_vec()),
        Some(strs(&["Normal Metabolizer", "normal"])),
        "phenoconversion: the genotype phenotype is kept beside it"
    );
    let sec = section(&r.rec);
    assert!(
        sec.contains(
            "WARNING: CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype \
             Poor Metabolizer (phenoconverted by paroxetine)"
        ),
        "phenoconversion: a WARNING line with both phenotypes: {sec}"
    );
    assert!(
        sec.contains(
            "the CYP2D6 activity score is adjusted to 0 and the predicted phenotype is a poor metabolizer"
        ),
        "phenoconversion: CPIC's wording for a strong inhibitor"
    );
    assert!(
        cell(&r.rows, "CYP2C19", 4).starts_with("not computed: fluconazole")
            && sec.contains(
                "CYP2C19 genotype phenotype Normal Metabolizer; on fluconazole (strong CYP2C19 inhibitor)"
            ),
        "phenoconversion: CYP2C19 inhibitor gets a note and no converted phenotype"
    );
    assert!(
        sec.contains("Not in the inhibitor table: notadrug."),
        "phenoconversion: a name not in the table is listed, not dropped"
    );
    assert!(
        sec.contains("an aid for your clinician, not advice"),
        "phenoconversion: the docs line says it is an aid for the clinician"
    );
    assert!(
        sec.contains("it can last after the last dose")
            && sec.contains("5 weeks for fluoxetine")
            && sec.contains("tell your clinician about recent use")
            && !sec.contains("holds while the inhibitor is taken. "),
        "phenoconversion: the section says inhibition can outlast the last dose: {sec}"
    );

    // a line that starts with a separator still names its drug
    let r = run_report(
        &work,
        "PHENOSEP",
        &pheno_report(Some("2.0")),
        &meds(", paroxetine\n;\n"),
    );
    assert!(
        cell(&r.rows, "CYP2D6", 4) == "Poor Metabolizer (phenoconverted by paroxetine)"
            && !section(&r.rec).contains("Not in the inhibitor table"),
        "phenoconversion: ', paroxetine' is read as paroxetine"
    );
}

#[test]
fn a_moderate_inhibitor_halves_the_activity_score() {
    let work = Scratch::new("phenomod");
    let r = run_report(
        &work,
        "PHENOMOD",
        &pheno_report(Some("2.0")),
        &meds("duloxetine\n"),
    );
    assert!(
        cell(&r.rows, "CYP2D6", 4) == "Intermediate Metabolizer (phenoconverted by duloxetine)"
            && section(&r.rec).contains("activity score 2 x 0.5 = 1"),
        "phenoconversion: moderate inhibitor, AS 2 x 0.5 = 1 is an intermediate metabolizer"
    );
    assert_eq!(
        cell(&r.rows, "CYP2C19", 4),
        "-",
        "phenoconversion: a gene without an inhibitor on the list gets '-'"
    );
    let r = run_report(
        &work,
        "PHENONOAS",
        &pheno_report(None),
        &meds("duloxetine\n"),
    );
    assert_eq!(
        cell(&r.rows, "CYP2D6", 4),
        "not converted: the report gives no activity score",
        "phenoconversion: moderate inhibitor without an activity score converts nothing"
    );
}

#[test]
fn a_list_that_names_no_drug_changes_nothing() {
    let work = Scratch::new("phenonone");
    let r0 = plain(&work, "PHENONONE", &pheno_report(Some("2.0")));
    let r1 = run_report(
        &work,
        "PHENOEMPTY",
        &pheno_report(Some("2.0")),
        &meds("# nothing taken\n\n"),
    );
    let t0 = fs::read_to_string(work.0.join("PHENONONE/PHENONONE_phenotypes.tsv")).unwrap();
    let t1 = fs::read_to_string(work.0.join("PHENOEMPTY/PHENOEMPTY_phenotypes.tsv")).unwrap();
    assert_eq!(
        t0, t1,
        "phenoconversion: an empty list leaves the phenotypes table as without one"
    );
    assert!(
        section(&r1.rec).contains("The medication list names no drug: no phenotype is converted.")
            && !r1.rec.replace("PHENOEMPTY", "").contains("phenoconverted"),
        "phenoconversion: an empty list says so and converts nothing"
    );
    assert!(
        !r0.rec.contains("Medications and Phenoconversion"),
        "phenoconversion: no list, no section"
    );
}

/// Control: the inhibitor's factor set to 1 must not make a poor
/// metabolizer.
#[test]
fn control_a_factor_of_1_converts_nothing() {
    let work = Scratch::new("phenobroken");
    let broken = edited_inhibitors(
        &work,
        "inhibitors-factor-1.tsv",
        "paroxetine\tCYP2D6\tstrong\t0\t",
        "paroxetine\tCYP2D6\tstrong\t1\t",
    );
    let r = run_report(
        &work,
        "PHENOBROKEN",
        &pheno_report(Some("2.0")),
        &meds_with("paroxetine\n", broken),
    );
    assert!(
        !cell(&r.rows, "CYP2D6", 4).starts_with("Poor Metabolizer"),
        "control: with the factor set to 1 the NM is not converted to a poor metabolizer: {:?}",
        row(&r.rows, "CYP2D6")
    );
}

#[test]
fn a_nan_score_or_a_broken_inhibitor_row_converts_nothing() {
    let work = Scratch::new("phenonan");
    let r = run_report(
        &work,
        "PHENONAN",
        &pheno_report(Some("NaN")),
        &meds("duloxetine\n"),
    );
    assert_eq!(
        cell(&r.rows, "CYP2D6", 4),
        "not converted: the report gives no activity score",
        "phenoconversion: a NaN activity score converts nothing"
    );
    let unreadable = "Could not read the medication list or the inhibitor table";
    let short = work.file(
        "inhibitors-short-row.tsv",
        "Drug\tGene\tStrength\tActivity_score_factor\tClass_source\tRule_source\nparoxetine\n",
    );
    let r = run_report(
        &work,
        "PHENOSHORT",
        &pheno_report(Some("2.0")),
        &meds_with("paroxetine\n", short),
    );
    assert!(
        r.rc == 0 && section(&r.rec).contains(unreadable),
        "phenoconversion: a table row with no Gene cell is reported as unreadable, the report still written"
    );
    let blank = edited_inhibitors(
        &work,
        "inhibitors-blank-gene.tsv",
        "paroxetine\tCYP2D6\t",
        "paroxetine\t \t",
    );
    let r = run_report(
        &work,
        "PHENOBLANK",
        &pheno_report(Some("2.0")),
        &meds_with("paroxetine\n", blank),
    );
    assert!(
        r.rc == 0 && section(&r.rec).contains(unreadable),
        "phenoconversion: a row with a blank Gene cell is reported as unreadable, never read as a known drug"
    );
    let nofac = edited_inhibitors(
        &work,
        "inhibitors-no-factor.tsv",
        "paroxetine\tCYP2D6\tstrong\t0\t",
        "paroxetine\tCYP2D6\tstrong\t\t",
    );
    let r = run_report(
        &work,
        "PHENONOFAC",
        &pheno_report(Some("2.0")),
        &meds_with("paroxetine\n", nofac),
    );
    assert!(
        r.rc == 0 && section(&r.rec).contains(unreadable),
        "phenoconversion: a CYP2D6 row with an empty factor is reported as unreadable, the report still written"
    );
    let outdir = work.0.to_string_lossy().into_owned();
    assert_eq!(
        og(&[
            "cpic-report",
            "--sample",
            "X",
            "--report",
            "r.json",
            "--outdir",
            &outdir,
            "--medications",
            "m.txt"
        ]),
        2,
        "--medications without --inhibitors is refused"
    );
}

#[test]
fn cyp2c9_and_cyp3a5_inhibitors_give_a_note() {
    let work = Scratch::new("pheno2c9");
    let mut rep = pheno_report(Some("2.0"));
    if let Value::Object(m) = at(&mut rep, "genes") {
        m.insert("CYP2C9".to_owned(), dip("*1", "*1", "Normal Metabolizer"));
        m.insert("CYP3A5".to_owned(), dip("*3", "*3", "Poor Metabolizer"));
    }
    let r = run_report(
        &work,
        "PHENO2C9",
        &rep,
        &meds("fluconazole\nketoconazole\n"),
    );
    assert_eq!(
        cell(&r.rows, "CYP2C9", 4),
        "not computed: fluconazole inhibits CYP2C9; CPIC gives no rule that converts the CYP2C9 phenotype",
        "CYP2C9: a moderate inhibitor (fluconazole) changes the reported column to a note"
    );
    assert_eq!(
        row(&r.rows, "CYP2C9").map(|r| r[2..4].to_vec()),
        Some(strs(&["Normal Metabolizer", "normal"])),
        "CYP2C9: the genotype phenotype is kept"
    );
    let sec = section(&r.rec);
    assert!(
        sec.contains(
            "WARNING: CYP2C9 genotype phenotype Normal Metabolizer; on fluconazole (moderate CYP2C9 inhibitor)."
        ),
        "CYP2C9: a WARNING line names the inhibitor: {sec}"
    );
    assert!(
        cell(&r.rows, "CYP3A5", 4).starts_with("not computed: ketoconazole inhibits CYP3A5"),
        "CYP3A5: a strong CYP3A inhibitor (ketoconazole) changes the reported column to a note"
    );
    assert!(
        sec.contains(
            "WARNING: CYP3A5 genotype phenotype Poor Metabolizer; on ketoconazole (strong CYP3A inhibitor, FDA class)."
        ) && !sec.contains("CYP3A5 inhibitor)")
            && !sec.contains("CYP3A4 inhibitor)"),
        "CYP3A5: the FDA strength is the CYP3A pathway's, not the isozyme's: {sec}"
    );
    assert!(
        !sec.contains("can lower CYP3A5 activity") && sec.contains("can lower CYP2C9 activity"),
        "CYP3A5 *3/*3 (poor metabolizer): no line says the inhibitor can lower its activity; CYP2C9 keeps it"
    );
    let r = run_report(
        &work,
        "PHENOBOOSTED",
        &rep,
        &meds("lopinavir/ritonavir 400/100 mg\n"),
    );
    assert!(
        cell(&r.rows, "CYP3A5", 4)
            .starts_with("not computed: lopinavir, ritonavir inhibit CYP3A5;")
            && !section(&r.rec).contains("Not in the inhibitor table"),
        "a boosted combination written 'lopinavir/ritonavir' is matched as both drugs"
    );
    // The strong class is the boosted regimen's, not lopinavir's alone;
    // ritonavir is a strong CYP3A inhibitor by itself (its own label may
    // name the isozyme or the pathway).
    assert!(
        section(&r.rec).contains(
            "on lopinavir (strong CYP3A inhibitor when boosted with ritonavir or cobicistat, FDA class), ritonavir (strong CYP3A inhibitor, FDA class)"
        ),
        "{}",
        section(&r.rec)
    );
    let r = run_report(&work, "PHENOELVITEGRAVIR", &rep, &meds("elvitegravir\n"));
    assert!(
        section(&r.rec).contains(
            "elvitegravir (strong CYP3A inhibitor when boosted with ritonavir or cobicistat, FDA class)"
        ) && !section(&r.rec).contains("elvitegravir (strong CYP3A5 inhibitor)"),
        "elvitegravir alone is no strong CYP3A5 inhibitor: {}",
        section(&r.rec)
    );
    let r = run_report(&work, "PHENO2C9NONE", &rep, &meds("paroxetine\n"));
    assert!(
        cell(&r.rows, "CYP2C9", 4) == "-" && cell(&r.rows, "CYP3A5", 4) == "-",
        "CYP2C9 and CYP3A5: without an inhibitor of theirs on the list the column stays '-'"
    );
}

/// The inhibitor table holds strong CYP3A inhibitors only. Fluconazole is
/// in it for CYP2C19 and CYP2C9, so it is never "not in the table"; the
/// section must still say that its moderate CYP3A inhibition, and that of
/// diltiazem, was not checked, and must not call diltiazem only a brand name
/// or a weak inhibitor.
#[test]
fn a_screen_says_moderate_cyp3a_inhibitors_were_not_checked() {
    let work = Scratch::new("cyp3a-moderate");
    let note = "Moderate CYP3A inhibitors (such as fluconazole, diltiazem, verapamil and erythromycin) are not in the table: CYP3A4 and CYP3A5 were checked for strong inhibitors only.";
    let rep = pheno_report(Some("2.0"));
    let r = run_report(
        &work,
        "PHENOFLUCONAZOLE",
        &rep,
        &meds("fluconazole 200 mg\n"),
    );
    let sec = section(&r.rec);
    assert!(
        sec.contains("on fluconazole (strong CYP2C19 inhibitor)"),
        "{sec}"
    );
    assert!(sec.contains(note), "{sec}");
    let r = run_report(&work, "PHENODILTIAZEM", &rep, &meds("diltiazem\n"));
    let sec = section(&r.rec);
    assert!(
        sec.contains("Not in the inhibitor table: diltiazem."),
        "{sec}"
    );
    assert!(sec.contains("a moderate CYP3A inhibitor"), "{sec}");
    assert!(sec.contains(note), "{sec}");
}

/// `--inhibitors` can name a table with moderate CYP3A inhibitors, or with
/// none: the scope line says what that table let the screen check.
#[test]
fn the_cyp3a_scope_line_follows_the_table_that_was_read() {
    let work = Scratch::new("cyp3a-scope");
    let shipped = fs::read_to_string(inhibitors()).unwrap();
    let mut row = vec!["diltiazem", "CYP3A4", "moderate", "-"];
    row.resize(table_rows(&inhibitors()).0.len(), "test");
    let moderate = work.file(
        "moderate.tsv",
        &format!("{}\n{}\n", shipped.trim_end(), row.join("\t")),
    );
    let none: String = shipped
        .lines()
        .filter(|l| l.starts_with('#') || !l.contains("\tCYP3A"))
        .map(|l| format!("{l}\n"))
        .collect();
    let none = work.file("none.tsv", &none);
    let run = |name: &str, table: String| {
        let r = run_report(
            &work,
            name,
            &pheno_report(Some("2.0")),
            &meds_with("diltiazem\n", table),
        );
        section(&r.rec).to_owned()
    };
    let sec = run("SCOPEMODERATE", moderate);
    assert!(
        sec.contains("checked only for the CYP3A inhibitors in the table (moderate, strong)."),
        "{sec}"
    );
    assert!(!sec.contains("strong inhibitors only"), "{sec}");
    let sec = run("SCOPENONE", none);
    assert!(
        sec.contains("The table lists no CYP3A inhibitor: CYP3A4 and CYP3A5 were not checked."),
        "{sec}"
    );
    assert!(!sec.contains("strong inhibitors only"), "{sec}");
}

// --- 9. disease-variant contraindications ------------------------------------------

const HITS_HEADER: &str = "chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\tgq\tdp\tlow_confidence\tconfirmation\n";

/// One synthetic row of step 06's hits table (no one's variant).
fn hit(gene: &str, clnsig: &str, gt: &str) -> String {
    format!(
        "{HITS_HEADER}chr15\t89300000\tC\tT\t{gt}\t9900001\t{gene}:1\t{clnsig}\tcriteria_provided,_single_submitter\t60\t35\tno\t.\n"
    )
}

fn contra_section(rec: &str) -> &str {
    between(
        rec,
        "Drug Contraindications From Disease Variants (ClinVar hits, step 06):",
        "Uncallable Genes:",
    )
}

fn contra_opts<'a>(table: String, hits: Option<String>, m: Option<&'a str>) -> Opts<'a> {
    Opts {
        contraindications: Some(table),
        hits,
        medications: m,
        ..Opts::default()
    }
}

#[test]
fn contraindication_table_has_the_shape_the_reader_reads() {
    let work = Scratch::new("contraread");
    let (header, rows) = table_rows(&contra());
    assert_eq!(header, CONTRA_COLUMNS, "contraindications: the header");
    let bad: Vec<&Vec<String>> = rows
        .iter()
        .filter(|r| {
            r.len() != 8
                || !r.iter().all(|c| !c.trim().is_empty())
                || !["A", "B", "A/B"].contains(&r[3].as_str())
                || r[5]
                    != format!(
                        "https://api.cpicpgx.org/v1/pair_view?genesymbol=eq.{}",
                        r[0]
                    )
                || !r[6].starts_with("https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=")
                || !["any", "biallelic", "hemi_or_homozygous"].contains(&r[7].as_str())
                || r[2]
                    .split(',')
                    .any(|n| n != n.trim().to_lowercase() || n.is_empty())
                || !r[2]
                    .split(',')
                    .any(|n| Some(n) == r[1].split_whitespace().next())
        })
        .collect();
    assert!(
        bad.is_empty(),
        "contraindications: every row has a gene, a drug, its names, a CPIC level, a note and its sources: {bad:?}"
    );
    let keys: Vec<(&str, &str)> = rows
        .iter()
        .map(|r| (r[0].as_str(), r[1].as_str()))
        .collect();
    let mut unique = keys.clone();
    unique.sort_unstable();
    unique.dedup();
    assert_eq!(
        unique.len(),
        keys.len(),
        "contraindications: no gene-drug pair twice"
    );
    for pair in [
        ("POLG", "valproic acid"),
        ("ASL", "valproic acid"),
        ("ASS1", "valproic acid"),
        ("CPS1", "valproic acid"),
        ("NAGS", "valproic acid"),
        ("OTC", "valproic acid"),
        ("HPRT1", "mycophenolic acid"),
    ] {
        assert!(
            keys.contains(&pair),
            "contraindications: POLG with valproic acid, the urea-cycle genes and HPRT1 are there: {pair:?}"
        );
    }
    assert!(
        !rows.iter().any(|r| r[0] == "SCN1A"),
        "contraindications: SCN1A is left out (no label or guideline names it)"
    );
    let r = run_report(
        &work,
        "CONTRAREAD",
        &pheno_report(Some("2.0")),
        &contra_opts(contra(), None, None),
    );
    let mut order: Vec<&str> = Vec::new();
    for r in &rows {
        if !order.contains(&r[0].as_str()) {
            order.push(&r[0]);
        }
    }
    let sec = contra_section(&r.rec);
    assert!(
        !sec.contains("Could not read")
            && sec.contains(&format!("Genes it would check: {}.", order.join(", "))),
        "contraindications: the parser reads the table: {sec}"
    );
}

#[test]
fn a_pathogenic_polg_hit_adds_the_valproate_warning() {
    let work = Scratch::new("contraplp");
    let rep = pheno_report(Some("2.0"));
    let r = run_report(
        &work,
        "CONTRAPLP",
        &rep,
        &contra_opts(contra(), Some(hit("POLG", "Pathogenic", "0/1")), None),
    );
    let sec = contra_section(&r.rec);
    assert_eq!(r.rc, 0, "contraindications: exits 0");
    assert!(
        sec.contains(
            "WARNING: valproic acid -- POLG chr15:89300000 C>T, genotype 0/1, ClinVar Pathogenic."
        ),
        "contraindications: a pathogenic POLG hit adds the valproic acid WARNING: {sec}"
    );
    assert!(
        sec.contains("mitochondrial disorders caused by POLG mutations")
            && sec.contains("(provisional CPIC level A/B: no CPIC guideline covers this pair)")
            && sec.contains("dailymed.nlm.nih.gov"),
        "contraindications: the line carries the label's note, the CPIC level and the label"
    );
    assert!(
        sec.contains("Review it with your clinician"),
        "contraindications: the section says to review it with a clinician"
    );
    let r = run_report(
        &work,
        "CONTRALP",
        &rep,
        &contra_opts(
            contra(),
            Some(hit("POLG", "Pathogenic/Likely_pathogenic", "1/1")),
            None,
        ),
    );
    assert!(
        contra_section(&r.rec).contains("WARNING: valproic acid -- POLG"),
        "contraindications: Pathogenic/Likely_pathogenic counts"
    );
    for (name, sig) in [
        ("CONTRABEN", "Benign"),
        ("CONTRACONF", "Conflicting_classifications_of_pathogenicity"),
        ("CONTRARISK", "risk_factor"),
    ] {
        let r = run_report(
            &work,
            name,
            &rep,
            &contra_opts(contra(), Some(hit("POLG", sig, "0/1")), None),
        );
        let sec = contra_section(&r.rec);
        assert!(
            !sec.contains("WARNING")
                && sec.contains(
                    "No ClinVar pathogenic or likely pathogenic variant was found among the called variants in POLG"
                ),
            "contraindications: a POLG hit classed {sig} adds no drug line: {sec}"
        );
    }
    let r = run_report(
        &work,
        "CONTRAOTHER",
        &rep,
        &contra_opts(contra(), Some(hit("BRCA2", "Pathogenic", "0/1")), None),
    );
    assert!(
        !contra_section(&r.rec).contains("WARNING"),
        "contraindications: a pathogenic hit in a gene outside the table adds no drug line"
    );
    let r = run_report(
        &work,
        "CONTRAMED",
        &rep,
        &contra_opts(
            contra(),
            Some(hit("POLG", "Likely_pathogenic", "0/1")),
            Some("Valproate 500 mg\n"),
        ),
    );
    assert!(
        contra_section(&r.rec).contains("ClinVar Likely_pathogenic; ON THE MEDICATION LIST."),
        "contraindications: valproate on the medication list is marked"
    );
    let r = run_report(
        &work,
        "CONTRANOTON",
        &rep,
        &contra_opts(
            contra(),
            Some(hit("POLG", "Pathogenic", "0/1")),
            Some("paroxetine\n"),
        ),
    );
    assert!(
        contra_section(&r.rec).contains("WARNING: valproic acid")
            && !r.rec.contains("ON THE MEDICATION LIST"),
        "contraindications: a drug not on the list is not marked"
    );
}

#[test]
fn contraindications_require_call_evidence_from_the_hits_file() {
    let work = Scratch::new("contraevidence");
    let report = pheno_report(Some("2.0"));
    let base = "##fileformat=VCFv4.2\n";
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let row = "chr15\t89300000\t1\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic";
    let legacy = "chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\nchr15\t89300000\tC\tT\t0/1\t1\tPOLG:5428\tPathogenic\t.";
    for (name, specimen, confirmed) in [
        (
            "ARRAY",
            format!("{base}##source=OwnGenome-chip-to-vcf\n{header}{row}\tGT\t0/1\n"),
            false,
        ),
        (
            "ARRAYMEASURED",
            format!("{base}##source=OwnGenome-chip-to-vcf\n{header}{row}\tGT:GQ:DP\t0/1:60:35\n"),
            false,
        ),
        ("GENOTYPE", format!("{base}{header}{row}\tGT\t0/1\n"), false),
        ("ARCHIVE", legacy.to_owned(), false),
        (
            "SEQUENCED",
            format!("{base}{header}{row}\tGT:GQ:DP\t0/1:60:35\n"),
            true,
        ),
    ] {
        let got = run_report(
            &work,
            name,
            &report,
            &contra_opts(contra(), Some(specimen), None),
        );
        let text = contra_section(&got.rec);
        assert_eq!(
            text.contains("WARNING: valproic acid -- POLG"),
            confirmed,
            "{text}"
        );
        assert_eq!(
            text.contains("need clinical confirmation"),
            !confirmed,
            "{text}"
        );
    }
    let other_gene = row.replace("POLG:5428", "BRCA1:672");
    let unrelated = run_report(
        &work,
        "ARRAYOTHER",
        &report,
        &contra_opts(
            contra(),
            Some(format!(
                "{base}##source=OwnGenome-chip-to-vcf\n{header}{other_gene}\tGT\t0/1\n"
            )),
            None,
        ),
    );
    assert!(!contra_section(&unrelated.rec).contains("need clinical confirmation"));
}

/// An empty screen says what it did not check, on both of its branches, and
/// names a genotyping array as the input. It is not a test for the disorders.
#[test]
fn an_empty_contraindication_screen_says_its_scope() {
    let work = Scratch::new("contrascope");
    let report = pheno_report(Some("2.0"));
    let base = "##fileformat=VCFv4.2\n";
    let chip = "##source=OwnGenome-chip-to-vcf\n";
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let polg = "chr15\t89300000\t1\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic";
    let brca1 = polg.replace("POLG:5428", "BRCA1:672");
    let scope = "This is not a test for these disorders: copy-number changes, variants ClinVar does not list, and positions the data did not read are not checked.";
    let none = "No ClinVar pathogenic or likely pathogenic variant was found among the called variants in POLG, ";
    let held = "No ClinVar hit with sufficient call evidence for the drug screen in POLG, ";
    for (name, hits, lead, array) in [
        (
            "SCOPESEQ",
            format!("{base}{header}{brca1}\tGT:GQ:DP\t0/1:60:35\n"),
            none,
            false,
        ),
        (
            "SCOPECHIP",
            format!("{base}{chip}{header}{brca1}\tGT\t0/1\n"),
            none,
            true,
        ),
        (
            "SCOPEHELD",
            format!("{base}{chip}{header}{polg}\tGT\t0/1\n"),
            held,
            true,
        ),
        (
            "SCOPELOW",
            format!("{base}{header}{polg}\tGT\t0/1\n"),
            held,
            false,
        ),
    ] {
        let got = run_report(
            &work,
            name,
            &report,
            &contra_opts(contra(), Some(hits), None),
        );
        let text = contra_section(&got.rec);
        assert!(!text.contains("WARNING"), "{name}: {text}");
        assert!(text.contains(lead), "{name}: {text}");
        assert!(text.contains(scope), "{name}: {text}");
        assert_eq!(
            text.contains("Input: genotyping array."),
            array,
            "{name}: {text}"
        );
        assert!(
            !text.contains("No pathogenic or likely pathogenic ClinVar hit in"),
            "{name}: {text}"
        );
    }
}

#[test]
fn contraindications_hold_calls_below_the_call_floor_or_failing_ft() {
    let work = Scratch::new("contrafloor");
    let report = pheno_report(Some("2.0"));
    let base = "##fileformat=VCFv4.2\n";
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let row = "chr15\t89300000\t1\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic";
    let legacy =
        "chrom\tpos\tref\talt\tgenotype\tgq\tdp\tgeneinfo\tclnsig\nchr15\t89300000\tC\tT\t0/1";
    for (name, specimen, confirmed) in [
        // Below the default floor (GQ 30, DP 10).
        (
            "GQZERO",
            format!("{base}{header}{row}\tGT:GQ:DP\t0/1:0:35\n"),
            false,
        ),
        (
            "DPLOW",
            format!("{base}{header}{row}\tGT:GQ:DP\t0/1:60:2\n"),
            false,
        ),
        (
            "GQFRACTION",
            format!("{base}{header}{row}\tGT:GQ:DP\t0/1:29.5:35\n"),
            false,
        ),
        // The sample's genotype filter failed.
        (
            "FTFAIL",
            format!("{base}{header}{row}\tGT:GQ:DP:FT\t0/1:60:35:LowGQ\n"),
            false,
        ),
        (
            "FTPASS",
            format!("{base}{header}{row}\tGT:GQ:DP:FT\t0/1:60:35:PASS\n"),
            true,
        ),
        (
            "FTDOT",
            format!("{base}{header}{row}\tGT:GQ:DP:FT\t0/1:60:35:.\n"),
            true,
        ),
        // The hits file's own floor wins over the default.
        (
            "CUSTOMHIGH",
            format!("{base}##PGP_CALL_FLOOR=GQ=70,DP=10\n{header}{row}\tGT:GQ:DP\t0/1:60:35\n"),
            false,
        ),
        (
            "CUSTOMLOW",
            format!("{base}##PGP_CALL_FLOOR=GQ=0,DP=0\n{header}{row}\tGT:GQ:DP\t0/1:5:3\n"),
            true,
        ),
        // A legacy table has no low_confidence column: it cannot say whether the
        // call was an array probe or passed a custom floor, so even good metrics
        // are held for confirmation, never warned on and never dropped.
        (
            "LEGACYLOW",
            format!("{legacy}\t5\t35\tPOLG:5428\tPathogenic\n"),
            false,
        ),
        (
            "LEGACYHELD",
            format!("{legacy}\t60\t35\tPOLG:5428\tPathogenic\n"),
            false,
        ),
    ] {
        let got = run_report(
            &work,
            name,
            &report,
            &contra_opts(contra(), Some(specimen), None),
        );
        let text = contra_section(&got.rec);
        assert_eq!(
            text.contains("WARNING: valproic acid -- POLG"),
            confirmed,
            "{name}: {text}"
        );
        assert_eq!(
            text.contains("need clinical confirmation"),
            !confirmed,
            "{name}: {text}"
        );
    }
}

#[test]
fn contraindications_use_the_named_vcf_sample() {
    let work = Scratch::new("contra-samples");
    let report = pheno_report(Some("2.0"));
    let hits = "\
##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFIRST\tSECOND\n\
chr15\t89300001\t.\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic\tGT:GQ:DP\t0/0:60:35\t0/1:60:35\n\
chr15\t89300002\t.\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:35\t0/1:.:.\n";
    let opts = contra_opts(contra(), Some(hits.to_owned()), None);
    for (sample, pos, other_pos, held) in [
        ("SECOND", 89300001, 89300002, true),
        ("FIRST", 89300002, 89300001, false),
    ] {
        let got = run_report(&work, sample, &report, &opts);
        assert_eq!(got.rc, 0);
        let text = contra_section(&got.rec);
        assert_eq!(
            text.matches("WARNING: valproic acid -- POLG").count(),
            1,
            "{text}"
        );
        assert!(
            text.contains(&format!("chr15:{pos} C>T, genotype 0/1")),
            "{text}"
        );
        assert!(!text.contains(&format!("chr15:{other_pos}")), "{text}");
        assert_eq!(
            text.contains("1 ClinVar hit(s) need clinical confirmation"),
            held,
            "{text}"
        );
    }
    let unknown = run_report(&work, "ABSENT", &report, &opts);
    assert_eq!(unknown.rc, 0);
    let text = contra_section(&unknown.rec);
    assert!(text.contains("Not checked:"), "{text}");
    assert!(!text.contains("WARNING: valproic acid"), "{text}");
}

/// Step 06 hits TSV (`og clinvar hits --table`) honors serialized
/// `low_confidence`, `confirmation`, and `part_of` identity.
#[test]
fn clinvar_hits_tsv_honors_confidence_confirmation_and_part_of() {
    let work = Scratch::new("tsvconf");
    let report = pheno_report(Some("2.0"));
    let to_tsv = |vcf: &str| -> String {
        let mut out = Vec::new();
        og_clinvar::hits::write_table(vcf.as_bytes(), &mut out).unwrap();
        String::from_utf8(out).unwrap()
    };

    // 1. Array POLG hit with GQ 60, DP 35 is marked low_confidence=yes and
    //    confirmation=array; TSV consumer must hold it instead of warning.
    let array_vcf = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr15\t89300000\t1\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:35\n";
    let got = run_report(
        &work,
        "TSVARRAY",
        &report,
        &contra_opts(contra(), Some(to_tsv(array_vcf)), None),
    );
    let text = contra_section(&got.rec);
    assert!(
        !text.contains("WARNING: valproic acid -- POLG"),
        "array TSV hit should be held: {text}"
    );
    assert!(text.contains("need clinical confirmation"), "{text}");

    // 2. Call below a custom higher floor (GQ 80) but above default (GQ 30)
    //    is marked low_confidence=yes; TSV consumer must hold it.
    let custom_floor_vcf = "##fileformat=VCFv4.2\n##PGP_CALL_FLOOR=GQ=80,DP=10\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr15\t89300000\t1\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:35\n";
    let got = run_report(
        &work,
        "TSVFLOOR",
        &report,
        &contra_opts(contra(), Some(to_tsv(custom_floor_vcf)), None),
    );
    let text = contra_section(&got.rec);
    assert!(
        !text.contains("WARNING: valproic acid -- POLG"),
        "custom-floor TSV hit should be held: {text}"
    );
    assert!(text.contains("need clinical confirmation"), "{text}");

    // 3. Confident sequencing call passes and warns.
    let seq_vcf = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr15\t89300000\t1\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:35\n";
    let got = run_report(
        &work,
        "TSVSEQ",
        &report,
        &contra_opts(contra(), Some(to_tsv(seq_vcf)), None),
    );
    let text = contra_section(&got.rec);
    assert!(
        text.contains("WARNING: valproic acid -- POLG"),
        "confident sequencing TSV hit should warn: {text}"
    );
    assert!(!text.contains("need clinical confirmation"), "{text}");

    // 4. Confirmation reason alone holds a row even if low_confidence is no.
    let conf_only = "chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\tzygosity\tcombined_allele\tdp\tgq\tlow_confidence\tconfirmation\tclndn\n\
chr15\t89300000\tC\tT\t0/1\t1\tPOLG:5428\tPathogenic\t.\thet\t.\t35\t60\tno\tgenotyping array call; confirm by clinical sequencing\t.\n";
    let got = run_report(
        &work,
        "TSVCONFONLY",
        &report,
        &contra_opts(contra(), Some(conf_only.to_owned()), None),
    );
    let text = contra_section(&got.rec);
    assert!(!text.contains("WARNING: valproic acid -- POLG"), "{text}");
    assert!(text.contains("need clinical confirmation"), "{text}");

    // 5. Heterozygous HPRT1 combined allele + its PGP_PART_OF parts via
    //    step 06 hits TSV counts as one allele (NOTE, not 2-variant WARNING).
    let head =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHPRT\n";
    let row = |pos: &str, r: &str, a: &str, extra: &str| {
        format!(
            "chrX\t{pos}\t.\t{r}\t{a}\t.\tPASS\tGENEINFO=HPRT1:3251;CLNSIG=Pathogenic{extra}\tGT:GQ:DP\t0/1:60:35\n"
        )
    };
    let part = ";PGP_PART_OF=chrX:134499000:GCC:ATG";
    let combined_vcf = format!(
        "{head}{}{}{}",
        row(
            "134499000",
            "GCC",
            "ATG",
            ";PGP_JOINED_FROM=chrX:134499000:G:A|chrX:134499002:C:G"
        ),
        row("134499000", "G", "A", part),
        row("134499002", "C", "G", part)
    );
    let got = run_report(
        &work,
        "TSVHPRT",
        &report,
        &contra_opts(contra(), Some(to_tsv(&combined_vcf)), None),
    );
    let text = contra_section(&got.rec);
    assert!(
        !text.contains("WARNING: mycophenolic acid"),
        "combined allele + parts in TSV must not double-count: {text}"
    );
    assert_eq!(text.matches("NOTE: mycophenolic acid").count(), 3, "{text}");

    // 6. Legacy 16-column TSV (no part_of column) with combined_allele prose
    //    holds those rows so they cannot be double-counted.
    let no_part_col = "chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\tzygosity\tcombined_allele\tdp\tgq\tlow_confidence\tconfirmation\tclndn\n\
chrX\t134499000\tGCC\tATG\t0/1\t.\tHPRT1:3251\tPathogenic\t.\thet\tcombined allele of chrX:134499000 G>A + chrX:134499002 C>G; unphased, so the parts may sit on different haplotypes\t35\t60\tno\t.\t.\n\
chrX\t134499000\tG\tA\t0/1\t.\tHPRT1:3251\tPathogenic\t.\thet\tpart of a combined allele: chrX:134499000 GCC>ATG; unphased, so the parts may sit on different haplotypes\t35\t60\tno\t.\t.\n";
    let got = run_report(
        &work,
        "TSVNOPART",
        &report,
        &contra_opts(contra(), Some(no_part_col.to_owned()), None),
    );
    let text = contra_section(&got.rec);
    assert!(!text.contains("WARNING: mycophenolic acid"), "{text}");
    assert!(text.contains("need clinical confirmation"), "{text}");
}

#[test]
fn no_or_an_unreadable_hits_table() {
    let work = Scratch::new("contranohits");
    let rep = pheno_report(Some("2.0"));
    let r = run_report(
        &work,
        "CONTRANOHITS",
        &rep,
        &contra_opts(contra(), None, None),
    );
    let sec = contra_section(&r.rec);
    assert!(
        sec.contains("Not checked: no current ClinVar hits table")
            && sec.contains("or its table is older than the VCF")
            && sec.contains("POLG"),
        "contraindications: without a hits table the genes are listed as not checked"
    );
    let r = run_report(
        &work,
        "CONTRABADHITS",
        &rep,
        &contra_opts(contra(), Some("nothing\there\n".to_owned()), None),
    );
    assert!(
        r.rc == 0 && contra_section(&r.rec).contains("Could not read the ClinVar hits table"),
        "contraindications: an unreadable hits table is reported, the report still written"
    );
    let r = plain(&work, "CONTRANONE", &rep);
    assert!(
        !r.rec.contains("Drug Contraindications"),
        "contraindications: without the table there is no section"
    );
    let outdir = work.0.to_string_lossy().into_owned();
    assert_eq!(
        og(&[
            "cpic-report",
            "--sample",
            "X",
            "--report",
            "r.json",
            "--outdir",
            &outdir,
            "--clinvar-hits",
            "h.tsv"
        ]),
        2,
        "--clinvar-hits without --contraindications is refused"
    );
}

/// Control: the same hit with the POLG row taken out of the table gives no
/// valproate line.
#[test]
fn control_without_the_polg_row_no_valproate_line() {
    let work = Scratch::new("contractrl");
    let text = fs::read_to_string(contra()).unwrap();
    let kept: String = text
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("POLG\t"))
        .collect();
    assert_ne!(kept, text, "the control took the POLG row out");
    let nopolg = work.file("contraindications-no-polg.tsv", &kept);
    let r = run_report(
        &work,
        "CONTRACTRL",
        &pheno_report(Some("2.0")),
        &contra_opts(nopolg, Some(hit("POLG", "Pathogenic", "0/1")), None),
    );
    assert!(
        !contra_section(&r.rec).contains("valproic acid"),
        "control: without the POLG row the same hit gives no valproic acid line"
    );
}

/// PGx calls from a chip-to-vcf.sh file are labelled as array calls in the
/// gene results, the drug lines and a WARNING the summary carries; a VCF
/// from sequencing, or none, leaves the report as it was.
#[test]
fn array_input_labels_every_call_as_an_array_call() {
    let work = Scratch::new("array");
    let ann = o(vec![
        (
            "phenotypes",
            o(vec![("DPYD", s("Intermediate Metabolizer"))]),
        ),
        ("classification", s("Strong")),
        ("drugRecommendation", s("Reduce the starting dose by 50%.")),
        (
            "genotypes",
            a(vec![o(vec![(
                "diplotypes",
                a(vec![o(vec![("gene", s("DPYD")), ("label", s("*1/*2A"))])]),
            )])]),
        ),
    ]);
    let data = with(
        genes(vec![
            ("DPYD", dip("*1", "*2A", "Intermediate Metabolizer")),
            ("CYP3A5", dip("*1", "*1", "Normal Metabolizer")),
        ]),
        "drugs",
        cpic_drugs("fluorouracil", vec![ann]),
    );
    const CHIP: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
                        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    const WGS: &str = "##fileformat=VCFv4.2\n##source=DeepVariant\n\
                       #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let chip = run_report(
        &work,
        "CHIP",
        &data,
        &Opts {
            vcf: Some(CHIP),
            ..Opts::default()
        },
    );
    assert_eq!(chip.rc, 0, "{}", chip.rec);
    assert!(
        chip.rec
            .lines()
            .any(|l| l.starts_with("WARNING: The input VCF holds genotyping array (chip) calls.")),
        "a WARNING the summary keeps says the input is array data: {}",
        chip.rec
    );
    for gene in ["DPYD", "CYP3A5"] {
        let row = between(&chip.rec, "Gene Results:", "Affected Medications:")
            .lines()
            .find(|l| l.starts_with(gene))
            .unwrap_or_default();
        assert!(
            row.ends_with("[Genotyping array call. Confirm with clinical testing]"),
            "the {gene} result is labelled an array call: {row:?}"
        );
    }
    let b = block(&chip.rec, "DPYD");
    assert!(
        b.contains("Unverified: a genotyping array call. Confirm with clinical testing")
            && b.contains("Reduce the starting dose by 50%."),
        "the DPYD drug lines say the call is unverified and keep the guidance: {b}"
    );
    // The phenotypes table says it too, in a last column a summary rebuilt
    // from the saved table reads.
    assert_eq!(
        table_head(&work, "CHIP"),
        strs(&["Gene", "Diplotype", "Phenotype", "Status", "Call_source"])
    );
    for gene in ["DPYD", "CYP3A5"] {
        assert_eq!(
            cell(&chip.rows, gene, 4),
            "genotyping array",
            "the {gene} row records the array source"
        );
    }

    let wgs = run_report(
        &work,
        "SEQ",
        &data,
        &Opts {
            vcf: Some(WGS),
            ..Opts::default()
        },
    );
    let wgs_head = table_head(&work, "SEQ");
    let none = plain(&work, "SEQ", &data);
    assert!(
        wgs.rec == none.rec && !wgs.rec.contains("genotyping array"),
        "a sequencing VCF changes nothing: {}",
        wgs.rec
    );
    assert!(
        wgs.rows == none.rows && wgs_head == table_head(&work, "SEQ"),
        "a sequencing VCF leaves the phenotypes table as it was"
    );
    assert_eq!(
        wgs_head,
        strs(&["Gene", "Diplotype", "Phenotype", "Status"])
    );
}

/// The header row of a run's phenotypes table.
fn table_head(work: &Scratch, name: &str) -> Vec<String> {
    let path = work.0.join(name).join(format!("{name}_phenotypes.tsv"));
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .next()
        .unwrap_or_default()
        .split('\t')
        .map(str::to_owned)
        .collect()
}

/// A --vcf whose header cannot be read (a missing file, a corrupt gzip, a
/// header that ends before #CHROM) never gives an unqualified report: every
/// call is marked as of unknown source, in the text and in the table.
#[test]
fn unreadable_input_vcf_marks_every_call_of_unknown_source() {
    let work = Scratch::new("array-unknown");
    let data = genes(vec![
        ("DPYD", dip("*1", "*2A", "Intermediate Metabolizer")),
        ("CYP3A5", dip("*1", "*1", "Normal Metabolizer")),
    ]);
    let corrupt = work.0.join("corrupt.vcf.gz");
    fs::create_dir_all(&work.0).unwrap();
    fs::write(&corrupt, b"\x1f\x8b\x08\x00not a gzip stream at all").unwrap();
    let cases = [
        (
            "MISSING",
            Opts {
                vcf_path: Some(work.0.join("absent.vcf.gz").to_string_lossy().into_owned()),
                ..Opts::default()
            },
        ),
        (
            "CORRUPT",
            Opts {
                vcf_path: Some(corrupt.to_string_lossy().into_owned()),
                ..Opts::default()
            },
        ),
        (
            "CUT",
            Opts {
                vcf: Some("##fileformat=VCFv4.2\n##source=DeepVariant\n"),
                ..Opts::default()
            },
        ),
    ];
    for (name, opts) in &cases {
        let r = run_report(&work, name, &data, opts);
        let dir = work.0.join(name);
        let input = dir.join("input.vcf");
        let vcf = opts
            .vcf_path
            .as_deref()
            .unwrap_or_else(|| input.to_str().unwrap());
        let (code, _, err) = og_output(&[
            "cpic-report",
            "--sample",
            name,
            "--report",
            dir.join("report.json").to_str().unwrap(),
            "--outdir",
            dir.to_str().unwrap(),
            "--vcf",
            vcf,
        ]);
        assert_eq!(code, 0);
        assert!(!err.contains(vcf));
        assert!(
            !err.contains(
                std::path::Path::new(vcf)
                    .file_name()
                    .unwrap()
                    .to_str()
                    .unwrap()
            )
        );
        let warning = if opts.vcf.is_some() {
            "WARNING: --vcf ends before its #CHROM line"
        } else {
            "WARNING: could not read the header of --vcf"
        };
        assert!(err.contains(&format!(
            "{warning}; every VCF-derived call is marked as of unknown source"
        )));
        assert_eq!(r.rc, 0, "{name}: {}", r.rec);
        assert!(
            r.rec.lines().any(|l| l.starts_with(
                "WARNING: The header of the input VCF could not be read, so this report cannot tell whether its calls come from a genotyping array (chip)."
            )),
            "{name}: a WARNING the summary keeps says the source is unknown: {}",
            r.rec
        );
        for gene in ["DPYD", "CYP3A5"] {
            let row = between(&r.rec, "Gene Results:", "Affected Medications:")
                .lines()
                .find(|l| l.starts_with(gene))
                .unwrap_or_default();
            assert!(
                row.ends_with(&format!("[{}]", og_clinvar::UNKNOWN_SOURCE_REVIEW)),
                "{name}: the {gene} result is marked of unknown source: {row:?}"
            );
            assert_eq!(cell(&r.rows, gene, 4), "unknown", "{name}: {gene} row");
        }
        assert!(
            block(&r.rec, "DPYD").contains("Unverified: the call source is not known."),
            "{name}: the DPYD drug lines say the call is unverified: {}",
            r.rec
        );
        assert_eq!(
            table_head(&work, name),
            strs(&["Gene", "Diplotype", "Phenotype", "Status", "Call_source"])
        );
    }
}

/// PharmCAT's own HTML report shows the same chip-derived diplotypes and
/// drug recommendations as step 27, so `html-warning` gives it the same
/// warning, once, right after `<body>`. A sequencing VCF changes nothing; an
/// unreadable header gives the unknown-source warning.
#[test]
fn html_warning_marks_pharmcats_own_report_for_array_input() {
    let work = Scratch::new("html-warning");
    const PAGE: &str = "<!DOCTYPE html>\n<html><head><title>PharmCAT</title></head>\n<body class=\"report\">\n<h1>DPYD</h1><p>fluorouracil: Reduce the starting dose by 50%.</p>\n</body></html>\n";
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let row = "chr1\t97450058\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n";
    let chip = work.file(
        "chip.vcf",
        &format!("##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n{header}{row}"),
    );
    let seq = work.file(
        "seq.vcf",
        &format!("##fileformat=VCFv4.2\n##source=DeepVariant\n{header}{row}"),
    );
    let cut = work.file("cut.vcf", "##fileformat=VCFv4.2\n##source=Deep");
    let run = |vcf: &str, html: &str| {
        og_pgx::main(&strs(&["html-warning", "--vcf", vcf, "--html", html]))
    };

    let html = work.file("chip.report.html", PAGE);
    assert_eq!(run(&chip, &html), 0);
    let page = fs::read_to_string(&html).unwrap();
    let banner = "<body class=\"report\"><div id=\"og-call-source-warning\" role=\"alert\"";
    assert!(page.contains(banner), "the warning opens the body: {page}");
    assert!(
        page.contains("WARNING: The input VCF holds genotyping array (chip) calls.")
            && page.contains("Confirm with clinical testing before acting on any of them."),
        "the warning is step 27's: {page}"
    );
    // Step 27 marks each outside call in its text. PharmCAT's page does not,
    // so its warning names the genes and no mark.
    assert!(
        !page.contains("[outside call]")
            && page.contains("such as CYP2D6, HLA-A, HLA-B and MT-RNR1"),
        "the warning points to a mark this page does not have: {page}"
    );
    assert_eq!(
        page.replacen(
            &page[page.find("<div id=").unwrap()..page.find(" -->").unwrap() + 4],
            "",
            1
        ),
        PAGE,
        "nothing else on the page changes"
    );
    assert_eq!(run(&chip, &html), 0);
    assert_eq!(
        fs::read_to_string(&html).unwrap(),
        page,
        "a second run adds no second warning"
    );

    let html = work.file("seq.report.html", PAGE);
    assert_eq!(run(&seq, &html), 0);
    let page = fs::read_to_string(&html).unwrap();
    assert_eq!(
        page.replacen("<!-- og-call-source: unmarked -->", "", 1),
        PAGE,
        "a sequencing VCF adds only the comment that records it"
    );
    assert!(page.contains("<body class=\"report\"><!-- og-call-source: unmarked -->"));

    for vcf in [cut.clone(), work.path("missing.vcf.gz")] {
        let html = work.file("cut.report.html", PAGE);
        assert_eq!(run(&vcf, &html), 0);
        let page = fs::read_to_string(&html).unwrap();
        assert!(
            page.contains("id=\"og-call-source-warning\"")
                && page.contains("cannot tell whether its calls come from a genotyping array"),
            "an unreadable header gives the unknown-source warning: {page}"
        );
        assert!(!page.contains("[outside call]"), "{page}");
    }

    assert_eq!(
        run(&chip, &work.path("no-such.report.html")),
        1,
        "a report that cannot be read is an error"
    );
}

/// Only a call that says PharmCAT made it from the VCF has the VCF's source.
#[test]
fn a_gene_without_a_call_source_is_not_labelled_an_array_call() {
    let work = Scratch::new("array-no-source");
    let mut silent = dip("*1", "*1", "Normal Metabolizer");
    let Value::Object(fields) = &mut silent else {
        panic!()
    };
    fields.shift_remove("callSource");
    let odd = with(
        dip("*1", "*1", "Normal Metabolizer"),
        "callSource",
        s("SOMETHING_ELSE"),
    );
    let data = genes(vec![
        ("DPYD", dip("*1", "*2A", "Intermediate Metabolizer")),
        ("CYP3A5", silent),
        ("TPMT", odd),
    ]);
    const CHIP: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
                        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let r = run_report(
        &work,
        "S",
        &data,
        &Opts {
            vcf: Some(CHIP),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0, "{}", r.rec);
    for (gene, source, note) in [
        ("DPYD", "genotyping array", og_clinvar::ARRAY_REVIEW),
        ("CYP3A5", "unknown", og_clinvar::UNKNOWN_SOURCE_REVIEW),
        ("TPMT", "unknown", og_clinvar::UNKNOWN_SOURCE_REVIEW),
    ] {
        assert_eq!(cell(&r.rows, gene, 4), source, "{gene}");
        let row = between(&r.rec, "Gene Results:", "Affected Medications:")
            .lines()
            .find(|l| l.starts_with(gene))
            .unwrap_or_default();
        assert!(row.ends_with(&format!("[{note}]")), "{gene}: {row:?}");
    }
}

/// The pipeline's PharmCAT report can come from another VCF than the one at
/// hand: its source is the one `html-warning` recorded in the HTML report
/// that the run's record pairs with it, and unknown without one.
#[test]
fn a_pipeline_report_takes_its_call_source_from_its_html_report() {
    let work = Scratch::new("pipeline-source");
    let data = genes(vec![("DPYD", dip("*1", "*2A", "Intermediate Metabolizer"))]);
    let json = dumps(&data, &Dump::default()).unwrap();
    let head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let chip = work.file(
        "chip.vcf",
        &format!("##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n{head}"),
    );
    let seq = work.file(
        "seq.vcf",
        &format!("##fileformat=VCFv4.2\n##source=DeepVariant\n{head}"),
    );
    let cut = work.file("cut.vcf", "##fileformat=VCFv4.2\n");
    let paired = |name: &str, vcf: Option<&str>, json: &str| {
        let html = work.file(
            &format!("{name}.report.html"),
            "<html><body><h1>DPYD</h1></body></html>",
        );
        if let Some(vcf) = vcf {
            assert_eq!(og(&["html-warning", "--vcf", vcf, "--html", &html]), 0);
        }
        let page = fs::read(&html).unwrap();
        let line = |key: &str, bytes: &[u8]| {
            format!(
                "{key}\t{}\t{}\n",
                bytes.len(),
                og_pgx::origin::sha256_hex(bytes)
            )
        };
        work.file(
            &format!("{name}.report.html.pair.tsv"),
            &format!(
                "version\tpharmcat-pair-v1\n{}{}",
                line("json", json.as_bytes()),
                line("html", &page)
            ),
        );
        fs::rename(
            work.path(&format!("{name}.report.html.pair.tsv")),
            work.path(&format!("{name}.report.pair.tsv")),
        )
        .unwrap();
        html
    };
    let unpaired = paired("unpaired", Some(&seq), &json);
    fs::remove_file(work.path("unpaired.report.pair.tsv")).unwrap();
    for (name, html, want) in [
        (
            "array",
            paired("array", Some(&chip), &json),
            "genotyping array",
        ),
        ("sequencing", paired("sequencing", Some(&seq), &json), ""),
        ("cut", paired("cut", Some(&cut), &json), "unknown"),
        ("no-record", paired("no-record", None, &json), "unknown"),
        (
            "other-run",
            paired("other-run", Some(&seq), "{}"),
            "unknown",
        ),
        ("unpaired", unpaired, "unknown"),
        ("absent", work.path("absent.report.html"), "unknown"),
    ] {
        let r = run_report(
            &work,
            name,
            &data,
            &Opts {
                pharmcat_html: Some(html),
                ..Opts::default()
            },
        );
        assert_eq!(r.rc, 0, "{name}: {}", r.rec);
        assert_eq!(cell(&r.rows, "DPYD", 4), want, "{name}");
        assert_eq!(
            r.rec.contains("WARNING:"),
            !want.is_empty(),
            "{name}: {}",
            r.rec
        );
    }
    // One report has one source.
    let d = work.path("array");
    assert_eq!(
        og(&[
            "cpic-report",
            "--sample",
            "S",
            "--report",
            &format!("{d}/report.json"),
            "--outdir",
            &d,
            "--vcf",
            &seq,
            "--pharmcat-html",
            &work.path("array.report.html"),
        ]),
        2
    );
}

/// Two HPRT1 variants in the hits VCF give the mycophenolate review
/// WARNING; a combined allele with its PGP_PART_OF parts stays one allele.
#[test]
fn hprt1_two_variants_from_the_hits_vcf() {
    let work = Scratch::new("hprt1vcf");
    let report = pheno_report(Some("2.0"));
    let head =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHPRT\n";
    let row = |pos: &str, r: &str, a: &str, extra: &str| {
        format!(
            "chrX\t{pos}\t.\t{r}\t{a}\t.\tPASS\tGENEINFO=HPRT1:3251;CLNSIG=Pathogenic{extra}\tGT:GQ:DP\t0/1:60:35\n"
        )
    };
    let two = format!(
        "{head}{}{}",
        row("134499000", "G", "A", ""),
        row("134499500", "C", "T", "")
    );
    let got = run_report(
        &work,
        "HPRT",
        &report,
        &contra_opts(contra(), Some(two), None),
    );
    let text = contra_section(&got.rec);
    assert_eq!(
        text.matches("WARNING: mycophenolic acid -- HPRT1").count(),
        2,
        "{text}"
    );
    assert!(
        text.contains("2 variants in HPRT1 (phase not known)"),
        "{text}"
    );
    let part = ";PGP_PART_OF=chrX:134499000:GCC:ATG";
    let combined = format!(
        "{head}{}{}{}",
        row(
            "134499000",
            "GCC",
            "ATG",
            ";PGP_JOINED_FROM=chrX:134499000:G:A|chrX:134499002:C:G"
        ),
        row("134499000", "G", "A", part),
        row("134499002", "C", "G", part)
    );
    let got = run_report(
        &work,
        "HPRT",
        &report,
        &contra_opts(contra(), Some(combined), None),
    );
    let text = contra_section(&got.rec);
    assert!(!text.contains("WARNING: mycophenolic acid"), "{text}");
    assert_eq!(text.matches("NOTE: mycophenolic acid").count(), 3, "{text}");
}

/// A synthetic report: CYP2D6 *1/*1x≥3, an ultrarapid metabolizer whose
/// activity score PharmCAT gives only as a lower bound (`≥4.0`, `≥5.0`).
fn duplication_report(score: &str) -> Value {
    let mut d6 = dip("*1", "*1x≥3", "Ultrarapid Metabolizer");
    if let Value::Array(v) = at(&mut d6, "sourceDiplotypes")
        && let Value::Object(m) = &mut v[0]
    {
        m.insert("activityScore".to_owned(), s(score));
    }
    o(vec![
        ("pharmcatVersion", s("3.4.0")),
        ("genes", o(vec![("CYP2D6", d6)])),
    ])
}

#[test]
fn a_moderate_inhibitor_reads_a_lower_bound_activity_score() {
    // CPIC multiplies the score by 0.5 for a moderate inhibitor. At least
    // 4 gives at least 2, Normal or Ultrarapid: not converted, and the
    // reason is the bound, not a missing score. At least 5 gives at least
    // 2.5, above 2.25 whatever the true score: Ultrarapid.
    let work = Scratch::new("phenobound");
    let r = run_report(
        &work,
        "PHENOBOUND4",
        &duplication_report("≥4.0"),
        &meds("duloxetine\n"),
    );
    assert_eq!(
        cell(&r.rows, "CYP2D6", 4),
        "not converted: the report gives only a lower bound for the activity score (at least 4), and multiplied by 0.5 it allows Normal Metabolizer or Ultrarapid Metabolizer"
    );
    let r = run_report(
        &work,
        "PHENOBOUND5",
        &duplication_report("≥5.0"),
        &meds("duloxetine\n"),
    );
    assert_eq!(
        cell(&r.rows, "CYP2D6", 4),
        "Ultrarapid Metabolizer (phenoconverted by duloxetine)"
    );
    assert!(
        section(&r.rec).contains("activity score at least 5 x 0.5 = at least 2.5"),
        "{}",
        section(&r.rec)
    );
}

/// Every boosted partner keeps the strong CYP3A4 and CYP3A5 rows of its
/// regimen in the inhibitor table. The table is read at run time, so og
/// compiles no extra asset in.
#[test]
fn every_boosted_partner_has_its_cyp3a_rows_in_the_table() {
    let path =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/pgx_inhibitors.tsv");
    let table = std::fs::read_to_string(path).expect("read assets/pgx_inhibitors.tsv");
    for drug in og_pgx::sections::BOOSTED_PARTNERS {
        for gene in ["CYP3A4", "CYP3A5"] {
            assert!(
                table
                    .lines()
                    .any(|l| l.starts_with(&format!("{drug}\t{gene}\tstrong\t"))),
                "{drug} {gene}"
            );
        }
    }
}

/// DPYD from the fallback table: tegafur has no CPIC recommendation, so the
/// fallback names DPWG for it; a normal DPYD gets no medications block.
#[test]
fn dpyd_fallback_names_dpwg_for_tegafur() {
    let tegafur = "tegafur: CPIC gives no tegafur recommendation; see the DPWG DPYD guideline (https://pmc.ncbi.nlm.nih.gov/articles/PMC7080718/)";
    let work = Scratch::new("dpyd-tegafur");
    let data = genes(vec![
        (
            "DPYD",
            dip("Reference", "c.1905+1G>A", "Intermediate Metabolizer"),
        ),
        ("CYP2C19", dip("*1", "*2", "Intermediate Metabolizer")),
    ]);
    let r = plain(&work, "TEGAFUR", &data);
    assert_eq!(r.rc, 0, "tegafur: exits 0");
    let b = block(&r.rec, "DPYD");
    assert!(
        b.contains("pipeline fallback table") && b.contains("tegafur"),
        "DPYD: the static table when the report names no drug: {b}"
    );
    assert!(b.contains(tegafur), "DPYD: tegafur is sent to DPWG: {b}");
    assert!(
        !block(&r.rec, "CYP2C19").contains("DPWG"),
        "CYP2C19 fallback: no tegafur line"
    );

    let work = Scratch::new("dpyd-normal");
    let data = genes(vec![(
        "DPYD",
        dip("Reference", "Reference", "Normal Metabolizer"),
    )]);
    let r = plain(&work, "DPYDNORMAL", &data);
    assert_eq!(r.rc, 0, "normal DPYD: exits 0");
    assert!(
        !r.rec.contains("PMC7080718"),
        "normal DPYD: no tegafur line: {}",
        r.rec
    );
}

/// The ambiguous-gene line counts the possible diplotypes and, apart, the
/// distinct phenotypes among them: three diplotypes with two phenotypes are
/// not "three possible diplotypes with different phenotypes".
#[test]
fn the_ambiguous_line_counts_diplotypes_and_phenotypes_apart() {
    let work = Scratch::new("ambig-count");
    let one = |a2: &str, phen: &str| {
        o(vec![
            ("allele1", o(vec![("name", s("*1"))])),
            ("allele2", o(vec![("name", s(a2))])),
            ("label", s(&format!("*1/{a2}"))),
            ("phenotypes", a(vec![s(phen)])),
        ])
    };
    let data = genes(vec![(
        "CYP2C19",
        o(vec![(
            "sourceDiplotypes",
            a(vec![
                one("*1", "Normal Metabolizer"),
                one("*2", "Intermediate Metabolizer"),
                one("*3", "Intermediate Metabolizer"),
            ]),
        )]),
    )]);
    let r = plain(&work, "COUNT", &data);
    assert!(
        r.rec.contains(
            "  CYP2C19 -- 3 possible diplotypes, 2 different phenotypes (Normal Metabolizer, Intermediate Metabolizer)."
        ),
        "{}",
        r.rec
    );
}

/// PharmCAT puts drug-level caveats in `drugs.<source>.<drug>.messages`.
/// The phenytoin one says the CYP2C9 dose holds only for people without
/// HLA-B*15:02; each shows once under the drug, from every source, and a
/// message PharmCAT ties to another gene stays out of the block.
#[test]
fn drug_messages_print_once_under_the_drug() {
    let work = Scratch::new("drugmsg");
    let hla = "The displayed recommendation for CYP2C9 and phenytoin is ONLY valid for \
               non-carriers of the HLA-B*15:02 high-risk allele. PharmCAT Named Allele \
               Matcher does not determine HLA status.";
    let hemi = "PharmCAT reports based on VCF file input and some VCF files do not specify \
                hemizygous (one X chromosome) and instead represent samples as homozygous.";
    let msg = |gene: Value, text: &str| {
        o(vec![
            ("rule_name", s("synthetic")),
            ("exception_type", s("note")),
            ("matches", o(vec![("gene", gene)])),
            ("message", s(text)),
        ])
    };
    let drug = |name: &str, gene: &str, phen: &str, rec: &str, messages: Vec<Value>| {
        o(vec![
            ("name", s(name)),
            ("messages", a(messages)),
            (
                "guidelines",
                a(vec![o(vec![(
                    "annotations",
                    a(vec![o(vec![
                        ("phenotypes", o(vec![(gene, s(phen))])),
                        ("classification", s("Moderate")),
                        ("drugRecommendation", s(rec)),
                    ])]),
                )])]),
            ),
        ])
    };
    let phenytoin = |rec: &str| {
        drug(
            "phenytoin",
            "CYP2C9",
            "Intermediate Metabolizer",
            rec,
            vec![
                msg(Value::Null, &format!("<b>{hla}</b>")),
                msg(s("G6PD"), hemi),
            ],
        )
    };
    let data = with(
        genes(vec![
            ("CYP2C9", dip("*1", "*3", "Intermediate Metabolizer")),
            ("G6PD", dip("A-", "A-", "Deficient")),
        ]),
        "drugs",
        o(vec![
            (
                "CPIC Guideline Annotation",
                o(vec![
                    (
                        "phenytoin",
                        phenytoin("Use approximately 25% less than typical maintenance dose."),
                    ),
                    (
                        "dapsone",
                        drug(
                            "dapsone",
                            "G6PD",
                            "Deficient",
                            "Avoid dapsone.",
                            vec![msg(s("G6PD"), hemi)],
                        ),
                    ),
                ]),
            ),
            (
                "FDA Label Annotation",
                o(vec![("phenytoin", phenytoin("See the label."))]),
            ),
        ]),
    );
    let r = plain(&work, "DRUGMSG", &data);
    assert_eq!(r.rc, 0);
    let b = block(&r.rec, "CYP2C9");
    let note = format!("        PharmCAT note: {hla}");
    assert!(
        b.contains(&format!(
            "- phenytoin [CPIC, Moderate]: Use approximately 25% less than typical maintenance dose.\n{note}"
        )),
        "the HLA-B*15:02 caveat sits under the CYP2C9 phenytoin row:\n{b}"
    );
    assert_eq!(
        b.matches("HLA-B*15:02").count(),
        1,
        "the caveat shows once though two sources carry it:\n{b}"
    );
    assert!(
        !b.contains("hemizygous"),
        "a message PharmCAT ties to G6PD stays out of the CYP2C9 block:\n{b}"
    );
    let g = block(&r.rec, "G6PD");
    assert!(
        g.contains(&format!(
            "- dapsone [CPIC, Moderate]: Avoid dapsone.\n        PharmCAT note: {hemi}"
        )),
        "the G6PD block keeps the hemizygous caveat:\n{g}"
    );
}

/// One caveat on two drugs shows under each drug, once. The message objects
/// are PharmCAT's own, from `docs/examples/pharmcat.example.report.json` at
/// v3.4.0: the HLA-B*15:02 note PharmCAT puts on CPIC phenytoin and
/// fosphenytoin (tied to no gene) and the G6PD hemizygous note on CPIC
/// dapsone and primaquine, which FDA's dapsone repeats. The example calls
/// CYP2C9 and G6PD normal, so here they are non-normal calls.
#[test]
fn a_note_on_two_drugs_shows_under_each_drug() {
    let work = Scratch::new("drugmsg2");
    let hla = "The displayed recommendation for CYP2C9 and phenytoin is ONLY valid for \
               non-carriers of the HLA-B*15:02 high-risk allele. PharmCAT Named Allele \
               Matcher does not determine HLA status. CPIC guidance: Fos-/Phenytoin is \
               contraindicated in individuals with the HLA-B*15:02 variant allele \
               (\"HLA-B*15:02-positive\") due to significantly increased risk of \
               fos-/phenytoin-induced cutaneous adverse reactions of Stevens-Johnson \
               syndrome (SJS) and toxic epidermal necrolysis (TEN). In HLA-B*15:02 \
               carriers, carbamazepine should not be used as an alternative. Alternative \
               medications such as oxcarbazepine, eslicarbazepine acetate, and lamotrigine \
               have some evidence linking SJS/TEN with the HLA-B*15:02 allele, and thus \
               caution should be used in choosing alternatives to phenytoin.";
    let hemi = "PharmCAT reports based on VCF file input and some VCF files do not specify \
                hemizygous (one X chromosome) and instead represent samples as homozygous. \
                See PharmCAT FAQs (https://pharmcat.org/faqs/).";
    let msg = |rule: &str, gene: Value, text: &str| {
        o(vec![
            ("rule_name", s(rule)),
            ("exception_type", s("note")),
            ("matches", o(vec![("gene", gene)])),
            ("message", s(text)),
        ])
    };
    let drug = |name: &str, gene: &str, phen: &str, rec: &str, messages: Vec<Value>| {
        o(vec![
            ("name", s(name)),
            ("messages", a(messages)),
            (
                "guidelines",
                a(vec![o(vec![(
                    "annotations",
                    a(vec![o(vec![
                        ("phenotypes", o(vec![(gene, s(phen))])),
                        ("classification", s("Moderate")),
                        ("drugRecommendation", s(rec)),
                    ])]),
                )])]),
            ),
        ])
    };
    let hla_note = || msg("Phenytoin_HLA-B warning", Value::Null, hla);
    let hemi_note = || msg("G6PD hemizygous samples", s("G6PD"), hemi);
    let cyp = |name: &str| {
        drug(
            name,
            "CYP2C9",
            "Intermediate Metabolizer",
            "Use approximately 25% less than typical maintenance dose.",
            vec![hla_note()],
        )
    };
    let g6pd = |name: &str, rec: &str| drug(name, "G6PD", "Deficient", rec, vec![hemi_note()]);
    let data = with(
        genes(vec![
            ("CYP2C9", dip("*1", "*3", "Intermediate Metabolizer")),
            ("G6PD", dip("A-", "A-", "Deficient")),
        ]),
        "drugs",
        o(vec![
            (
                "CPIC Guideline Annotation",
                o(vec![
                    ("phenytoin", cyp("phenytoin")),
                    ("fosphenytoin", cyp("fosphenytoin")),
                    ("dapsone", g6pd("dapsone", "Avoid dapsone.")),
                    ("primaquine", g6pd("primaquine", "Avoid primaquine.")),
                ]),
            ),
            (
                "FDA Label Annotation",
                o(vec![("dapsone", g6pd("dapsone", "See the label."))]),
            ),
        ]),
    );
    let r = plain(&work, "DRUGMSG2", &data);
    assert_eq!(r.rc, 0);
    let b = block(&r.rec, "CYP2C9");
    for d in ["phenytoin", "fosphenytoin"] {
        assert!(
            b.contains(&format!(
                "- {d} [CPIC, Moderate]: Use approximately 25% less than typical maintenance dose.\n        PharmCAT note: {hla}"
            )),
            "the HLA-B*15:02 caveat sits under {d}:\n{b}"
        );
    }
    assert_eq!(b.matches("ONLY valid").count(), 2, "once per drug:\n{b}");
    let g = block(&r.rec, "G6PD");
    for (d, rec) in [
        ("dapsone", "Avoid dapsone."),
        ("primaquine", "Avoid primaquine."),
    ] {
        assert!(
            g.contains(&format!(
                "- {d} [CPIC, Moderate]: {rec}\n        PharmCAT note: {hemi}"
            )),
            "the hemizygous caveat sits under {d}:\n{g}"
        );
    }
    assert_eq!(
        g.matches("hemizygous").count(),
        2,
        "once per drug, though FDA's dapsone repeats it:\n{g}"
    );
}

/// A PharmCAT report with TPMT *1/*3A and NUDT15 *1/*1, and CPIC's
/// azathioprine recommendation for the two together, as PharmCAT gives it:
/// one annotation with both diplotypes. NUDT15's *3 position has the call
/// given, or none when it is not read.
fn thiopurine_report(nudt15_star3_call: Option<&str>) -> Value {
    thiopurine_report_of(nudt15_star3_call, "*1", "Normal Metabolizer")
}

/// As [`thiopurine_report`], with NUDT15 *1/`second` of `phenotype`.
fn thiopurine_report_of(nudt15_star3_call: Option<&str>, second: &str, phenotype: &str) -> Value {
    let call = nudt15_star3_call.map_or("null".to_owned(), |c| format!("\"{c}\""));
    let text = format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{
            "TPMT": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                "allele1": {{"name": "*1"}}, "allele2": {{"name": "*3A"}},
                "label": "*1/*3A", "phenotypes": ["Intermediate Metabolizer"]}}]}},
            "NUDT15": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                "allele1": {{"name": "*1"}}, "allele2": {{"name": "{second}"}},
                "label": "*1/{second}", "phenotypes": ["{phenotype}"]}}],
                "variants": [{{"position": 1, "dbSnpId": "rs116855232", "call": {call}, "alleles": ["*3"]}}]}}
        }}, "drugs": {{"CPIC Guideline Annotation": {{"azathioprine": {{"name": "azathioprine",
            "guidelines": [{{"annotations": [{{"classification": "Strong",
                "drugRecommendation": "Synthetic joint recommendation for TPMT intermediate and NUDT15 {rec}.",
                "phenotypes": {{"NUDT15": "{phenotype}", "TPMT": "Intermediate Metabolizer"}},
                "genotypes": [{{"diplotypes": [
                    {{"gene": "NUDT15", "label": "*1/{second}"}},
                    {{"gene": "TPMT", "label": "*1/*3A"}}]}}]}}]}}]}}}}}}}}"#,
        rec = phenotype.split(' ').next().unwrap().to_lowercase(),
    );
    loads(&text).unwrap()
}

#[test]
fn a_combined_recommendation_is_held_while_the_other_gene_is_incomplete() {
    // CPIC's thiopurine recommendations are for the TPMT and the NUDT15
    // phenotype together. With NUDT15's *3 position not read, NUDT15 is
    // incomplete, so the TPMT row must not show the recommendation made
    // for NUDT15 normal; it names NUDT15 and the unread position instead.
    let work = Scratch::new("thiopurine-cogene");
    let r = plain(&work, "UNREAD", &thiopurine_report(None));
    assert_eq!(r.rc, 0);
    assert_eq!(cell(&r.rows, "NUDT15", 3), "incomplete");
    let b = block(&r.rec, "TPMT");
    assert!(
        !b.contains("Synthetic joint recommendation"),
        "the joint recommendation is held: {b}"
    );
    assert!(
        b.contains(
            "azathioprine [CPIC]: Not given here. This recommendation is for a combined genotype and also depends on NUDT15, which is incomplete here (positions not read: rs116855232)."
        ),
        "{b}"
    );
    // The control: NUDT15's position read as reference, the same report
    // shows the recommendation under TPMT.
    let r = plain(&work, "READ", &thiopurine_report(Some("C/C")));
    assert_eq!(r.rc, 0);
    assert_eq!(cell(&r.rows, "NUDT15", 3), "normal");
    let b = block(&r.rec, "TPMT");
    assert!(
        b.contains("azathioprine [CPIC, Strong]: Synthetic joint recommendation for TPMT intermediate and NUDT15 normal."),
        "{b}"
    );
    assert!(!b.contains("Not given here"), "{b}");
    // NUDT15 *1/*2 already names a changed function, so its status is
    // non-normal. With the *3 position not read it may be *2/*3, so the row
    // made for *1/*2 is held just the same, and the drug is still named.
    let im = "Intermediate Metabolizer";
    let r = plain(&work, "UNREAD2", &thiopurine_report_of(None, "*2", im));
    assert_eq!(r.rc, 0);
    assert_eq!(cell(&r.rows, "NUDT15", 3), "non-normal");
    let b = block(&r.rec, "TPMT");
    assert!(!b.contains("Synthetic joint recommendation"), "{b}");
    assert!(
        b.contains(
            "azathioprine [CPIC]: Not given here. This recommendation is for a combined genotype and also depends on NUDT15, which is incomplete here (positions not read: rs116855232). Confirm with clinical testing."
        ),
        "{b}"
    );
    // NUDT15's own block holds the same recommendation: it is the row for
    // the pair, and the pair is not settled while NUDT15 may be *2/*3.
    let b = block(&r.rec, "NUDT15");
    assert!(
        !b.contains("Synthetic joint recommendation"),
        "the joint recommendation is held under NUDT15 too: {b}"
    );
    assert!(
        b.contains(
            "azathioprine [CPIC]: Not given here. This recommendation is for a combined genotype and also depends on NUDT15's own call, which is incomplete here (positions not read: rs116855232). Confirm with clinical testing."
        ),
        "{b}"
    );
    let r = plain(&work, "READ2", &thiopurine_report_of(Some("C/C"), "*2", im));
    let joint = "azathioprine [CPIC, Strong]: Synthetic joint recommendation for TPMT intermediate and NUDT15 intermediate.";
    for gene in ["TPMT", "NUDT15"] {
        let b = block(&r.rec, gene);
        assert!(b.contains(joint), "{gene}: {b}");
        assert!(!b.contains("Not given here"), "{gene}: {b}");
    }
}

#[test]
fn a_combined_recommendation_shows_when_any_row_with_its_text_fits() {
    // CPIC can give two TPMT and NUDT15 combinations the same words. The
    // row for a NUDT15 genotype this sample does not have must not hide the
    // row for the one it has, whichever PharmCAT lists first.
    let annotation = |nudt15: &str| {
        format!(
            r#"{{"classification": "Strong", "drugRecommendation": "Synthetic shared recommendation.",
                "phenotypes": {{"NUDT15": "Normal Metabolizer", "TPMT": "Intermediate Metabolizer"}},
                "genotypes": [{{"diplotypes": [
                    {{"gene": "NUDT15", "label": "{nudt15}"}},
                    {{"gene": "TPMT", "label": "*1/*3A"}}]}}]}}"#
        )
    };
    let report = |rows: [&str; 2]| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{
                "TPMT": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                    "allele1": {{"name": "*1"}}, "allele2": {{"name": "*3A"}},
                    "label": "*1/*3A", "phenotypes": ["Intermediate Metabolizer"]}}]}},
                "NUDT15": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                    "allele1": {{"name": "*1"}}, "allele2": {{"name": "*1"}},
                    "label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}}]}}
            }}, "drugs": {{"CPIC Guideline Annotation": {{"azathioprine": {{"name": "azathioprine",
                "guidelines": [{{"annotations": [{}]}}]}}}}}}}}"#,
            rows.map(annotation).join(",")
        ))
        .unwrap()
    };
    let work = Scratch::new("cogene-same-text");
    for (name, rows) in [
        ("FITS_LAST", ["*1/*2", "*1/*1"]),
        ("FITS_FIRST", ["*1/*1", "*1/*2"]),
    ] {
        let r = plain(&work, name, &report(rows));
        assert_eq!(r.rc, 0);
        let b = block(&r.rec, "TPMT");
        assert_eq!(
            b.matches("azathioprine [CPIC, Strong]: Synthetic shared recommendation.")
                .count(),
            1,
            "{name}: {b}"
        );
        assert!(!b.contains("Not given here"), "{name}: {b}");
    }
    // The control: no row fits, so the recommendation is held, once.
    let r = plain(&work, "FITS_NONE", &report(["*1/*2", "*1/*3"]));
    let b = block(&r.rec, "TPMT");
    assert!(!b.contains("Synthetic shared recommendation"), "{b}");
    assert_eq!(
        b.matches("azathioprine [CPIC]: Not given here.").count(),
        1,
        "{b}"
    );
}

#[test]
fn applicable_unresolved_cogene_holds_guidance_while_non_applicable_does_not() {
    // PharmCAT can list an undetermined HLA-A diplotype beside HLA-B on a
    // carbamazepine annotation. When HLA-A has no applicable implication
    // ("HLA-A: n/a"), an unresolved HLA-A must NOT hold HLA-B's guidance;
    // when HLA-A has an applicable implication, an unresolved HLA-A MUST hold it.
    let report = |hla_a_impl: &str| {
        let text = format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{
                "HLA-B": {{"callSource": "OUTSIDE", "sourceDiplotypes": [{{
                    "allele1": {{"name": "*15:02"}}, "allele2": {{"name": "*15:02"}},
                    "label": "*15:02/*15:02", "phenotypes": ["HLA-B*15:02 positive"]}}]}},
                "HLA-A": {{"callSource": "OUTSIDE", "sourceDiplotypes": []}}
            }}, "drugs": {{"CPIC Guideline Annotation": {{"carbamazepine": {{"name": "carbamazepine",
                "guidelines": [{{"annotations": [{{"classification": "Strong",
                    "drugRecommendation": "Do not use carbamazepine.",
                    "implications": ["HLA-B: Increased risk", "{hla_a_impl}"],
                    "phenotypes": {{"HLA-B": "HLA-B*15:02 positive"}},
                    "genotypes": [{{"diplotypes": [
                        {{"gene": "HLA-B", "label": "*15:02/*15:02"}},
                        {{"gene": "HLA-A", "label": "Unknown/Unknown"}}]}}]}}]}}]}}}}}}}}"#
        );
        loads(&text).unwrap()
    };
    let work = Scratch::new("cogene-implication-filter");
    // HLA-B is an outside call: step 36's table confirms it.
    let confirmed = Opts {
        consensus: Some(vec![("HLA-B", "*15:02/*15:02", "yes")]),
        ..Opts::default()
    };
    let plain = |work: &Scratch, name: &str, data: &Value| run_report(work, name, data, &confirmed);

    // Non-applicable unresolved HLA-A does NOT hold HLA-B's carbamazepine guidance.
    let r = plain(&work, "NONAPP", &report("HLA-A: n/a"));
    assert_eq!(r.rc, 0);
    let b = block(&r.rec, "HLA-B");
    assert!(
        b.contains("carbamazepine [CPIC, Strong]: Do not use carbamazepine."),
        "non-applicable unresolved HLA-A should not hold guidance: {b}"
    );
    assert!(!b.contains("Not given here"), "{b}");

    // Applicable unresolved HLA-A DOES hold HLA-B's carbamazepine guidance.
    let r = plain(&work, "APP", &report("HLA-A: Increased risk"));
    assert_eq!(r.rc, 0);
    let b = block(&r.rec, "HLA-B");
    assert!(
        !b.contains("Do not use carbamazepine."),
        "applicable unresolved HLA-A must hold guidance: {b}"
    );
    assert!(
        b.contains("carbamazepine [CPIC]: Not given here. This recommendation is for a combined genotype and also depends on HLA-A"),
        "{b}"
    );
}

#[test]
fn a_held_recommendation_keeps_the_drug_note_and_a_row_without_one_stays_listed() {
    // PharmCAT's note on the drug still stands when the joint recommendation
    // is held.
    let work = Scratch::new("cogene-note");
    let mut joint = thiopurine_report(None);
    *at(
        at(at(&mut joint, "drugs"), "CPIC Guideline Annotation"),
        "azathioprine",
    ) = with(
        at(
            at(at(&mut joint, "drugs"), "CPIC Guideline Annotation"),
            "azathioprine",
        )
        .clone(),
        "messages",
        a(vec![o(vec![(
            "message",
            s("Synthetic note on azathioprine."),
        )])]),
    );
    let r = plain(&work, "NOTE", &joint);
    let b = block(&r.rec, "TPMT");
    assert!(
        b.contains("Not given here")
            && b.contains("PharmCAT note: Synthetic note on azathioprine."),
        "{b}"
    );
    // CPIC's warfarin row names CYP2C9 with VKORC1 and gives no
    // recommendation text. An incomplete CYP2C9 holds nothing there: warfarin
    // stays listed under VKORC1.
    let report = loads(
        r#"{"pharmcatVersion": "3.4.0", "genes": {
            "VKORC1": {"callSource": "MATCHER", "sourceDiplotypes": [{
                "allele1": {"name": "rs9923231 variant (T)"}, "allele2": {"name": "rs9923231 variant (T)"},
                "label": "rs9923231 variant (T)/rs9923231 variant (T)", "phenotypes": []}]},
            "CYP2C9": {"callSource": "MATCHER", "sourceDiplotypes": [{
                "allele1": {"name": "*1"}, "allele2": {"name": "*1"},
                "label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}],
                "variants": [{"position": 1, "dbSnpId": "rs1057910", "call": null, "alleles": ["*3"]}]}
        }, "drugs": {"CPIC Guideline Annotation": {"warfarin": {"name": "warfarin",
            "guidelines": [{"annotations": [{"classification": null, "drugRecommendation": null,
                "genotypes": [{"diplotypes": [
                    {"gene": "CYP2C9", "label": "*1/*1"},
                    {"gene": "VKORC1", "label": "rs9923231 variant (T)/rs9923231 variant (T)"}]}]}]}]}}}}"#,
    )
    .unwrap();
    let r = plain(&work, "WARFARIN", &report);
    assert_eq!(cell(&r.rows, "CYP2C9", 3), "incomplete");
    let b = block(&r.rec, "VKORC1");
    assert!(
        b.contains("- warfarin [CPIC]") && !b.contains("Not given here"),
        "{b}"
    );
}

/// PharmCAT and pypgx both call a gene but disagree: the recommendations
/// name the gene, both calls and the drugs, and do not say all is well.
#[test]
fn a_gene_both_tools_called_differently_is_named() {
    let work = Scratch::new("pypgx-conflict");
    let data = genes(vec![
        (
            "CYP2C19",
            with(
                dip("*1", "*1", "Normal Metabolizer"),
                "relatedDrugs",
                a(vec![
                    o(vec![("name", s("clopidogrel"))]),
                    o(vec![("name", s("voriconazole"))]),
                ]),
            ),
        ),
        ("CYP2D6", dip("*1", "*1", "Normal Metabolizer")),
        ("CYP2C9", dip("*1", "*1", "Normal Metabolizer")),
    ]);
    let r = run_report(
        &work,
        "CONFLICT",
        &data,
        &Opts {
            pypgx: Some(vec![
                ("CYP2C19", "*1/*2", "Intermediate Metabolizer"),
                ("CYP2D6", "*1/*2", "Normal Metabolizer"),
                ("CYP2C9", "*1/*1", "Normal Metabolizer"),
            ]),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0, "conflict: exits 0");
    let warn: Vec<&str> = r
        .rec
        .lines()
        .filter(|l| l.trim_start().starts_with("WARNING:"))
        .collect();
    assert_eq!(
        warn,
        [
            "  WARNING: PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer). PharmCAT's guidance for clopidogrel, voriconazole is not confirmed by pypgx: confirm CYP2C19 with a clinical test before acting on it."
        ],
        "conflict: one WARNING line, on one line so the summary keeps all of it: {}",
        r.rec
    );
    assert!(
        r.rec.contains(
            "  NOTE: PharmCAT called CYP2D6 *1/*1 (Normal Metabolizer) and pypgx (step 32) called *1/*2 (Normal Metabolizer): the diplotypes differ, both phenotypes are normal."
        ),
        "conflict: a disagreement with two normal phenotypes is a NOTE: {}",
        r.rec
    );
    assert!(
        !r.rec
            .contains("No gene that PharmCAT could not call has a pypgx call"),
        "conflict: the all-clear line is not printed: {}",
        r.rec
    );
    assert!(
        !r.rec.contains("CYP2C9 *1/*1"),
        "conflict: a concordant gene gets no line: {}",
        r.rec
    );
}

/// UGT1A1 is Indeterminate at gene level and Normal in the drug annotations:
/// the note that says so is no part of the phenotype, so another normal call
/// of pypgx is a NOTE. An Intermediate one stays a WARNING.
#[test]
fn the_note_of_a_drug_level_phenotype_is_no_part_of_it() {
    let work = Scratch::new("pypgx-drug-level");
    for (function, note) in [("Normal", true), ("Intermediate", false)] {
        let phenotype = format!("{function} Metabolizer");
        let data = ugt1a1_report(
            dip("*1", "*80", "Indeterminate"),
            Some(vec![iann(&phenotype, "*1/*80", None)]),
        );
        let r = run_report(
            &work,
            &function.to_uppercase(),
            &data,
            &Opts {
                pypgx: Some(vec![("UGT1A1", "*1/*1", "Normal Metabolizer")]),
                ..Opts::default()
            },
        );
        let said = format!("UGT1A1 *1/*80 ({phenotype} {INDET_NOTE})");
        assert_eq!(
            r.rec.contains(&format!("NOTE: PharmCAT called {said}")),
            note,
            "{}",
            r.rec
        );
        assert_eq!(
            r.rec
                .contains("WARNING: PharmCAT and pypgx (step 32) disagree on UGT1A1"),
            !note,
            "{}",
            r.rec
        );
    }
}

/// CPIC's azathioprine row under TPMT also rests on NUDT15. When the two
/// tools disagree on NUDT15 alone, the warning names the drug, so the joint
/// row is covered; its text stays PharmCAT's, as it does for any gene.
#[test]
fn a_disagreement_on_the_second_gene_of_a_joint_row_names_its_drug() {
    let work = Scratch::new("pypgx-conflict-joint");
    let r = run_report(
        &work,
        "JOINT",
        &thiopurine_report(Some("C/C")),
        &Opts {
            pypgx: Some(vec![
                ("TPMT", "*1/*3A", "Intermediate Metabolizer"),
                ("NUDT15", "*1/*3", "Intermediate Metabolizer"),
            ]),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0);
    assert!(
        block(&r.rec, "TPMT").contains("azathioprine [CPIC, Strong]: Synthetic joint"),
        "{}",
        r.rec
    );
    let warn: Vec<&str> = r
        .rec
        .lines()
        .filter(|l| l.contains("WARNING: PharmCAT and pypgx (step 32) disagree on "))
        .collect();
    assert_eq!(warn.len(), 1, "{}", r.rec);
    assert!(
        warn[0].contains("disagree on NUDT15:")
            && warn[0].contains("PharmCAT's guidance for azathioprine"),
        "{}",
        warn[0]
    );
}

/// pypgx calls CYP2D6 with a whole-gene deletion that its phenotype string
/// hides (Normal Metabolizer beside PharmCAT's Normal Metabolizer): the two
/// diplotypes differ, and the copy-number change makes it a WARNING, not
/// the both-normal NOTE. A normal CNV call keeps the NOTE.
#[test]
fn a_structural_disagreement_under_normal_phenotypes_is_a_warning() {
    let work = Scratch::new("pypgx-conflict-cnv");
    let data = genes(vec![
        (
            "CYP2D6",
            with(
                dip("*1", "*1", "Normal Metabolizer"),
                "relatedDrugs",
                a(vec![o(vec![("name", s("codeine"))])]),
            ),
        ),
        ("CYP2C19", dip("*1", "*1", "Normal Metabolizer")),
    ]);
    let opts = |cnv: &'static str| Opts {
        pypgx: Some(vec![
            ("CYP2D6", "*1/*5", "Normal Metabolizer"),
            ("CYP2C19", "*1/*1", "Normal Metabolizer"),
        ]),
        cnv: vec![("CYP2D6", cnv)],
        ..Opts::default()
    };
    let r = run_report(&work, "CNV", &data, &opts("WholeDel1"));
    assert_eq!(r.rc, 0);
    let warn: Vec<&str> = r
        .rec
        .lines()
        .filter(|l| l.trim_start().starts_with("WARNING:"))
        .collect();
    assert_eq!(
        warn,
        [
            "  WARNING: PharmCAT and pypgx (step 32) disagree on CYP2D6: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*5 (Normal Metabolizer, copy-number call WholeDel1). PharmCAT's guidance for codeine is not confirmed by pypgx: confirm CYP2D6 with a clinical test before acting on it."
        ],
        "{}",
        r.rec
    );
    assert!(!r.rec.contains("both phenotypes are normal"), "{}", r.rec);
    let r = run_report(&work, "CNV-NORMAL", &data, &opts("Normal"));
    assert!(
        r.rec.contains(
            "  NOTE: PharmCAT called CYP2D6 *1/*1 (Normal Metabolizer) and pypgx (step 32) called *1/*5 (Normal Metabolizer): the diplotypes differ, both phenotypes are normal."
        ),
        "{}",
        r.rec
    );
}

/// The phenoconversion section and its warning line for `gene`, on the
/// medication list `list`, with `related` as PharmCAT's related drugs of
/// CYP2D6 when given.
fn self_listed(name: &str, list: &str, related: Option<&[&str]>) -> (String, Report) {
    let work = Scratch::new(name);
    let mut report = pheno_report(Some("2.0"));
    if let Some(drugs) = related
        && let Value::Object(genes) = at(&mut report, "genes")
        && let Some(Value::Object(d6)) = genes.get_mut("CYP2D6")
    {
        d6.insert(
            "relatedDrugs".to_owned(),
            a(drugs.iter().map(|d| o(vec![("name", s(d))])).collect()),
        );
    }
    let r = run_report(&work, &name.to_uppercase(), &report, &meds(list));
    (section(&r.rec).to_owned(), r)
}

fn warning_of<'a>(sec: &'a str, gene: &str) -> &'a str {
    sec.lines()
        .find(|l| l.starts_with(&format!("  WARNING: {gene} genotype phenotype")))
        .unwrap_or_else(|| panic!("no {gene} warning: {sec}"))
}

fn drug_list<'a>(sec: &'a str, gene: &str) -> Option<&'a str> {
    sec.lines()
        .find(|l| l.contains(&format!("Drugs affected by {gene}:")))
}

#[test]
fn an_inhibitor_is_not_listed_among_the_drugs_it_converts() {
    // Paroxetine is a strong CYP2D6 inhibitor and a CYP2D6 drug. CPIC's
    // SSRI guideline allows for its own inhibition, so the converted
    // phenotype is for the other drugs (codeine, a substrate): paroxetine
    // is left out of the list, and the warning itself says why, so the
    // reports and the live page, which keep only the warning, say it too.
    let paroxetine = "Not for paroxetine itself: CPIC's SSRI guideline allows for paroxetine's own CYP2D6 inhibition, so read its guidance with the genotype phenotype.";
    let (sec, r) = self_listed("phenoself", "paroxetine\ncodeine\n", None);
    let listed = drug_list(&sec, "CYP2D6").unwrap_or_else(|| panic!("no drug list: {sec}"));
    assert!(listed.contains("codeine"), "{listed}");
    assert!(!listed.contains("paroxetine"), "{listed}");
    let warning = warning_of(&sec, "CYP2D6");
    assert!(warning.ends_with(&format!(". {paroxetine}")), "{warning}");
    assert_eq!(sec.matches("Not for paroxetine itself").count(), 1, "{sec}");
    assert_eq!(
        cell(&r.rows, "CYP2D6", 4),
        "Poor Metabolizer (phenoconverted by paroxetine)"
    );
    // Paroxetine alone: the same warning, and it is in no drug list.
    let (sec, _) = self_listed("phenoselfalone", "paroxetine\n", None);
    assert!(warning_of(&sec, "CYP2D6").ends_with(paroxetine), "{sec}");
    assert!(
        drug_list(&sec, "CYP2D6").is_none_or(|l| !l.contains("paroxetine")),
        "{sec}"
    );
    // With another CYP2D6 inhibitor its guidance does not allow for that
    // one: the warning names it, and sends paroxetine to the clinician
    // instead of to the genotype phenotype.
    let (sec, _) = self_listed("phenoselfother", "paroxetine\nbupropion\ncodeine\n", None);
    let warning = warning_of(&sec, "CYP2D6");
    assert!(
        warning.ends_with(
            "Not for paroxetine itself: CPIC's SSRI guideline allows for paroxetine's own CYP2D6 inhibition, but not for the other inhibitors; read its guidance with your clinician, taking bupropion (also on the list, also a CYP2D6 inhibitor) into account."
        ),
        "{warning}"
    );
    assert!(
        !warning.contains("with the genotype phenotype"),
        "{warning}"
    );
    let listed = drug_list(&sec, "CYP2D6").unwrap_or_else(|| panic!("no drug list: {sec}"));
    assert!(
        listed.contains("codeine") && !listed.contains("paroxetine"),
        "{listed}"
    );
}

#[test]
fn an_inhibitor_without_its_own_recommendation_is_not_sent_to_the_genotype_phenotype() {
    // Fluoxetine, a strong CYP2D6 inhibitor PharmCAT relates to CYP2D6:
    // CPIC's SSRI guideline gives no CYP2D6-based dosing recommendation for
    // it, so neither phenotype sets its dose.
    let (sec, _) = self_listed(
        "phenofluox",
        "fluoxetine\ncodeine\n",
        Some(&["codeine", "fluoxetine"]),
    );
    let warning = warning_of(&sec, "CYP2D6");
    assert!(
        warning.ends_with(
            "Not for fluoxetine itself: CPIC's SSRI guideline gives no CYP2D6-based dosing recommendation for fluoxetine, so neither phenotype sets its dose."
        ),
        "{warning}"
    );
    let listed = drug_list(&sec, "CYP2D6").unwrap_or_else(|| panic!("no drug list: {sec}"));
    assert!(
        listed.contains("codeine") && !listed.contains("fluoxetine"),
        "{listed}"
    );
    // Voriconazole inhibits CYP2C19 and is a CYP2C19 drug. Nothing here
    // says whether its guidance allows for that, so the warning claims
    // nothing either way.
    let (sec, _) = self_listed("phenovori", "voriconazole\n", None);
    let warning = warning_of(&sec, "CYP2C19");
    assert!(
        warning.ends_with(
            "Not for voriconazole itself: whether its CYP2C19 guidance already allows for its own CYP2C19 inhibition is not stated here; read it with your clinician."
        ),
        "{warning}"
    );
    assert!(
        drug_list(&sec, "CYP2C19").is_none_or(|l| !l.contains("voriconazole")),
        "{sec}"
    );
}

// --- PharmCAT undocumented-variation holds ------------------------------------------

#[test]
fn pharmcat_undocumented_variation_holds_gene_and_joint_guidance_but_keeps_independent_dpwg() {
    let work = Scratch::new("undoc-joint-dpwg");
    // Complete 0-unread object-shaped TPMT *1/*3A + NUDT15 *1/*3:
    // - TPMT has hasUndocumentedVariations=true (and treatUndocumentedVariationsAsReference=true)
    // - azathioprine [CPIC] is combined (TPMT + NUDT15) -> held on BOTH TPMT and NUDT15
    // - mercaptopurine [DPWG] depends ONLY on NUDT15 -> preserved on NUDT15
    // - TPMT-only static drugs are NOT printed when held-only
    let make_doc = |tpmt_undoc: bool| {
        loads(&format!(
            r#"{{
              "pharmcatVersion": "3.4.0",
              "genes": {{
                "CPIC": {{
                  "TPMT": {{
                    "geneSymbol": "TPMT",
                    "callSource": "MATCHER",
                    "hasUndocumentedVariations": {tpmt_undoc},
                    "treatUndocumentedVariationsAsReference": {tpmt_undoc},
                    "sourceDiplotypes": [{{
                      "label": "*1/*3A",
                      "phenotypes": ["Intermediate Metabolizer"]
                    }}],
                    "variants": [
                      {{"chromosome":"chr6","position":18130687,"dbSnpId":"rs1142345","call":"T|C","alleles":["*3A"]}},
                      {{"chromosome":"chr6","position":18130694,"dbSnpId":"rs1800460","call":"C|T","alleles":["*3A"]}},
                      {{"chromosome":"chr6","position":18139214,"dbSnpId":"rs1800462","call":"C|G","alleles":["*2"],"hasUndocumentedVariations":{tpmt_undoc}}}
                    ],
                    "relatedDrugs": [{{"name":"azathioprine"}},{{"name":"thioguanine"}}]
                  }},
                  "NUDT15": {{
                    "geneSymbol": "NUDT15",
                    "callSource": "MATCHER",
                    "hasUndocumentedVariations": false,
                    "sourceDiplotypes": [{{
                      "label": "*1/*3",
                      "phenotypes": ["Intermediate Metabolizer"]
                    }}],
                    "variants": [
                      {{"chromosome":"chr13","position":48045719,"dbSnpId":"rs116855232","call":"C|T","alleles":["*3"]}}
                    ],
                    "relatedDrugs": [{{"name":"azathioprine"}},{{"name":"mercaptopurine"}}]
                  }}
                }}
              }},
              "drugs": {{
                "CPIC Guideline Annotation": {{
                  "azathioprine": {{
                    "messages": [
                      {{
                        "ruleName": "shared-aza-note",
                        "message": "Synthetic shared azathioprine TPMT *1/*3A note."
                      }},
                      {{
                        "ruleName": "clean-nudt-aza-note",
                        "message": "Synthetic clean NUDT15-scoped azathioprine note.",
                        "matches": {{"gene": "NUDT15"}}
                      }}
                    ],
                    "guidelines": [{{
                      "annotations": [{{
                        "drugRecommendation": "Synthetic combined TPMT+NUDT15 azathioprine advice.",
                        "classification": "Strong",
                        "implications": {{
                          "TPMT": "Intermediate Metabolizer",
                          "NUDT15": "Intermediate Metabolizer"
                        }},
                        "genotypes": [{{
                          "diplotypes": [
                            {{"gene":"TPMT","label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}},
                            {{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}
                          ]
                        }}]
                      }}]
                    }}]
                  }},
                  "thioguanine": {{
                    "messages": [
                      {{
                        "ruleName": "shared-tg-note",
                        "message": "Synthetic shared thioguanine TPMT *1/*3A note."
                      }},
                      {{
                        "ruleName": "clean-nudt-tg-note",
                        "message": "Synthetic clean NUDT15-scoped thioguanine note.",
                        "matches": {{"gene": "NUDT15"}}
                      }}
                    ],
                    "guidelines": [{{
                      "annotations": [
                        {{
                          "drugRecommendation": "Synthetic separate TPMT thioguanine advice.",
                          "classification": "Strong",
                          "implications": {{"TPMT": "Intermediate Metabolizer"}},
                          "genotypes": [{{
                            "diplotypes": [
                              {{"gene":"TPMT","label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}}
                            ]
                          }}]
                        }},
                        {{
                          "drugRecommendation": "Synthetic separate NUDT15 thioguanine advice.",
                          "classification": "Strong",
                          "implications": {{"NUDT15": "Intermediate Metabolizer"}},
                          "genotypes": [{{
                            "diplotypes": [
                              {{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}
                            ]
                          }}]
                        }}
                      ]
                    }}]
                  }}
                }},
                "DPWG Guideline Annotation": {{
                  "azathioprine": {{
                    "messages": [{{
                      "ruleName": "dpwg-aza-note",
                      "message": "Synthetic clean DPWG azathioprine note."
                    }}],
                    "guidelines": [{{
                      "annotations": [{{
                        "drugRecommendation": "Synthetic independent DPWG NUDT15 azathioprine advice.",
                        "classification": "Moderate",
                        "implications": {{
                          "NUDT15": "Intermediate Metabolizer"
                        }},
                        "genotypes": [{{
                          "diplotypes": [
                            {{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}
                          ]
                        }}]
                      }}]
                    }}]
                  }},
                  "mercaptopurine": {{
                    "guidelines": [{{
                      "annotations": [{{
                        "drugRecommendation": "Synthetic independent DPWG NUDT15 mercaptopurine advice.",
                        "classification": "Moderate",
                        "implications": {{
                          "NUDT15": "Intermediate Metabolizer"
                        }},
                        "genotypes": [{{
                          "diplotypes": [
                            {{"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}}
                          ]
                        }}]
                      }}]
                    }}]
                  }}
                }}
              }}
            }}"#
        ))
        .unwrap()
    };

    // Baseline control (no undocumented variation): combined CPIC, separate CPIC,
    // shared drug-level notes, and clean gene-scoped notes all emit.
    let base = plain(&work, "BASE", &make_doc(false));
    assert_eq!(base.rc, 0);
    assert_eq!(cell(&base.rows, "TPMT", 1), "*1/*3A");
    assert_eq!(cell(&base.rows, "TPMT", 3), "non-normal");
    assert!(
        base.rec
            .contains("Synthetic combined TPMT+NUDT15 azathioprine advice."),
        "{}",
        base.rec
    );
    assert!(
        base.rec
            .contains("Synthetic shared azathioprine TPMT *1/*3A note."),
        "{}",
        base.rec
    );
    assert!(
        base.rec
            .contains("Synthetic shared thioguanine TPMT *1/*3A note."),
        "{}",
        base.rec
    );
    assert!(
        base.rec
            .contains("Synthetic clean NUDT15-scoped thioguanine note."),
        "{}",
        base.rec
    );
    assert!(
        base.rec.contains("also named by DPWG: mercaptopurine"),
        "{}",
        base.rec
    );

    // Undocumented variation on TPMT:
    // - combined CPIC azathioprine is withheld on BOTH genes; shared azathioprine note is suppressed
    // - separate NUDT15 CPIC thioguanine survives with its clean NUDT15-scoped note,
    //   while the unscoped shared thioguanine drug note is suppressed across annotations
    // - independent DPWG azathioprine on the SAME drug survives under NUDT15 alongside mercaptopurine
    let held = plain(&work, "HELD", &make_doc(true));
    assert_eq!(held.rc, 0);
    assert_eq!(cell(&held.rows, "TPMT", 1), "Unknown/Unknown");
    assert_eq!(
        cell(&held.rows, "TPMT", 2),
        "Indeterminate (PharmCAT undocumented variation: rs1800462)"
    );
    assert_eq!(cell(&held.rows, "TPMT", 3), "not called");
    assert_eq!(cell(&held.rows, "NUDT15", 1), "*1/*3");
    assert_eq!(cell(&held.rows, "NUDT15", 3), "non-normal");
    assert!(
        !held
            .rec
            .contains("Synthetic combined TPMT+NUDT15 azathioprine advice."),
        "{}",
        held.rec
    );
    assert!(
        !held
            .rec
            .contains("Synthetic shared azathioprine TPMT *1/*3A note."),
        "{}",
        held.rec
    );
    assert!(
        !held
            .rec
            .contains("Synthetic shared thioguanine TPMT *1/*3A note."),
        "{}",
        held.rec
    );
    assert!(
        held.rec
            .contains("Synthetic separate NUDT15 thioguanine advice."),
        "{}",
        held.rec
    );
    assert!(
        held.rec
            .contains("Synthetic clean NUDT15-scoped thioguanine note."),
        "{}",
        held.rec
    );
    assert!(!held.rec.contains("PharmCAT HTML report"), "{}", held.rec);
    assert!(
        held.rec
            .contains("also named by DPWG: azathioprine, mercaptopurine"),
        "{}",
        held.rec
    );
    assert!(
        held.rec.contains("Synthetic clean DPWG azathioprine note."),
        "{}",
        held.rec
    );
    assert!(
        held.rec
            .contains("NOTE: TPMT: PharmCAT result withheld due to undocumented variation"),
        "{}",
        held.rec
    );
    // Proof file written with TPMT listed as undocumented and cyp2c19_review=false.
    let proof = fs::read_to_string(work.0.join("HELD/HELD_cpic.proof")).unwrap();
    assert!(proof.contains("version\tundocumented-v1\n"), "{proof}");
    assert!(proof.contains("cyp2c19_review\tfalse\n"), "{proof}");
    assert!(proof.contains("recommendations\t"), "{proof}");
}

#[test]
fn pharmcat_undocumented_blocks_single_position_fallback_and_caps_site_list_at_three() {
    let work = Scratch::new("undoc-fallback-cap");
    // 1) CYP4F2 no-call with undocumented variation -> NO single-position fallback (control T/A passes).
    let make_cyp4f2 = |undoc: bool| {
        loads(&format!(
            r#"{{
              "pharmcatVersion": "3.4.0",
              "genes": {{
                "CYP4F2": {{
                  "geneSymbol": "CYP4F2",
                  "callSource": "MATCHER",
                  "hasUndocumentedVariations": {undoc},
                  "sourceDiplotypes": [{{"label": "Unknown/Unknown", "phenotypes": ["No Result"]}}],
                  "variants": [
                    {{"chromosome":"chr19","position":15879621,"dbSnpId":"rs2108622","call":"C/T","hasUndocumentedVariations":{undoc}}}
                  ]
                }},
                "VKORC1": {{
                  "geneSymbol": "VKORC1",
                  "callSource": "MATCHER",
                  "hasUndocumentedVariations": {undoc},
                  "sourceDiplotypes": [{{"label": "Unknown/Unknown", "phenotypes": ["No Result"]}}],
                  "variants": [
                    {{"chromosome":"chr16","position":31096368,"dbSnpId":"rs9923231","call":"C/T","hasUndocumentedVariations":{undoc}}}
                  ]
                }},
                "CYP2C19": {{
                  "geneSymbol": "CYP2C19",
                  "callSource": "MATCHER",
                  "hasUndocumentedVariations": false,
                  "sourceDiplotypes": [{{"label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}}]
                }}
              }}
            }}"#
        ))
        .unwrap()
    };
    let clean = plain(&work, "FB_CLEAN", &make_cyp4f2(false));
    assert_eq!(clean.rc, 0);
    assert!(
        clean.rec.contains("single-position fallback"),
        "{}",
        clean.rec
    );
    let blocked = plain(&work, "FB_BLOCK", &make_cyp4f2(true));
    assert_eq!(blocked.rc, 0);
    assert!(
        !blocked.rec.contains("single-position fallback"),
        "{}",
        blocked.rec
    );
    assert!(!blocked.rec.contains("Warfarin (CPIC)"), "{}", blocked.rec);
    assert_eq!(cell(&blocked.rows, "CYP4F2", 3), "not called");
    assert_eq!(cell(&blocked.rows, "VKORC1", 3), "not called");

    // 2) 4 undocumented sites cap at UNREAD_SHOWN = 3 ("rs1, rs2, rs3, and 1 more").
    let four = loads(
        r#"{
          "pharmcatVersion": "3.4.0",
          "genes": {
            "SLCO1B1": {
              "geneSymbol": "SLCO1B1",
              "callSource": "MATCHER",
              "hasUndocumentedVariations": true,
              "sourceDiplotypes": [{"label":"*1/*1","phenotypes":["Normal Function"]}],
              "variants": [
                {"chromosome":"chr12","position":10,"dbSnpId":"rs4","call":"A/G","hasUndocumentedVariations":true},
                {"chromosome":"chr12","position":20,"dbSnpId":"rs1","call":"A/G","hasUndocumentedVariations":true},
                {"chromosome":"chr12","position":30,"dbSnpId":"rs3","call":"A/G","hasUndocumentedVariations":true},
                {"chromosome":"chr12","position":40,"dbSnpId":"rs2","call":"A/G","hasUndocumentedVariations":true}
              ]
            }
          }
        }"#,
    )
    .unwrap();
    let r = plain(&work, "FOUR", &four);
    assert_eq!(r.rc, 0);
    assert_eq!(
        cell(&r.rows, "SLCO1B1", 2),
        "Indeterminate (PharmCAT undocumented variation: rs1, rs2, rs3 and 1 more)"
    );
}

#[test]
fn pharmcat_undocumented_handles_all_four_layouts_and_sole_flag_only_gene() {
    let work = Scratch::new("undoc-layouts");
    let cases = [
        (
            "NESTED",
            r#"{"pharmcatVersion":"3.4.0","genes":{"CPIC":{"TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}}"#,
        ),
        (
            "FLAT",
            r#"{"pharmcatVersion":"3.4.0","genes":{"TPMT":{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#,
        ),
        (
            "LIST",
            r#"{"pharmcatVersion":"3.4.0","geneResults":[{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}]}"#,
        ),
        (
            "ARR_SRC",
            r#"{"pharmcatVersion":"3.4.0","genes":{"CPIC":[{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}]}}"#,
        ),
        (
            "SOLE_FLAG",
            r#"{"pharmcatVersion":"3.4.0","genes":{"TPMT":{"geneSymbol":"TPMT","hasUndocumentedVariations":true}}}"#,
        ),
    ];
    for (name, json) in cases {
        let r = plain(&work, name, &loads(json).unwrap());
        assert_eq!(r.rc, 0, "{name}");
        assert_eq!(cell(&r.rows, "TPMT", 1), "Unknown/Unknown", "{name}");
        assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{name}");
        assert!(
            cell(&r.rows, "TPMT", 2).starts_with("Indeterminate (PharmCAT undocumented variation"),
            "{name}: {}",
            cell(&r.rows, "TPMT", 2)
        );
    }

    // Parse-failure output uses neutral wording (no "PharmCAT HTML report") and removes stale proof.
    let fail_dir = work.0.join("PARSE_FAIL");
    fs::create_dir_all(&fail_dir).unwrap();
    let stale_proof = fail_dir.join("PARSE_FAIL_cpic.proof");
    fs::write(&stale_proof, "stale proof\n").unwrap();
    let bad = loads(r#"{"pharmcatVersion":"3.4.0","genes":{}}"#).unwrap();
    let rf = plain(&work, "PARSE_FAIL", &bad);
    assert_eq!(rf.rc, 1);
    assert!(!rf.rec.contains("PharmCAT HTML report"), "{}", rf.rec);
    assert!(
        !stale_proof.exists(),
        "stale proof must be removed on failure"
    );
}

#[test]
fn pharmcat_undocumented_cyp2c19_review_and_single_note_across_pypgx_modes() {
    let work = Scratch::new("undoc-cyp2c19-pypgx");
    // CYP2C19 core-marker review + undocumented variation:
    // - must emit CYP2C19_REVIEW + 3-sentence CYP2C19_REVIEW_WARNING + cyp2c19_review=true in proof
    // - must NEVER mark comparison as Yes/Matched for normal OR non-normal PyPGx
    // - must preserve all 7 comparison columns
    // - must emit at most ONE NOTE per held gene across all PyPGx modes
    let doc = loads(
        r#"{
          "pharmcatVersion": "3.4.0",
          "genes": {
            "CYP2C19": {
              "geneSymbol": "CYP2C19",
              "callSource": "MATCHER",
              "hasUndocumentedVariations": true,
              "sourceDiplotypes": [{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}],
              "variants": [
                {"chromosome":"chr10","position":94781859,"dbSnpId":"rs4244285","call":"G/A","hasUndocumentedVariations":true}
              ]
            },
            "TPMT": {
              "geneSymbol": "TPMT",
              "callSource": "MATCHER",
              "hasUndocumentedVariations": true,
              "sourceDiplotypes": [{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]
            }
          }
        }"#,
    )
    .unwrap();

    for (case, pypgx_rows) in [
        ("C19_NONE", None),
        (
            "C19_NORM",
            Some(vec![
                ("CYP2C19", "*1/*1", "Normal Metabolizer"),
                ("TPMT", "*1/*1", "Normal Metabolizer"),
            ]),
        ),
        (
            "C19_NONNORM",
            Some(vec![
                ("CYP2C19", "*1/*2", "Intermediate Metabolizer"),
                (
                    "TPMT",
                    "Indeterminate",
                    "Indeterminate (thiopurine diplotype evidence)",
                ),
            ]),
        ),
    ] {
        let r = run_report(
            &work,
            case,
            &doc,
            &Opts {
                pypgx: pypgx_rows,
                ..Opts::default()
            },
        );
        assert_eq!(r.rc, 0, "{case}");
        assert_eq!(cell(&r.rows, "CYP2C19", 1), "Unknown/Unknown", "{case}");
        assert_eq!(
            cell(&r.rows, "CYP2C19", 2),
            og_pgx::report::CYP2C19_REVIEW,
            "{case}"
        );
        assert_eq!(cell(&r.rows, "CYP2C19", 3), "not called", "{case}");
        assert!(
            r.rec.contains(og_pgx::report::CYP2C19_REVIEW_WARNING),
            "{case}: {}",
            r.rec
        );
        let tpmt_notes = r
            .rec
            .lines()
            .filter(|l| l.trim_start().starts_with("NOTE:") && l.contains("TPMT"))
            .count();
        assert_eq!(tpmt_notes, 1, "{case}: duplicate TPMT NOTE in {}", r.rec);
        let proof = fs::read_to_string(work.0.join(format!("{case}/{case}_cpic.proof"))).unwrap();
        assert!(proof.contains("cyp2c19_review\ttrue\n"), "{case}: {proof}");
        if case == "C19_NONE" {
            assert!(r.comp.is_empty(), "{case}: expected no comparison rows");
        } else {
            let c19_rows: Vec<&Vec<String>> = r
                .comp
                .iter()
                .filter(|row| row.first().map(String::as_str) == Some("CYP2C19"))
                .collect();
            assert_eq!(
                c19_rows.len(),
                1,
                "{case}: expected 1 CYP2C19 row: {:?}",
                r.comp
            );
            let row = c19_rows[0];
            assert_eq!(row.len(), 7, "{case}: expected 7 columns, got {row:?}");
            assert_eq!(row[0], "CYP2C19", "{case}: {row:?}");
            assert_eq!(row[1], "Unknown/Unknown", "{case}: {row:?}");
            assert_eq!(row[3], "unresolved", "{case}: Match col: {row:?}");
            assert_eq!(row[4], "unresolved", "{case}: Called_by col: {row:?}");
            assert_eq!(row[5], og_pgx::report::CYP2C19_REVIEW, "{case}: {row:?}");
            if case == "C19_NORM" {
                assert_eq!(
                    row[2], "Indeterminate",
                    "{case}: normal pypgx must be suppressed: {row:?}"
                );
                assert_eq!(row[6], og_pgx::report::CYP2C19_REVIEW, "{case}: {row:?}");
            } else {
                assert_eq!(
                    row[2], "*1/*2",
                    "{case}: non-normal pypgx retained: {row:?}"
                );
                assert_eq!(row[6], "Intermediate Metabolizer", "{case}: {row:?}");
            }
        }
    }
}

/// Malformed structured undocumented-variation fields (`hasUndocumentedVariations: null`
/// or `"true"`, non-array `variants`) must never disable holding or pass strict validation,
/// even beside clean sibling genes, while genuine `false`, absent fields, and valid `OUTSIDE`
/// semantics remain distinct.
#[test]
fn step27_holds_and_rejects_malformed_undocumented_evidence_fields() {
    let work = Scratch::new("undoc-malformed-fields");
    for (tag, tpmt_extra) in [
        (
            "null-flag-with-msg",
            r#""hasUndocumentedVariations":null,"messages":[{"message":"Undocumented variation replaced with reference"}]"#,
        ),
        ("string-true-flag", r#""hasUndocumentedVariations":"true""#),
        (
            "non-array-variants",
            r#""hasUndocumentedVariations":false,"variants":{"bad":1}"#,
        ),
        (
            "bad-treat-as-ref",
            r#""treatUndocumentedVariationsAsReference":"yes""#,
        ),
    ] {
        let doc_str = format!(
            r#"{{
              "genes": {{
                "CPIC": {{
                  "TPMT": {{
                    "geneSymbol": "TPMT",
                    "callSource": "MATCHER",
                    {tpmt_extra},
                    "sourceDiplotypes": [{{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}}]
                  }},
                  "SLCO1B1": {{
                    "geneSymbol": "SLCO1B1",
                    "callSource": "MATCHER",
                    "hasUndocumentedVariations": false,
                    "sourceDiplotypes": [{{"label":"*1/*1","phenotypes":["Normal Function"]}}]
                  }}
                }}
              }}
            }}"#
        );
        let doc: Value = pycompat::json::loads(&doc_str).unwrap();
        assert!(
            og_pgx::report::validate_pharmcat_report(&doc).is_err(),
            "{tag}: strict validator must reject malformed evidence beside clean sibling"
        );
        let r = plain(&work, tag, &doc);
        assert_eq!(r.rc, 0, "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 1), "Unknown/Unknown", "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{tag}");
        assert!(
            cell(&r.rows, "TPMT", 2).starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX),
            "{tag}: {}",
            cell(&r.rows, "TPMT", 2)
        );
        assert_eq!(cell(&r.rows, "SLCO1B1", 1), "*1/*1", "{tag}");
    }

    // Valid OUTSIDE gene with gene-level false + variant-level true stays clean and valid.
    let valid_outside: Value = pycompat::json::loads(
        r#"{
          "genes": {
            "CPIC": {
              "CYP2D6": {
                "geneSymbol": "CYP2D6",
                "callSource": "OUTSIDE",
                "hasUndocumentedVariations": false,
                "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}],
                "variants": [{"chromosome":"chr22","position":42128945,"dbSnpId":"rs3892097","hasUndocumentedVariations":true}]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let v = og_pgx::report::validate_pharmcat_report(&valid_outside).unwrap();
    assert!(v.undocumented_genes.is_empty(), "{v:?}");
}

/// A held `OUTSIDE` gene (step 36 passed CYP2D6 *1/*4, PharmCAT OUTSIDE entry has
/// `hasUndocumentedVariations: true`) keeps outside provenance so step 27 emits the
/// neutral hold note and NEVER warns that the outside call is missing from the report.
#[test]
fn step27_held_outside_gene_keeps_provenance_without_missing_call_warning() {
    let work = Scratch::new("undoc-held-outside");
    let doc: Value = pycompat::json::loads(
        r#"{
          "genes": {
            "CPIC": {
              "CYP2D6": {
                "geneSymbol": "CYP2D6",
                "callSource": "OUTSIDE",
                "hasUndocumentedVariations": true,
                "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let r = run_report(
        &work,
        "OUTSIDE_HELD",
        &doc,
        &Opts {
            consensus: Some(vec![("CYP2D6", "*1/*4", "yes")]),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0);
    assert_eq!(cell(&r.rows, "CYP2D6", 1), "Unknown/Unknown");
    assert_eq!(cell(&r.rows, "CYP2D6", 3), "not called");
    assert!(
        r.rec
            .contains("NOTE: CYP2D6: PharmCAT result withheld due to undocumented variation"),
        "{}",
        r.rec
    );
    assert!(
        !r.rec.contains("has no outside call for CYP2D6"),
        "held outside gene must not trigger missing-call warning: {}",
        r.rec
    );
    assert!(
        !r.rec.contains("missing from this PharmCAT report"),
        "held outside gene must not appear as missing in Uncallable Genes: {}",
        r.rec
    );
    assert!(
        r.rec.contains("withheld due to undocumented variation"),
        "{}",
        r.rec
    );

    // Flag-only OUTSIDE entry (lacking sourceDiplotypes) must also preserve
    // outside provenance: 1 neutral hold note, zero missing-call warning.
    let flag_only: Value = pycompat::json::loads(
        r#"{
          "genes": {
            "CPIC": {
              "CYP2D6": {
                "geneSymbol": "CYP2D6",
                "callSource": "OUTSIDE",
                "hasUndocumentedVariations": true
              }
            }
          }
        }"#,
    )
    .unwrap();
    let rf = run_report(
        &work,
        "OUTSIDE_FLAG_ONLY",
        &flag_only,
        &Opts {
            consensus: Some(vec![("CYP2D6", "*1/*4", "yes")]),
            ..Opts::default()
        },
    );
    assert_eq!(rf.rc, 0);
    assert_eq!(cell(&rf.rows, "CYP2D6", 1), "Unknown/Unknown");
    assert_eq!(cell(&rf.rows, "CYP2D6", 3), "not called");
    let hold_notes = rf
        .rec
        .lines()
        .filter(|l| l.trim_start().starts_with("NOTE:") && l.contains("CYP2D6"))
        .count();
    assert_eq!(hold_notes, 1, "{}", rf.rec);
    assert!(
        !rf.rec.contains("has no outside call for CYP2D6"),
        "flag-only held outside gene must not trigger missing-call warning: {}",
        rf.rec
    );
    assert!(
        !rf.rec.contains("missing from this PharmCAT report"),
        "flag-only held outside gene must not appear missing in Uncallable Genes: {}",
        rf.rec
    );

    // Duplicate unanimous OUTSIDE entries (one flag-only, one called *1/*4)
    // reconcile through `GeneCall::conflicting` before the hold applies; both
    // orders must preserve OUTSIDE provenance (1 hold note, no missing-call warning).
    let dup_a = r#"{
      "genes": {
        "CPIC": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "OUTSIDE",
            "hasUndocumentedVariations": true
          }
        },
        "DPWG": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "OUTSIDE",
            "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]
          }
        }
      }
    }"#;
    let dup_b = r#"{
      "genes": {
        "CPIC": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "OUTSIDE",
            "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]
          }
        },
        "DPWG": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "OUTSIDE",
            "hasUndocumentedVariations": true
          }
        }
      }
    }"#;
    for (tag, raw) in [
        ("DUP_OUTSIDE_FLAG_FIRST", dup_a),
        ("DUP_OUTSIDE_CALL_FIRST", dup_b),
    ] {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        let rd = run_report(
            &work,
            tag,
            &doc,
            &Opts {
                consensus: Some(vec![("CYP2D6", "*1/*4", "yes")]),
                ..Opts::default()
            },
        );
        assert_eq!(rd.rc, 0, "{tag}");
        assert_eq!(cell(&rd.rows, "CYP2D6", 1), "Unknown/Unknown", "{tag}");
        assert_eq!(cell(&rd.rows, "CYP2D6", 3), "not called", "{tag}");
        let notes = rd
            .rec
            .lines()
            .filter(|l| l.trim_start().starts_with("NOTE:") && l.contains("CYP2D6"))
            .count();
        assert_eq!(notes, 1, "{tag}: {}", rd.rec);
        assert!(
            !rd.rec.contains("has no outside call for CYP2D6"),
            "{tag}: unanimous OUTSIDE duplicate must not claim outside call missing: {}",
            rd.rec
        );
        assert!(
            !rd.rec.contains("missing from this PharmCAT report"),
            "{tag}: unanimous OUTSIDE duplicate must not appear missing: {}",
            rd.rec
        );
    }

    // Mixed-source controls in BOTH assignments (OUTSIDE+MATCHER and MATCHER+OUTSIDE):
    // keep the hold and non-unanimous source state, warn that the outside call could
    // not be confirmed due to conflicting call-source entries, and NEVER falsely claim
    // PharmCAT ran without the outside call or that it is missing.
    let mixed_outside_first = r#"{
      "genes": {
        "CPIC": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "OUTSIDE",
            "hasUndocumentedVariations": true
          }
        },
        "DPWG": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "MATCHER",
            "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]
          }
        }
      }
    }"#;
    let mixed_matcher_first = r#"{
      "genes": {
        "CPIC": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "MATCHER",
            "hasUndocumentedVariations": true
          }
        },
        "DPWG": {
          "CYP2D6": {
            "geneSymbol": "CYP2D6",
            "callSource": "OUTSIDE",
            "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]
          }
        }
      }
    }"#;
    for (tag, raw) in [
        ("DUP_MIXED_OUTSIDE_FIRST", mixed_outside_first),
        ("DUP_MIXED_MATCHER_FIRST", mixed_matcher_first),
    ] {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        let rm = run_report(
            &work,
            tag,
            &doc,
            &Opts {
                consensus: Some(vec![("CYP2D6", "*1/*4", "yes")]),
                ..Opts::default()
            },
        );
        assert_eq!(rm.rc, 0, "{tag}");
        assert_eq!(cell(&rm.rows, "CYP2D6", 1), "Unknown/Unknown", "{tag}");
        assert_eq!(cell(&rm.rows, "CYP2D6", 3), "not called", "{tag}");
        assert!(
            cell(&rm.rows, "CYP2D6", 2).starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX),
            "{tag}: {}",
            cell(&rm.rows, "CYP2D6", 2)
        );
        let passed_lines: Vec<&str> = rm
            .rec
            .lines()
            .filter(|l| l.contains("CYP2D6") && l.contains("passed to PharmCAT"))
            .collect();
        assert_eq!(
            passed_lines.len(),
            1,
            "{tag}: expected one passed-to-PharmCAT status line: {}",
            rm.rec
        );
        assert!(
            passed_lines[0].contains("conflicting call-source entries")
                && passed_lines[0].contains("outside call could not be confirmed"),
            "{tag}: status line must report conflicting call-source entries: {}",
            passed_lines[0]
        );
        let conflict_warnings: Vec<&str> = rm
            .rec
            .lines()
            .map(str::trim_start)
            .filter(|l| {
                l.starts_with("WARNING:")
                    && l.contains("CYP2D6")
                    && l.contains("conflicting call-source entries")
                    && l.contains("outside call could not be confirmed")
            })
            .collect();
        assert_eq!(
            conflict_warnings.len(),
            1,
            "{tag}: expected exactly one CYP2D6 conflict WARNING line: {}",
            rm.rec
        );
        assert!(
            !rm.rec.contains("has no outside call for CYP2D6")
                && !rm.rec.contains("ran without it")
                && !rm.rec.contains("missing from this PharmCAT report")
                && !rm.rec.contains("does not list it as an outside call"),
            "{tag}: mixed-source hold must not falsely claim PharmCAT ran without or missed the outside call: {}",
            rm.rec
        );
    }

    // Pure MATCHER-only control (zero OUTSIDE entries): still warns that PharmCAT has no outside call.
    let matcher_only: Value = pycompat::json::loads(
        r#"{
          "genes": {
            "CPIC": {
              "CYP2D6": {
                "geneSymbol": "CYP2D6",
                "callSource": "MATCHER",
                "hasUndocumentedVariations": true
              }
            }
          }
        }"#,
    )
    .unwrap();
    let rmo = run_report(
        &work,
        "PURE_MATCHER_NO_OUTSIDE",
        &matcher_only,
        &Opts {
            consensus: Some(vec![("CYP2D6", "*1/*4", "yes")]),
            ..Opts::default()
        },
    );
    assert_eq!(rmo.rc, 0);
    assert_eq!(cell(&rmo.rows, "CYP2D6", 3), "not called");
    assert!(
        rmo.rec.contains("has no outside call for CYP2D6"),
        "matcher-only control must keep missing-outside warning: {}",
        rmo.rec
    );
}

/// Withdrawing a TPMT annotation via an unconfirmed OUTSIDE implication-only
/// dependency (`implications: ["CYP2D6: Synthetic dependency"]`) must NOT let
/// the shared unscoped drug note escape through a separate clean NUDT15
/// annotation on the same drug, while NUDT15's independent advice and clean
/// gene-scoped note survive.
#[test]
fn step27_withdrawn_implication_annotation_still_blocks_shared_drug_note() {
    let work = Scratch::new("undoc-withdraw-implication-note");
    let doc: Value = pycompat::json::loads(
        r#"{
          "pharmcatVersion": "3.4.0",
          "genes": {
            "CPIC": {
              "TPMT": {
                "geneSymbol": "TPMT",
                "callSource": "MATCHER",
                "hasUndocumentedVariations": true,
                "sourceDiplotypes": [{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]
              },
              "NUDT15": {
                "geneSymbol": "NUDT15",
                "callSource": "MATCHER",
                "hasUndocumentedVariations": false,
                "sourceDiplotypes": [{"label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}]
              },
              "CYP2D6": {
                "geneSymbol": "CYP2D6",
                "callSource": "OUTSIDE",
                "hasUndocumentedVariations": false,
                "sourceDiplotypes": [{"label":"*1/*4","phenotypes":["Intermediate Metabolizer"]}]
              }
            }
          },
          "drugs": {
            "CPIC Guideline Annotation": {
              "thioguanine": {
                "messages": [
                  {
                    "ruleName": "shared-tg-note",
                    "message": "Synthetic shared thioguanine TPMT *1/*3A note."
                  },
                  {
                    "ruleName": "clean-nudt-tg-note",
                    "message": "Synthetic clean NUDT15-scoped thioguanine note.",
                    "matches": {"gene": "NUDT15"}
                  }
                ],
                "guidelines": [{
                  "annotations": [
                    {
                      "drugRecommendation": "Synthetic TPMT thioguanine advice with CYP2D6 implication.",
                      "classification": "Strong",
                      "implications": ["CYP2D6: Synthetic dependency"],
                      "genotypes": [{
                        "diplotypes": [
                          {"gene":"TPMT","label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}
                        ]
                      }]
                    },
                    {
                      "drugRecommendation": "Synthetic separate NUDT15 thioguanine advice.",
                      "classification": "Strong",
                      "implications": {"NUDT15": "Intermediate Metabolizer"},
                      "genotypes": [{
                        "diplotypes": [
                          {"gene":"NUDT15","label":"*1/*3","phenotypes":["Intermediate Metabolizer"]}
                        ]
                      }]
                    }
                  ]
                }]
              }
            }
          }
        }"#,
    )
    .unwrap();
    // No consensus table -> OUTSIDE CYP2D6 is unconfirmed and withdrawn.
    let r = plain(&work, "WITHDRAWN", &doc);
    assert_eq!(r.rc, 0);
    assert_eq!(cell(&r.rows, "TPMT", 3), "not called");
    assert_eq!(cell(&r.rows, "NUDT15", 3), "non-normal");
    assert!(
        r.rec
            .contains("Synthetic separate NUDT15 thioguanine advice."),
        "{}",
        r.rec
    );
    assert!(
        r.rec
            .contains("Synthetic clean NUDT15-scoped thioguanine note."),
        "{}",
        r.rec
    );
    assert!(
        !r.rec
            .contains("Synthetic shared thioguanine TPMT *1/*3A note."),
        "shared drug note leaked after implication-only withdrawal: {}",
        r.rec
    );
}

/// Source containers with metadata (e.g. `genes.CPIC.messages: []`) beside
/// nested gene entries (`genes.CPIC.TPMT`) must never hide an undocumented
/// flag from either `parse_genes` or `validate_pharmcat_report`, in either
/// key or collection order.
#[test]
fn step27_ambiguous_source_metadata_container_cannot_hide_nested_undocumented_gene() {
    let work = Scratch::new("undoc-ambig-source-meta");
    let order_a = r#"{
      "genes": {
        "CPIC": {
          "messages": [],
          "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}
        }
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let order_b = r#"{
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": {
          "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true},
          "messages": []
        }
      }
    }"#;
    for (tag, raw) in [("GENES_FIRST", order_a), ("RESULTS_FIRST", order_b)] {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        assert!(
            og_pgx::report::validate_pharmcat_report(&doc).is_err(),
            "{tag}: ambiguous container with metadata must fail strict validation"
        );
        let r = plain(&work, tag, &doc);
        assert_eq!(r.rc, 0, "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 1), "Unknown/Unknown", "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{tag}");
        assert!(
            cell(&r.rows, "TPMT", 2).starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX),
            "{tag}: {}",
            cell(&r.rows, "TPMT", 2)
        );
    }

    // Source metadata beside null or scalar children (`"TPMT": null` / `"TPMT": "bad"`)
    // in either key/collection order must fail strict validation and prevent the clean
    // `geneResults` scalar call from standing.
    let null_a = r#"{
      "genes": {
        "CPIC": {
          "messages": [],
          "TPMT": null
        }
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let null_b = r#"{
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": {
          "TPMT": null,
          "messages": []
        }
      }
    }"#;
    let scalar_a = r#"{
      "genes": {
        "CPIC": {
          "messages": [],
          "TPMT": "bad"
        }
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let scalar_b = r#"{
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": {
          "TPMT": "bad",
          "messages": []
        }
      }
    }"#;
    for (tag, raw) in [
        ("NULL_GENES_FIRST", null_a),
        ("NULL_RESULTS_FIRST", null_b),
        ("SCALAR_GENES_FIRST", scalar_a),
        ("SCALAR_RESULTS_FIRST", scalar_b),
    ] {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        assert!(
            og_pgx::report::validate_pharmcat_report(&doc).is_err(),
            "{tag}: source metadata beside null/scalar child must fail strict validation"
        );
        let r = plain(&work, tag, &doc);
        assert_eq!(r.rc, 0, "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 1), "conflicting entries", "{tag}");
        assert_eq!(
            cell(&r.rows, "TPMT", 3),
            "not called",
            "{tag}: clean scalar TPMT must not stand beside null/scalar source child"
        );
    }
}

/// An outer gene object (`genes.TPMT`) carrying its own undocumented flag or
/// defining-variant flag alongside a nested object with `messages` (`metadata`)
/// must still be held in step 27 and fail strict collector validation.
#[test]
fn step27_outer_gene_with_nested_metadata_keeps_undocumented_hold() {
    let work = Scratch::new("undoc-outer-gene-nested-meta");
    let gene_flag = r#"{
      "genes": {
        "TPMT": {
          "geneSymbol": "TPMT",
          "callSource": "MATCHER",
          "hasUndocumentedVariations": true,
          "sourceDiplotypes": [{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}],
          "metadata": {"messages": []}
        }
      }
    }"#;
    let variant_flag = r#"{
      "genes": {
        "TPMT": {
          "geneSymbol": "TPMT",
          "callSource": "MATCHER",
          "hasUndocumentedVariations": false,
          "sourceDiplotypes": [{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}],
          "variants": [
            {"chromosome":"chr6","position":18139214,"dbSnpId":"rs1800462","call":"C|G","hasUndocumentedVariations":true}
          ],
          "metadata": {"messages": []}
        }
      }
    }"#;
    for (tag, raw, expect_site) in [
        ("OUTER_GENE_FLAG", gene_flag, None),
        ("OUTER_VARIANT_FLAG", variant_flag, Some("rs1800462")),
    ] {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        assert!(
            og_pgx::report::validate_pharmcat_report(&doc).is_err(),
            "{tag}: ambiguous outer gene with nested metadata must fail strict validation"
        );
        let r = plain(&work, tag, &doc);
        assert_eq!(r.rc, 0, "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 1), "Unknown/Unknown", "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{tag}");
        assert!(
            cell(&r.rows, "TPMT", 2).starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX),
            "{tag}: {}",
            cell(&r.rows, "TPMT", 2)
        );
        if let Some(site) = expect_site {
            assert!(
                cell(&r.rows, "TPMT", 2).contains(site),
                "{tag}: expected site {site} in {}",
                cell(&r.rows, "TPMT", 2)
            );
        }
    }
}

/// When PharmCAT only has a held gene and PyPGx has a readable call for it,
/// the comparison section must NOT print the false sentence denying that a
/// PyPGx call exists, while keeping the single gene hold note.
#[test]
fn step27_held_only_gene_with_pypgx_call_omits_no_pypgx_call_denial() {
    let work = Scratch::new("undoc-held-pypgx-text");
    let doc: Value = pycompat::json::loads(
        r#"{
          "genes": {
            "CPIC": {
              "TPMT": {
                "geneSymbol": "TPMT",
                "callSource": "MATCHER",
                "hasUndocumentedVariations": true,
                "sourceDiplotypes": [{"label":"*1/*3A","phenotypes":["Intermediate Metabolizer"]}]
              }
            }
          }
        }"#,
    )
    .unwrap();
    let r = run_report(
        &work,
        "HELD_PYPGX",
        &doc,
        &Opts {
            pypgx: Some(vec![("TPMT", "*1/*3A", "Intermediate Metabolizer")]),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0);
    let tpmt_notes = r
        .rec
        .lines()
        .filter(|l| l.trim_start().starts_with("NOTE:") && l.contains("TPMT"))
        .count();
    assert_eq!(tpmt_notes, 1, "{}", r.rec);
    assert_eq!(r.comp.len(), 1, "{:?}", r.comp);
    assert_eq!(r.comp[0][0], "TPMT", "{:?}", r.comp);
    assert_eq!(r.comp[0][3], "unresolved", "{:?}", r.comp);
    assert!(
        !r.rec
            .contains("No gene that PharmCAT could not call has a pypgx call"),
        "comparison section falsely denied existing pypgx call: {}",
        r.rec
    );
    assert!(
        r.rec.contains("No additional comparison warnings"),
        "{}",
        r.rec
    );
}

/// Known source keys that directly name a gene in `geneSymbol` or `gene`
/// (e.g. `genes.CPIC = {"geneSymbol":"TPMT","hasUndocumentedVariations":true}`),
/// unlisted source names (`"FDA Label"`, `"CustomSource"`) carrying metadata beside
/// `null`/scalar/array children, and unnamed wrappers inside source arrays or
/// top-level `genes` arrays must ALL fail strict validation and never allow a
/// clean `geneResults` scalar call to stand.
#[test]
fn step27_structural_malformed_genes_layouts_cannot_leak_clean_gene_results() {
    let work = Scratch::new("undoc-structural-layouts");

    // 1. Known source key directly naming a gene (`geneSymbol` and `gene`), both orders.
    for (field_name, field_tag) in [("geneSymbol", "SYM"), ("gene", "GENE")] {
        let a = format!(
            r#"{{
              "pharmcatVersion": "3.4.0",
              "genes": {{
                "CPIC": {{"{field_name}":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true}}
              }},
              "geneResults": [
                {{"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}}
              ]
            }}"#
        );
        let b = format!(
            r#"{{
              "pharmcatVersion": "3.4.0",
              "geneResults": [
                {{"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}}
              ],
              "genes": {{
                "CPIC": {{"{field_name}":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true}}
              }}
            }}"#
        );
        for (ord, raw) in [("GENES_FIRST", a), ("RESULTS_FIRST", b)] {
            let tag = format!("SRC_DIRECT_{field_tag}_{ord}");
            let doc: Value = pycompat::json::loads(&raw).unwrap();
            assert!(
                og_pgx::report::validate_pharmcat_report(&doc).is_err(),
                "{tag}: direct gene under known source key must fail strict validation"
            );
            let r = plain(&work, &tag, &doc);
            assert_eq!(r.rc, 0, "{tag}");
            assert_eq!(cell(&r.rows, "TPMT", 1), "Unknown/Unknown", "{tag}");
            assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{tag}");
            assert!(
                cell(&r.rows, "TPMT", 2).starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX),
                "{tag}: {}",
                cell(&r.rows, "TPMT", 2)
            );
        }
    }

    // 2. Unlisted source names (`FDA Label` with space and arbitrary `CustomSource`)
    //    holding metadata beside null, scalar, or array children, in both orders.
    for (src_name, src_tag) in [("FDA Label", "FDA_SPACE"), ("CustomSource", "CUSTOM")] {
        for (val_json, val_tag) in [("null", "NULL"), (r#""bad""#, "SCALAR"), ("[]", "ARRAY")] {
            let a = format!(
                r#"{{
                  "pharmcatVersion": "3.4.0",
                  "genes": {{
                    "{src_name}": {{"messages": [], "TPMT": {val_json}}}
                  }},
                  "geneResults": [
                    {{"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}}
                  ]
                }}"#
            );
            let b = format!(
                r#"{{
                  "pharmcatVersion": "3.4.0",
                  "geneResults": [
                    {{"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}}
                  ],
                  "genes": {{
                    "{src_name}": {{"TPMT": {val_json}, "messages": []}}
                  }}
                }}"#
            );
            for (ord, raw) in [("GENES_FIRST", a), ("RESULTS_FIRST", b)] {
                let tag = format!("UNLISTED_{src_tag}_{val_tag}_{ord}");
                let doc: Value = pycompat::json::loads(&raw).unwrap();
                assert!(
                    og_pgx::report::validate_pharmcat_report(&doc).is_err(),
                    "{tag}: unlisted source with metadata + {val_tag} child must fail strict validation"
                );
                let r = plain(&work, &tag, &doc);
                assert_eq!(r.rc, 0, "{tag}");
                assert_eq!(cell(&r.rows, "TPMT", 1), "conflicting entries", "{tag}");
                assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{tag}");
            }
        }
    }

    // 3. Unnamed wrappers inside source array (`genes.CPIC: [...]`) and top-level
    //    `genes: [...]` array must fail strict validation and hold flagged TPMT,
    //    while legitimate directly named list items still validate and parse cleanly.
    let src_arr_wrap_a = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": {
        "CPIC": [{"messages": [], "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}}]
      },
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let src_arr_wrap_b = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": {
        "CPIC": [{"TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}, "messages": []}]
      }
    }"#;
    let top_arr_wrap_a = r#"{
      "pharmcatVersion": "3.4.0",
      "genes": [{"messages": [], "TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}}],
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ]
    }"#;
    let top_arr_wrap_b = r#"{
      "pharmcatVersion": "3.4.0",
      "geneResults": [
        {"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}
      ],
      "genes": [{"TPMT": {"geneSymbol":"TPMT","hasUndocumentedVariations":true}, "messages": []}]
    }"#;
    for (tag, raw) in [
        ("SRC_ARR_WRAP_A", src_arr_wrap_a),
        ("SRC_ARR_WRAP_B", src_arr_wrap_b),
        ("TOP_ARR_WRAP_A", top_arr_wrap_a),
        ("TOP_ARR_WRAP_B", top_arr_wrap_b),
    ] {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        assert!(
            og_pgx::report::validate_pharmcat_report(&doc).is_err(),
            "{tag}: unnamed array wrapper must fail strict validation"
        );
        let r = plain(&work, tag, &doc);
        assert_eq!(r.rc, 0, "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 1), "Unknown/Unknown", "{tag}");
        assert_eq!(cell(&r.rows, "TPMT", 3), "not called", "{tag}");
        assert!(
            cell(&r.rows, "TPMT", 2).starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX),
            "{tag}: {}",
            cell(&r.rows, "TPMT", 2)
        );
    }

    // Legitimate directly named source-array item control still passes strict validation.
    let direct_arr: Value = pycompat::json::loads(
        r#"{
          "pharmcatVersion": "3.4.0",
          "genes": {
            "CPIC": [{
              "geneSymbol": "TPMT",
              "callSource": "MATCHER",
              "hasUndocumentedVariations": false,
              "sourceDiplotypes": [{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]
            }]
          }
        }"#,
    )
    .unwrap();
    assert!(
        og_pgx::report::validate_pharmcat_report(&direct_arr).is_ok(),
        "legitimate directly named source-array item must pass strict validation"
    );
    let r_ok = plain(&work, "DIRECT_ARR_OK", &direct_arr);
    assert_eq!(r_ok.rc, 0);
    assert_eq!(cell(&r_ok.rows, "TPMT", 1), "*1/*1");
    assert_eq!(cell(&r_ok.rows, "TPMT", 3), "normal");
}

/// An object that PharmCAT does not write between a guidance source and its
/// genes (`genes.CPIC.wrapper.TPMT`) must not hide an undocumented variation
/// beside a clean `geneResults` call. The next test has the deeper ones.
#[test]
fn step27_an_object_between_source_and_gene_cannot_hide_an_undocumented_variation() {
    let work = Scratch::new("undoc-wrapped-genes");
    let flagged =
        r#"{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true}"#;
    let clean = r#"{"geneSymbol":"NUDT15","callSource":"MATCHER","hasUndocumentedVariations":false,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}"#;
    let cases = [
        (
            "WRAPPED",
            format!(r#""CPIC":{{"wrapper":{{"TPMT":{flagged}}}}}"#),
        ),
        (
            "WRAPPED_TWICE",
            format!(r#""CPIC":{{"outer":{{"inner":{{"TPMT":{flagged}}}}}}}"#),
        ),
        (
            "WRAPPED_LIST",
            format!(r#""CPIC":{{"wrapper":{{"entries":[{flagged}]}}}}"#),
        ),
        (
            "WRAPPED_LIST_AFTER_MESSAGES",
            format!(r#""CPIC":{{"wrapper":{{"messages":[],"entries":[{flagged}]}}}}"#),
        ),
        (
            "WRAPPED_LIST_BEFORE_MESSAGES",
            format!(r#""CPIC":{{"wrapper":{{"entries":[{flagged}],"messages":[]}}}}"#),
        ),
        (
            "WRAPPED_LIST_OF_WRAPPERS",
            format!(
                r#""CPIC":{{"wrapper":{{"messages":[],"entries":[{{"inner":{{"TPMT":{flagged}}}}}]}}}}"#
            ),
        ),
        (
            "WRAPPED_LIST_IN_A_LIST",
            format!(r#""CPIC":{{"wrapper":{{"messages":[],"entries":[[{flagged}]]}}}}"#),
        ),
        (
            "LIST_INSIDE_ANOTHER_GENE",
            format!(
                r#""NUDT15":{{"geneSymbol":"NUDT15","callSource":"MATCHER","entries":[{flagged}]}}"#
            ),
        ),
        (
            "IN_A_MESSAGE",
            format!(
                r#""NUDT15":{{"geneSymbol":"NUDT15","callSource":"MATCHER","messages":[{{"TPMT":{flagged}}}]}}"#
            ),
        ),
        (
            "DEEPEST_THAT_IS_READ",
            format!(r#""CPIC":{{"w1":{{"w2":{{"w3":{{"w4":{{"TPMT":{flagged}}}}}}}}}}}"#),
        ),
        (
            "SOURCE_IN_SOURCE",
            format!(r#""CPIC":{{"DPWG":{{"TPMT":{flagged}}}}}"#),
        ),
        (
            "BESIDE_A_CLEAN_GENE",
            format!(r#""CPIC":{{"NUDT15":{clean},"wrapper":{{"TPMT":{flagged}}}}}"#),
        ),
        (
            "INSIDE_ANOTHER_GENE",
            format!(
                r#""CPIC":{{"NUDT15":{{"geneSymbol":"NUDT15","callSource":"MATCHER","wrapper":{{"TPMT":{flagged}}}}}}}"#
            ),
        ),
        (
            "UNLISTED_SOURCE",
            format!(r#""CustomSource":{{"messages":[],"wrapper":{{"TPMT":{flagged}}}}}"#),
        ),
    ];
    let results = r#""geneResults":[{"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}]"#;
    let mut leaks = Vec::new();
    for (tag, genes) in cases {
        for (order, raw) in [
            (
                "GENES_FIRST",
                format!(r#"{{"genes":{{{genes}}},{results}}}"#),
            ),
            (
                "RESULTS_FIRST",
                format!(r#"{{{results},"genes":{{{genes}}}}}"#),
            ),
        ] {
            let tag = format!("{tag}_{order}");
            let doc: Value = pycompat::json::loads(&raw).unwrap();
            if og_pgx::report::validate_pharmcat_report(&doc).is_ok() {
                leaks.push(format!("{tag}: passed strict validation"));
            }
            let r = plain(&work, &tag, &doc);
            assert_eq!(r.rc, 0, "{tag}");
            let row = [1, 2, 3].map(|i| cell(&r.rows, "TPMT", i));
            if row[0] != "Unknown/Unknown"
                || !row[1].starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX)
                || row[2] != "not called"
            {
                leaks.push(format!("{tag}: TPMT reads {row:?}"));
            }
        }
    }
    assert!(leaks.is_empty(), "{leaks:#?}");

    // The 2.x layout itself, and a source's own object with no gene in it,
    // still pass.
    let doc: Value = pycompat::json::loads(&format!(
        r#"{{"genes":{{"CPIC":{{"NUDT15":{clean},"TPMT":{{
          "geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":false,
          "relatedDrugs":[{{"name":"azathioprine","id":"RxNorm:1256"}}],
          "messages":[{{"rule_name":"r","matches":{{"gene":"TPMT","hapsCalled":["*1"]}},"exception_type":"note","message":"A note."}}],
          "matcherComponentHaplotypes":[{{"gene":"TPMT","label":"*1"}}],
          "recommendationDiplotypes":[{{"gene":"TPMT","label":"*1/*1","phenotypes":["Normal Metabolizer"]}}],
          "variants":[{{"gene":"TPMT","chromosome":"chr6","position":18130687,"dbSnpId":"rs1142345","call":"T/T","hasUndocumentedVariations":false}}],
          "variantsOfInterest":[],
          "sourceDiplotypes":[{{"allele1":{{"gene":"TPMT","name":"*1"}},"allele2":{{"gene":"TPMT","name":"*1"}},
            "gene":"TPMT","label":"*1/*1","phenotypes":["Normal Metabolizer"]}}]
        }},"metadata":{{"release":{{"version":"2.x"}}}}}}}}}}"#
    ))
    .unwrap();
    assert!(og_pgx::report::validate_pharmcat_report(&doc).is_ok());
    let r = plain(&work, "LAYOUT_2X", &doc);
    assert_eq!(cell(&r.rows, "TPMT", 1), "*1/*1");
    assert_eq!(cell(&r.rows, "TPMT", 3), "normal");
}

/// Beyond the depth that is searched, nothing says what a report holds. Step 27
/// then takes no call from it, also not a clean one of another section.
#[test]
fn step27_takes_no_call_from_a_report_nested_deeper_than_it_reads() {
    let work = Scratch::new("undoc-too-deep");
    let flagged =
        r#"{"geneSymbol":"TPMT","callSource":"MATCHER","hasUndocumentedVariations":true}"#;
    let results = r#""geneResults":[{"gene":"TPMT","callSource":"MATCHER","diplotype":"*1/*1","phenotype":"Normal Metabolizer"}]"#;
    let nest = |levels: usize, open: &str, close: &str| {
        format!("{}{flagged}{}", open.repeat(levels), close.repeat(levels))
    };
    let mut leaks = Vec::new();
    for (tag, genes, read) in [
        ("FOUR_WRAPPERS", nest(5, r#"{"w":"#, "}"), true),
        ("FIVE_WRAPPERS", nest(6, r#"{"w":"#, "}"), false),
        ("EIGHT_WRAPPERS", nest(9, r#"{"w":"#, "}"), false),
        (
            "NINE_LISTS",
            format!(r#"{{"w":{}}}"#, nest(9, "[", "]")),
            false,
        ),
    ] {
        for (order, raw) in [
            (
                "GENES_FIRST",
                format!(r#"{{"genes":{{"CPIC":{genes}}},{results}}}"#),
            ),
            (
                "RESULTS_FIRST",
                format!(r#"{{{results},"genes":{{"CPIC":{genes}}}}}"#),
            ),
        ] {
            let tag = format!("{tag}_{order}");
            let doc: Value = pycompat::json::loads(&raw).unwrap();
            assert!(
                og_pgx::report::validate_pharmcat_report(&doc).is_err(),
                "{tag}: passed strict validation"
            );
            let r = plain(&work, &tag, &doc);
            let clean = cell(&r.rows, "TPMT", 3) == "normal";
            if clean || (r.rc == 0) != read {
                leaks.push(format!("{tag}: exit {}, rows {:?}", r.rc, r.rows));
            }
            if !read {
                assert_eq!(
                    og_pgx::report::parse_genes(&doc),
                    og_pgx::report::Parsed::TooDeep
                );
            }
        }
    }
    assert!(leaks.is_empty(), "{leaks:#?}");
}

/// List items with missing or blank `geneSymbol`/`gene` in `geneResults`,
/// top-level `genes` lists, or source arrays (`genes.CPIC: [...]`) must NEVER
/// produce an `"UNKNOWN"` or blank normal row; when no usable gene remains,
/// step 27 must return its empty-parse failure.
#[test]
fn step27_unnamed_or_blank_list_items_never_emit_placeholder_normal_row() {
    let work = Scratch::new("undoc-unnamed-list-items");

    let cases = [
        (
            "GR_MISSING",
            r#"{"geneResults":[{"callSource":"MATCHER","hasUndocumentedVariations":true,"diplotype":"*1/*1","phenotype":"Normal Metabolizer"}]}"#,
        ),
        (
            "GR_BLANK",
            r#"{"geneResults":[{"gene":"   ","callSource":"MATCHER","hasUndocumentedVariations":true,"diplotype":"*1/*1","phenotype":"Normal Metabolizer"}]}"#,
        ),
        (
            "TOP_LIST_MISSING",
            r#"{"genes":[{"callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}]}"#,
        ),
        (
            "TOP_LIST_BLANK",
            r#"{"genes":[{"geneSymbol":" \t ","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}]}"#,
        ),
        (
            "SRC_ARR_MISSING",
            r#"{"genes":{"CPIC":[{"callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}]}}"#,
        ),
        (
            "SRC_ARR_BLANK",
            r#"{"genes":{"CPIC":[{"geneSymbol":"","gene":"   ","callSource":"MATCHER","hasUndocumentedVariations":true,"sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}]}}"#,
        ),
    ];

    for (tag, raw) in cases {
        let doc: Value = pycompat::json::loads(raw).unwrap();
        assert!(
            og_pgx::report::validate_pharmcat_report(&doc).is_err(),
            "{tag}: unnamed/blank list item must fail strict validation"
        );
        let r = plain(&work, tag, &doc);
        assert_ne!(
            r.rc, 0,
            "{tag}: unnamed-only list must return empty-parse failure, not rc=0; rows={:?}",
            r.rows
        );
        assert!(
            r.rows.is_empty(),
            "{tag}: must not emit any placeholder or blank row: {:?}",
            r.rows
        );
    }

    // Beside a valid sibling gene, an unnamed flagged list item must still emit
    // no UNKNOWN/blank row while strict validation rejects the report.
    let beside_clean: Value = pycompat::json::loads(
        r#"{
          "geneResults": [
            {"callSource":"MATCHER","hasUndocumentedVariations":true,"diplotype":"*1/*1","phenotype":"Normal Metabolizer"},
            {"gene":"NUDT15","callSource":"MATCHER","hasUndocumentedVariations":false,"diplotype":"*1/*3","phenotype":"Intermediate Metabolizer"}
          ]
        }"#,
    )
    .unwrap();
    assert!(og_pgx::report::validate_pharmcat_report(&beside_clean).is_err());
    let rb = plain(&work, "BESIDE_CLEAN", &beside_clean);
    assert_eq!(rb.rc, 0);
    assert_eq!(rb.rows.len(), 1, "only NUDT15 row: {:?}", rb.rows);
    assert_eq!(cell(&rb.rows, "NUDT15", 1), "*1/*3");
    assert!(
        !rb.rows.iter().any(|row| {
            let g = row.first().map(String::as_str).unwrap_or("").trim();
            g.is_empty() || g.eq_ignore_ascii_case("UNKNOWN")
        }),
        "must not emit UNKNOWN/blank row beside clean sibling: {:?}",
        rb.rows
    );
}

/// When an array VCF is paired with a BAM outside call (CYP2D6), the
/// VCF-derived gene (DPYD) gets `genotyping array` and its unverified warning,
/// while the outside call gets `outside call` in Call_source, keeps `[outside call]`
/// without an array tag in Gene Results, and gets no own-gene array Unverified line;
/// when joint drug guidance (amitriptyline) also rests on a VCF-derived array gene
/// (CYP2C19), the outside gene's medication block carries the co-gene array warning.
#[test]
fn array_vcf_with_outside_call_labels_only_vcf_derived_genes() {
    let work = Scratch::new("pgx-mixed-sources");
    const CHIP: &str = "##fileformat=VCFv4.2\n##source=OwnGenome-chip-to-vcf\n\
                        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMIX\n";
    let report = loads(
        r#"{
        "pharmcatVersion": "3.4.0",
        "genes": {
            "DPYD": {
                "geneSymbol": "DPYD",
                "callSource": "MATCHER",
                "sourceDiplotypes": [{"label": "*1/*2A", "phenotypes": ["Intermediate Metabolizer"]}]
            },
            "CYP2C19": {
                "geneSymbol": "CYP2C19",
                "callSource": "MATCHER",
                "sourceDiplotypes": [{"label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}]
            },
            "CYP2D6": {
                "geneSymbol": "CYP2D6",
                "callSource": "OUTSIDE",
                "sourceDiplotypes": [{"label": "*4/*4", "phenotypes": ["Poor Metabolizer"]}]
            }
        },
        "drugs": {
            "CPIC Guideline Annotation": {
                "fluorouracil": {"guidelines": [{"annotations": [{"classification": "Strong",
                    "drugRecommendation": "Reduce the starting dose by 50%.",
                    "phenotypes": {"DPYD": "Intermediate Metabolizer"}}]}]},
                "codeine": {"guidelines": [{"annotations": [{"classification": "Strong",
                    "drugRecommendation": "Avoid codeine use.",
                    "phenotypes": {"CYP2D6": "Poor Metabolizer"}}]}]},
                "amitriptyline": {"guidelines": [{"annotations": [{"classification": "Strong",
                    "drugRecommendation": "Avoid tricyclic use.",
                    "phenotypes": {"CYP2D6": "Poor Metabolizer", "CYP2C19": "Normal Metabolizer"},
                    "genotypes": [{"diplotypes": [
                        {"gene": "CYP2D6", "label": "*4/*4"},
                        {"gene": "CYP2C19", "label": "*1/*1"}
                    ]}]}]}]}
            }
        }
    }"#,
    )
    .unwrap();
    let r = run_report(
        &work,
        "MIX",
        &report,
        &Opts {
            consensus: Some(vec![("CYP2D6", "*4/*4", "yes")]),
            vcf: Some(CHIP),
            ..Opts::default()
        },
    );
    assert_eq!(r.rc, 0, "{}", r.rec);
    assert_eq!(cell(&r.rows, "DPYD", 4), "genotyping array");
    assert_eq!(cell(&r.rows, "CYP2C19", 4), "genotyping array");
    assert_eq!(cell(&r.rows, "CYP2D6", 4), "outside call");
    let gene_sec = between(&r.rec, "Gene Results:", "Affected Medications:");
    let dpyd_line = gene_sec.lines().find(|l| l.starts_with("DPYD")).unwrap();
    let d6_line = gene_sec.lines().find(|l| l.starts_with("CYP2D6")).unwrap();
    assert!(dpyd_line.contains("[Genotyping array call."), "{dpyd_line}");
    assert!(
        d6_line.contains("[outside call]") && !d6_line.contains("Genotyping array call"),
        "{d6_line}"
    );
    assert!(block(&r.rec, "DPYD").contains("Unverified: a genotyping array call."));
    let d6_block = block(&r.rec, "CYP2D6");
    assert!(!d6_block.contains("Unverified: a genotyping array call."));
    assert!(
        d6_block.contains(
            "joint drug guidance below also rests on VCF-derived genotyping array call(s) (CYP2C19)"
        ),
        "CYP2D6 joint amitriptyline block warns about array CYP2C19: {d6_block}"
    );
}
