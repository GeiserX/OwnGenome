//! `og pgx cpic-report` on a gene whose call rests on a position PharmCAT
//! never read (issue #411, plat-49).
//!
//! PharmCAT calls a gene from the positions it read. An allele defined at a
//! position with no call cannot be called, so on an exome, which misses
//! CYP2C19 *2's site when the capture does, the gene comes out `*1/*1`,
//! Normal Metabolizer. PharmCAT's report lists every position of the gene in
//! `variants`, a position it never read with no `call`, and with `alleles`
//! the alleles defined there. Such a gene is now `incomplete`, never
//! `normal`: the phenotypes table says so, the text lists the unread
//! positions and gives no drug guidance for it. A non-normal call keeps its
//! status and drug list, marked the same way.
//!
//! The control: the same report with every position read (a whole genome)
//! writes what it wrote before, byte for byte the report without `variants`.

use std::fs;
use std::path::PathBuf;

const FIXTURES: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../../tests/fixtures/pharmcat/"
);

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d = std::env::temp_dir().join(format!(
            "og-pgx-i411-incomplete-{name}-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }

    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap_or_default()
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// `og pgx cpic-report` on the report text: (exit code, recommendations
/// text, phenotypes table).
fn run(name: &str, report: &str) -> (u8, String, String) {
    run_with(name, report, None)
}

/// The same, with step 32's pypgx summary when one is given.
fn run_with(name: &str, report: &str, pypgx: Option<&str>) -> (u8, String, String) {
    let s = Scratch::new(name);
    let rep = s.0.join("report.json");
    fs::write(&rep, report).unwrap();
    let out = s.0.join("out");
    let mut args: Vec<String> = [
        "cpic-report",
        "--sample",
        "S",
        "--report",
        &rep.to_string_lossy(),
        "--outdir",
        &out.to_string_lossy(),
        "--date",
        "2026-01-01",
    ]
    .map(str::to_owned)
    .to_vec();
    if let Some(tsv) = pypgx {
        let p = s.0.join("pypgx.tsv");
        fs::write(&p, tsv).unwrap();
        args.extend(["--pypgx".to_owned(), p.to_string_lossy().into_owned()]);
    }
    let rc = og_pgx::main(&args);
    (
        rc,
        s.read("out/S_cpic_recommendations.txt"),
        s.read("out/S_phenotypes.tsv"),
    )
}

fn fixture(name: &str) -> String {
    fs::read_to_string(format!("{FIXTURES}{name}")).unwrap()
}

fn row<'a>(table: &'a str, gene: &str) -> Vec<&'a str> {
    table
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|r| r[0] == gene)
        .unwrap_or_else(|| panic!("no {gene} row in {table}"))
}

/// One section of the recommendations: its head line and every line up to
/// the next head (a line that is not blank, not indented and not a rule).
fn section(text: &str, head: &str) -> Option<String> {
    let mut lines = text.lines().skip_while(|l| *l != head);
    let first = lines.next()?;
    let body = lines.take_while(|l| {
        l.is_empty() || l.starts_with(' ') || l.starts_with('-') || l.starts_with('=')
    });
    Some(
        std::iter::once(first)
            .chain(body)
            .collect::<Vec<_>>()
            .join("\n"),
    )
}

const UNREAD: &str = "Genes Called With Positions Not Read:";

#[test]
fn an_exome_missing_the_cyp2c19_star2_site_reads_incomplete_not_normal() {
    let (rc, text, table) = run("exome", &fixture("exome-cyp2c19-unread.json"));
    assert_eq!(rc, 0);
    assert_eq!(
        row(&table, "CYP2C19"),
        [
            "CYP2C19",
            "*1/*1",
            "Normal Metabolizer [incomplete: positions not read: rs4244285]",
            "incomplete"
        ],
        "the gene whose *2 site was never read is incomplete, not normal"
    );
    let sec = section(&text, UNREAD).expect("a section lists the unread positions");
    assert!(
        sec.contains(
            "  CYP2C19 -- *1/*1, Normal Metabolizer: incomplete, 1 defining position not read (rs4244285)."
        ),
        "{sec}"
    );
    assert!(
        sec.contains("no drug guidance"),
        "the section says an incomplete gene gets no drug guidance: {sec}"
    );
    let meds = section(&text, "Affected Medications:").unwrap();
    assert!(!meds.contains("CYP2C19"), "{meds}");
    assert!(
        text.contains("CYP2C19      *1/*1                          Normal Metabolizer [incomplete: positions not read: rs4244285]\n"),
        "the gene results line carries the mark: {text}"
    );
}

#[test]
fn a_non_normal_call_with_an_unread_position_keeps_its_drugs_and_the_mark() {
    let (_, text, table) = run("exome-nn", &fixture("exome-cyp2c19-unread.json"));
    assert_eq!(
        row(&table, "CYP2C9"),
        [
            "CYP2C9",
            "*1/*2",
            "Intermediate Metabolizer [incomplete: positions not read: rs1057910]",
            "non-normal"
        ]
    );
    let meds = section(&text, "Affected Medications:").unwrap();
    assert!(
        meds.contains(
            "  CYP2C9 -- Intermediate Metabolizer [incomplete: positions not read: rs1057910]:"
        ),
        "{meds}"
    );
    let sec = section(&text, UNREAD).unwrap();
    assert!(
        sec.contains(
            "  CYP2C9 -- *1/*2, Intermediate Metabolizer: 1 defining position not read (rs1057910)."
        ),
        "{sec}"
    );
    assert_eq!(
        row(&table, "CYP3A5"),
        ["CYP3A5", "*3/*3", "Poor Metabolizer", "non-normal"],
        "a gene with every position read is unmarked"
    );
    assert!(!sec.contains("CYP3A5"), "{sec}");
}

/// The report with every `"variants"` list removed: what the parser read
/// before it looked at positions.
fn without_variants(report: &str) -> String {
    report
        .lines()
        .filter(|l| !l.trim_start().starts_with("{\"gene\": "))
        .collect::<Vec<_>>()
        .join("\n")
        .replace(",\n   \"variants\": [\n   ]", "")
}

#[test]
fn a_whole_genome_with_every_position_read_is_unchanged() {
    let full = fixture("wgs-cyp2c19-complete.json");
    let stripped = without_variants(&full);
    assert!(
        !stripped.contains("variants") && stripped.contains("CYP3A5"),
        "the control removes the positions and keeps the genes: {stripped}"
    );
    let (rc, text, table) = run("wgs", &full);
    assert_eq!(rc, 0);
    assert_eq!(
        row(&table, "CYP2C19"),
        ["CYP2C19", "*1/*1", "Normal Metabolizer", "normal"]
    );
    assert_eq!(
        row(&table, "CYP2C9"),
        ["CYP2C9", "*1/*2", "Intermediate Metabolizer", "non-normal"]
    );
    assert!(
        !text.contains("incomplete") && !text.contains(UNREAD),
        "{text}"
    );
    let (_, text0, table0) = run("wgs-control", &stripped);
    assert_eq!(
        (text, table),
        (text0, table0),
        "every position read: the same report as without positions"
    );
}

/// A one-gene PharmCAT 3.x report with these diplotypes and positions.
fn one_gene(source: &str, dips: &[(&str, &str)], variants: &[&str]) -> String {
    let dips: Vec<String> = dips
        .iter()
        .map(|(label, phen)| {
            let (a1, a2) = label.split_once('/').unwrap();
            format!(
                r#"{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}}, "label": "{label}", "phenotypes": ["{phen}"]}}"#
            )
        })
        .collect();
    format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CYP2C19": {{"callSource": "{source}", "sourceDiplotypes": [{}], "variants": [{}]}}}}}}"#,
        dips.join(", "),
        variants.join(", ")
    )
}

fn status(report: &str, name: &str) -> (String, String) {
    let (rc, _, table) = run(name, report);
    assert_eq!(rc, 0, "{report}");
    let r = row(&table, "CYP2C19");
    (r[2].to_owned(), r[3].to_owned())
}

const NM: (&str, &str) = ("*1/*1", "Normal Metabolizer");
const READ: &str = r#"{"position": 1, "dbSnpId": "rs12248560", "call": "C/C", "alleles": ["*17"]}"#;

#[test]
fn a_core_alt_missed_by_legacy_cyp2c19_definitions_holds_the_result_for_review() {
    let r = |gt| {
        format!(r#"{{"position":94781859,"dbSnpId":"rs4244285","call":"{gt}","alleles":["*2"]}}"#)
    };
    for (tag, gt) in [
        ("unphased", "G/A"),
        ("phased", "A|G"),
        ("two-copy", "A/A"),
        ("partial", "A/."),
    ] {
        assert_eq!(
            status(&one_gene("MATCHER", &[NM], &[READ, &r(gt)]), tag),
            (
                "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)".to_owned(),
                "not called".to_owned(),
            )
        );
    }
    assert_eq!(
        status(&one_gene("MATCHER", &[NM], &[READ, &r("G/G")]), "reference").1,
        "normal"
    );
    let recognized = ("*1/*2", "Intermediate Metabolizer");
    let (rc, text, table) = run(
        "recognized",
        &one_gene("MATCHER", &[recognized], &[READ, &r("G/A")]),
    );
    assert_eq!(rc, 0, "{text}");
    assert_eq!(
        &row(&table, "CYP2C19")[1..],
        ["*1/*2", "Intermediate Metabolizer", "non-normal"]
    );
    assert!(!text.contains("rs4244285-A evidence unexplained"), "{text}");
    assert!(
        section(&text, "Affected Medications:")
            .unwrap()
            .contains("CYP2C19 -- Intermediate Metabolizer"),
        "{text}"
    );

    let promoter = r#"{"position":94761900,"dbSnpId":"rs12248560","call":"C/T","alleles":["*17"]}"#;
    let (rc, text, table) = run(
        "unexplained-rapid",
        &one_gene(
            "MATCHER",
            &[("*1/*17", "Rapid Metabolizer")],
            &[promoter, &r("G/A")],
        ),
    );
    assert_eq!(rc, 0, "{text}");
    assert_eq!(row(&table, "CYP2C19")[3], "not called");
    assert!(text.contains("WARNING:"), "{text}");
    assert!(text.contains("rs4244285-A evidence unexplained"), "{text}");
    assert!(
        text.contains("Confirm CYP2C19 with a clinical test"),
        "{text}"
    );
    assert!(
        text.contains("clopidogrel or other CYP2C19 medicines"),
        "{text}"
    );
    assert!(!text.contains("PharmCAT and pypgx:"), "{text}");
    assert!(
        !section(&text, "Affected Medications:")
            .unwrap()
            .contains("CYP2C19"),
        "{text}"
    );

    assert_eq!(
        status(
            &one_gene("MATCHER", &[recognized], &[READ, &r("A/A")]),
            "unexplained-copy"
        )
        .1,
        "not called"
    );
    assert_eq!(
        status(
            &one_gene(
                "MATCHER",
                &[("*2/*2", "Poor Metabolizer")],
                &[READ, &r("A/A")]
            ),
            "recognized-two-copy"
        )
        .1,
        "non-normal"
    );

    let raw = r#"{"genes":{"CYP2C19":{"variants":[
        {"position":94781859,"dbSnpId":"rs4244285","call":"G/A","alleles":["*2"]}
    ]}}}"#;
    let (rc, text, table) = run("no-diplotype", raw);
    assert_eq!(rc, 0, "{text}");
    assert_eq!(row(&table, "CYP2C19")[3], "not called");
    assert!(text.contains("WARNING:") && text.contains("rs4244285-A evidence unexplained"));

    let review = "Gene\tDiplotype\tPhenotype\nCYP2C19\tIndeterminate\tIndeterminate (CYP2C19 rs4244285-A needs diplotype review)\n";
    let (rc, text, table) = run_with(
        "independent",
        &one_gene("MATCHER", &[NM], &[READ]),
        Some(review),
    );
    assert_eq!(rc, 0, "{text}");
    assert_eq!(row(&table, "CYP2C19")[3], "not called");
    assert!(text.contains("rs4244285-A evidence unexplained"));
    assert!(text.contains("Confirm CYP2C19 with a clinical test"));
    assert!(text.contains("clopidogrel"));
}

#[test]
fn the_pypgx_marker_requires_a_corroborated_pharmcat_dosage_before_drug_guidance() {
    let pypgx = |evidence: &str| {
        format!(
            "Gene\tDiplotype\tPhenotype\tDefining_variants\nCYP2C19\tIndeterminate\tIndeterminate (CYP2C19 rs4244285-A needs diplotype review)\t{evidence}\n"
        )
    };
    let one = pypgx("rs4244285-A observed (1 copy)");
    let two = pypgx("rs4244285-A observed (2 copies)");
    let uncertain = pypgx("rs4244285-A needs verification");
    let core = r#"{"position":94781859,"dbSnpId":"rs4244285","call":"G/A","alleles":["*2"]}"#;
    let supported = ("*1/*2", "Intermediate Metabolizer");
    let evidence_absent = one_gene("MATCHER", &[("*1/*17", "Rapid Metabolizer")], &[READ]);
    let evidence_present = one_gene("MATCHER", &[supported], &[READ, core]);
    for (name, report, py, expected) in [
        ("rapid-disagreement", &evidence_absent, &one, "not called"),
        ("corroborated", &evidence_present, &one, "non-normal"),
        ("discordant-dosage", &evidence_present, &two, "not called"),
        (
            "uncertain-dosage",
            &evidence_present,
            &uncertain,
            "not called",
        ),
    ] {
        let (rc, text, table) = run_with(name, report, Some(py));
        assert_eq!(rc, 0, "{text}");
        assert_eq!(row(&table, "CYP2C19")[3], expected, "{text}");
        assert_eq!(
            text.contains("Confirm CYP2C19 with a clinical test"),
            expected == "not called",
            "{text}"
        );
        assert_eq!(
            section(&text, "Affected Medications:")
                .unwrap()
                .contains("CYP2C19"),
            expected == "non-normal",
            "{text}"
        );
    }
}

/// A report that names a gene twice, once with a call and once with no
/// result (`null` in place of an entry, or an empty entry under the name
/// with spaces around it), gives the gene no call, whichever comes first:
/// the table holds it as not called and no drug is listed for it. The
/// control is the called entry alone.
#[test]
fn a_gene_named_again_with_no_result_is_not_called_in_either_order() {
    let called = r#""CYP2C9": {"callSource": "MATCHER", "sourceDiplotypes": [{"allele1": {"name": "*1"}, "allele2": {"name": "*3"}, "label": "*1/*3", "phenotypes": ["Intermediate Metabolizer"]}]}"#;
    let report = |first: &str, second: &str| {
        format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CPIC": {{{first}}}, "DPWG": {{{second}}}}}}}"#
        )
    };
    let status = |name: &str, report: &str| {
        let (rc, text, table) = run(name, report);
        assert_eq!(rc, 0, "{name}: {text}");
        row(&table, "CYP2C9")[3].to_owned()
    };
    for (name, second) in [
        ("null", r#""CYP2C9": null"#),
        ("text", r#""CYP2C9": "no result""#),
        (
            "spaced",
            r#"" CYP2C9 ": {"callSource": "NONE", "sourceDiplotypes": []}"#,
        ),
        ("spaced-null", r#""CYP2C9 ": null"#),
    ] {
        assert_eq!(
            status(&format!("named-{name}"), &report(called, second)),
            "not called",
            "{name}"
        );
        assert_eq!(
            status(&format!("named-{name}-first"), &report(second, called)),
            "not called",
            "{name}, the entry with no result first"
        );
    }
    assert_eq!(
        status("named-control", &report(called, r#""CYP2C19": null"#)),
        "non-normal"
    );
}

/// A second entry of a gene with no diplotype list can hold another object
/// (`metadata`), as a guidance source of the 2.x layout does. It is still
/// an entry of the gene that gives no result, so the gene has no call,
/// whichever entry comes first, in the flat layout and under a guidance
/// source. So does an entry filed under another key that names the gene
/// itself (`geneSymbol`). The control is the called entry alone, and the
/// called entry beside a second entry of another gene.
#[test]
fn a_gene_named_again_by_an_entry_that_holds_an_object_is_not_called_in_either_order() {
    for (gene, pair, phenotype) in [
        ("CYP2D6", "*1/*4", "Intermediate Metabolizer"),
        ("CYP2C19", "*1/*2", "Intermediate Metabolizer"),
        ("CYP2C9", "*1/*3", "Intermediate Metabolizer"),
    ] {
        let (a1, a2) = pair.split_once('/').unwrap();
        let called = format!(
            r#""{gene}": {{"geneSymbol": "{gene}", "callSource": "MATCHER", "sourceDiplotypes": [{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}}, "label": "{pair}", "phenotypes": ["{phenotype}"]}}]}}"#
        );
        let nested = |key: &str, named: &str| {
            format!(
                r#""{key}": {{"geneSymbol": "{named}", "callSource": "NONE", "metadata": {{}}}}"#
            )
        };
        let flat = |first: &str, second: &str| {
            format!(r#"{{"pharmcatVersion": "3.4.0", "genes": {{{first}, {second}}}}}"#)
        };
        let sourced = |first: &str, second: &str| {
            format!(
                r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CPIC": {{{first}}}, "DPWG": {{{second}}}}}}}"#
            )
        };
        let status = |name: &str, report: &str| {
            let (rc, text, table) = run(&format!("{gene}-{name}"), report);
            assert_eq!(rc, 0, "{gene} {name}: {text}");
            row(&table, gene)[3].to_owned()
        };
        let spaced = format!(" {gene} ");
        for (name, second) in [
            ("spaced", nested(&spaced, gene)),
            ("other-key", nested("GENE2", gene)),
            ("lower", nested(&spaced, &gene.to_lowercase())),
        ] {
            for (layout, first_called, report) in [
                ("flat", true, flat(&called, &second)),
                ("flat", false, flat(&second, &called)),
                ("sourced", true, sourced(&called, &second)),
                ("sourced", false, sourced(&second, &called)),
            ] {
                assert_eq!(
                    status(&format!("nested-{name}-{layout}-{first_called}"), &report),
                    "not called",
                    "{gene} {name} {layout}, the called entry first: {first_called}"
                );
            }
        }
        let other = nested(" TPMT ", "TPMT");
        for (name, report) in [
            ("alone", flat(&called, r#""pad": null"#)),
            ("other-gene", flat(&called, &other)),
            ("other-gene-first", flat(&other, &called)),
            ("other-gene-sourced", sourced(&called, &other)),
        ] {
            assert_eq!(
                status(&format!("nested-control-{name}"), &report),
                "non-normal",
                "{gene} {name}"
            );
        }
    }
}

/// Step 32 writes one CYP2C19 row. A row that asks for the review of the
/// core marker beside a row that calls the gene is no result, whatever
/// their order: the review is kept, PharmCAT's call is held, and no drug
/// is listed for the gene. The control is the called row alone.
#[test]
fn cyp2c19_rows_of_pypgx_that_differ_keep_the_review_in_either_order() {
    const REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";
    let head = "Gene\tDiplotype\tPhenotype\tDefining_variants\tCore_dosage\n";
    let review = format!("CYP2C19\tIndeterminate\t{REVIEW}\trs4244285-A needs verification\t1\n");
    let called = "CYP2C19\t*2/*2\tPoor Metabolizer\t\t\n";
    let core = r#"{"position":94781859,"dbSnpId":"rs4244285","call":"A/A","alleles":["*2"]}"#;
    let report = one_gene("MATCHER", &[("*2/*2", "Poor Metabolizer")], &[READ, core]);
    let listed = |text: &str| {
        section(text, "Affected Medications:")
            .unwrap()
            .contains("CYP2C19")
    };
    for (name, rows) in [
        ("review-then-called", format!("{review}{called}")),
        ("called-then-review", format!("{called}{review}")),
    ] {
        let (rc, text, table) = run_with(name, &report, Some(&format!("{head}{rows}")));
        assert_eq!(rc, 0, "{text}");
        assert_eq!(row(&table, "CYP2C19")[3], "not called", "{name}: {text}");
        assert!(
            text.contains("Confirm CYP2C19 with a clinical test"),
            "{name}: {text}"
        );
        assert!(!listed(&text), "{name}: {text}");
    }
    let (rc, text, table) = run_with("called-alone", &report, Some(&format!("{head}{called}")));
    assert_eq!(rc, 0, "{text}");
    assert_eq!(row(&table, "CYP2C19")[3], "non-normal", "{text}");
    assert!(listed(&text), "{text}");
}

#[test]
fn only_an_unread_position_that_defines_an_allele_counts() {
    let unread = |call: &str| {
        format!(r#"{{"position": 94781859, "dbSnpId": "rs4244285"{call}, "alleles": ["*2"]}}"#)
    };
    for (call, why) in [
        ("", "no call field, read the same as a null"),
        (
            r#", "call": null"#,
            "a null call, as PharmCAT 3.4.0 writes it",
        ),
        (r#", "call": "  ""#, "a blank call"),
    ] {
        assert_eq!(
            status(&one_gene("MATCHER", &[NM], &[READ, &unread(call)]), "blank").1,
            "incomplete",
            "{why}"
        );
    }
    let no_alleles =
        r#"{"position": 94781859, "dbSnpId": "rs4244285", "call": null, "alleles": []}"#;
    assert_eq!(
        status(&one_gene("MATCHER", &[NM], &[READ, no_alleles]), "noall"),
        ("Normal Metabolizer".to_owned(), "normal".to_owned()),
        "a position that defines no allele cannot hide one"
    );
    let no_rsid = r#"{"chromosome": "chr10", "position": 94781859, "alleles": ["*2"]}"#;
    assert_eq!(
        status(&one_gene("MATCHER", &[NM], &[no_rsid]), "norsid").0,
        "Normal Metabolizer [incomplete: positions not read: chr10:94781859]",
        "a position without an rsID is named by its place"
    );
    let many: Vec<String> = (1..=5)
        .map(|i| format!(r#"{{"position": {i}, "dbSnpId": "rs{i}", "alleles": ["*{i}"]}}"#))
        .collect();
    let many: Vec<&str> = many.iter().map(String::as_str).collect();
    let (rc, text, table) = run("many", &one_gene("MATCHER", &[NM], &many));
    assert_eq!(rc, 0);
    assert_eq!(
        row(&table, "CYP2C19")[2],
        "Normal Metabolizer [incomplete: positions not read: rs1, rs2, rs3 and 2 more]"
    );
    assert!(
        text.contains("5 defining positions not read (rs1, rs2, rs3, rs4, rs5)."),
        "the section names every unread position: {text}"
    );
}

#[test]
fn not_called_ambiguous_and_outside_genes_are_left_as_they_were() {
    let unread = r#"{"position": 94781859, "dbSnpId": "rs4244285", "alleles": ["*2"]}"#;
    assert_eq!(
        status(&one_gene("OUTSIDE", &[NM], &[unread]), "outside"),
        ("Normal Metabolizer".to_owned(), "normal".to_owned()),
        "an outside call reads no position (PharmCAT marks none missing)"
    );
    assert_eq!(
        status(
            &one_gene("MATCHER", &[("Unknown/Unknown", "No Result")], &[unread]),
            "nocall"
        )
        .1,
        "not called"
    );
    assert_eq!(
        status(
            &one_gene(
                "MATCHER",
                &[NM, ("*1/*2", "Intermediate Metabolizer")],
                &[unread]
            ),
            "ambig"
        )
        .1,
        "ambiguous",
        "several possible results stay ambiguous"
    );
}

#[test]
fn a_pypgx_call_of_an_incomplete_gene_is_shown_with_the_unread_positions() {
    let pypgx = "Gene\tDiplotype\tPhenotype\nCYP2C19\t*1/*2\tIntermediate Metabolizer\n";
    let (_, text, _) = run_with("pypgx", &fixture("exome-cyp2c19-unread.json"), Some(pypgx));
    assert!(text.contains("  WARNING: PharmCAT has a call that rests on positions it never read (rs4244285) for CYP2C19, but pypgx (step 32) called *1/*2 (Intermediate Metabolizer)."), "{text}");
}

#[test]
fn a_called_pypgx_dosage_is_reconciled_with_the_pharmcat_marker() {
    let intermediate = ("*1/*2", "Intermediate Metabolizer");
    let pypgx = |(diplotype, phenotype), copies| {
        format!(
            "Gene\tDiplotype\tPhenotype\tCore_dosage\nCYP2C19\t{diplotype}\t{phenotype}\t{copies}\n"
        )
    };
    for (name, marker, pharmcat, py, copies, expected) in [
        ("called-conflict", "G/G", NM, intermediate, 1, "not called"),
        ("called-zero", "G/G", NM, NM, 0, "normal"),
        (
            "called-one",
            "G/A",
            intermediate,
            intermediate,
            1,
            "non-normal",
        ),
        ("called-unread", "./.", NM, NM, 0, "not called"),
    ] {
        let variant =
            format!(r#"{{"dbSnpId": "rs4244285", "call": "{marker}", "alleles": ["*2"]}}"#);
        let report = one_gene("MATCHER", &[pharmcat], &[READ, &variant]);
        let (rc, text, table) = run_with(name, &report, Some(&pypgx(py, copies)));
        assert_eq!(rc, 0, "{text}");
        assert_eq!(row(&table, "CYP2C19")[3], expected, "{text}");
        assert_eq!(
            text.contains("Confirm CYP2C19 with a clinical test"),
            expected == "not called",
            "{text}"
        );
    }
}

/// No gene is `not called`, but one is incomplete: the uncallable section
/// gives no all-clear.
#[test]
fn an_incomplete_gene_gets_no_all_clear_in_the_uncallable_section() {
    const HEAD: &str = "Uncallable Genes:";
    let (rc, text, _) = run("exome-none", &fixture("exome-cyp2c19-unread.json"));
    assert_eq!(rc, 0);
    let sec = section(&text, HEAD).expect("the uncallable section");
    assert!(!sec.contains("successfully called"), "{sec}");
    assert!(
        sec.contains(
            "  None in this category. The genes above marked incomplete get no drug guidance either."
        ),
        "{sec}"
    );
    let (_, wgs, _) = run("wgs-none", &fixture("wgs-cyp2c19-complete.json"));
    let sec = section(&wgs, HEAD).expect("the uncallable section");
    assert!(
        sec.contains("  None -- all genes were successfully called."),
        "every gene has a result: the all-clear stays: {sec}"
    );
}

/// The uncallable section of a report whose only gene is ambiguous, or
/// unclassified, names that group: no all-clear, and no group that is not
/// listed.
#[test]
fn a_lone_ambiguous_or_unclassified_gene_gets_a_notice_that_fits_it() {
    for (tag, dips, group) in [
        (
            "ambiguous",
            &[NM, ("*1/*2", "Intermediate Metabolizer")][..],
            "with more than one possible result",
        ),
        (
            "unclassified",
            &[("*1/*1", "n/a")][..],
            "without a function phenotype",
        ),
    ] {
        let report = one_gene("MATCHER", dips, &[READ]);
        let (rc, text, table) = run(&format!("lone-{tag}"), &report);
        assert_eq!(rc, 0, "{text}");
        assert_eq!(row(&table, "CYP2C19")[3], tag);
        let sec = section(&text, "Uncallable Genes:").expect("the uncallable section");
        assert!(
            sec.contains(&format!(
                "  None in this category. The genes above {group} get no drug guidance either."
            )),
            "{sec}"
        );
        assert!(!sec.contains("successfully called"), "{sec}");
        assert!(!sec.contains("marked incomplete"), "{sec}");
    }
}

#[test]
fn a_normal_pypgx_call_of_an_incomplete_gene_is_unconfirmed() {
    // PharmCAT never read DPYD c.1905+1G>A (*2A, rs3918290), so DPYD is
    // incomplete. pypgx reads the variants-only VCF, where that position is
    // missing too, and gives the default allele: its Normal Metabolizer
    // cannot settle the position.
    let report = r#"{"pharmcatVersion": "3.4.0", "genes": {"DPYD": {"callSource": "MATCHER",
        "sourceDiplotypes": [{"allele1": {"name": "Reference"}, "allele2": {"name": "Reference"},
            "label": "Reference/Reference", "phenotypes": ["Normal Metabolizer"]}],
        "variants": [{"position": 97450058, "dbSnpId": "rs3918290", "alleles": ["c.1905+1G>A (*2A)"]}]}}}"#;
    let pypgx = "Gene\tDiplotype\tPhenotype\nDPYD\tReference/Reference\tNormal Metabolizer\n";
    let (rc, text, table) = run_with("pypgx-dpyd", report, Some(pypgx));
    assert_eq!(rc, 0, "{text}");
    assert_eq!(row(&table, "DPYD")[3], "incomplete");
    let line = text
        .lines()
        .find(|l| l.contains("pypgx (step 32) called Reference/Reference"))
        .unwrap_or_else(|| panic!("a line on pypgx's DPYD call: {text}"));
    assert!(
        line.contains("(rs3918290)"),
        "it names the unread position: {line}"
    );
    assert!(
        line.contains("unconfirmed: pypgx reads a position missing from the VCF as reference"),
        "a normal pypgx call is not shown as settling DPYD: {line}"
    );
}

/// The rows of `cyp2c19` and of `CYP2C19` are rows of one gene, and its
/// result is filed under the name every reader asks for. So a row that
/// asks for the review beside a row that calls the gene keeps the review
/// whichever of the two is in lower case and whichever comes first: with
/// the result filed under the first spelling, the order chose between
/// the review and the call. The control is the called row alone, in
/// lower case.
#[test]
fn cyp2c19_rows_of_pypgx_in_another_case_keep_the_review_in_either_order() {
    const REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";
    let head = "Gene\tDiplotype\tPhenotype\tDefining_variants\tCore_dosage\n";
    let review = |gene: &str| {
        format!("{gene}\tIndeterminate\t{REVIEW}\trs4244285-A needs verification\t1\n")
    };
    let called = |gene: &str| format!("{gene}\t*2/*2\tPoor Metabolizer\t\t\n");
    let core = r#"{"position":94781859,"dbSnpId":"rs4244285","call":"A/A","alleles":["*2"]}"#;
    let report = one_gene("MATCHER", &[("*2/*2", "Poor Metabolizer")], &[READ, core]);
    let listed = |text: &str| {
        section(text, "Affected Medications:")
            .unwrap()
            .contains("CYP2C19")
    };
    for (name, rows) in [
        (
            "lower-review-then-called",
            format!("{}{}", review("cyp2c19"), called("CYP2C19")),
        ),
        (
            "called-then-lower-review",
            format!("{}{}", called("CYP2C19"), review("cyp2c19")),
        ),
        (
            "review-then-lower-called",
            format!("{}{}", review("CYP2C19"), called("cyp2c19")),
        ),
        (
            "lower-called-then-review",
            format!("{}{}", called("cyp2c19"), review("CYP2C19")),
        ),
        (
            "mixed-review-then-called",
            format!("{}{}", review("Cyp2C19"), called(" CYP2C19 ")),
        ),
    ] {
        let (rc, text, table) = run_with(name, &report, Some(&format!("{head}{rows}")));
        assert_eq!(rc, 0, "{text}");
        assert_eq!(row(&table, "CYP2C19")[3], "not called", "{name}: {text}");
        assert!(
            text.contains("Confirm CYP2C19 with a clinical test"),
            "{name}: {text}"
        );
        assert!(!listed(&text), "{name}: {text}");
    }
    let alone = format!("{head}{}", called("cyp2c19"));
    let (rc, text, table) = run_with("lower-called-alone", &report, Some(&alone));
    assert_eq!(rc, 0, "{text}");
    assert_eq!(row(&table, "CYP2C19")[3], "non-normal", "{text}");
    assert!(listed(&text), "{text}");
}
