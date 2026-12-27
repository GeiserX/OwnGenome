//! `og pgx cpic-report` with pypgx's `Indeterminate` and with combination
//! products on the medication list (issue #411, pgx-06, pgx-30, pgx-16):
//!
//! - pypgx writes `Indeterminate` for a gene it could not call, and step 32
//!   writes it for CYP2D6 when the depth check fails. In any case, and as
//!   one allele (`*1/Indeterminate`), it is no call: a gene PharmCAT could
//!   not call gets no comparison row and no warning, and a gene PharmCAT
//!   did call is `PharmCAT only`, never a mismatch;
//! - every drug of a combination product is checked: `olanzapine/fluoxetine`
//!   converts CYP2D6 by fluoxetine, `naltrexone/bupropion 8/90 mg` by
//!   bupropion and is not listed as unchecked, and the second drug of a
//!   combination is marked as on the medication list in the drug
//!   contraindications.
//!
//! Each case has its control: a real pypgx call still warns, and a list
//! without the inhibitor converts nothing.

use std::fs;
use std::path::PathBuf;

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets/");

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let d =
            std::env::temp_dir().join(format!("og-pgx-i411-nocall-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Scratch(d)
    }

    fn put(&self, name: &str, body: &str) -> String {
        let p = self.0.join(name);
        fs::write(&p, body).unwrap();
        p.to_string_lossy().into_owned()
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

/// One gene of a PharmCAT 3.x report with a single diplotype.
fn gene(name: &str, a1: &str, a2: &str, phenotype: &str, score: Option<&str>) -> String {
    let score = score.map_or_else(String::new, |s| format!(r#", "activityScore": "{s}""#));
    format!(
        r#""{name}": {{"callSource": "MATCHER", "sourceDiplotypes": [{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}}, "label": "{a1}/{a2}", "phenotypes": ["{phenotype}"]{score}}}], "relatedDrugs": [{{"name": "codeine"}}]}}"#
    )
}

fn report(genes: &[String]) -> String {
    format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{{}}}}}"#,
        genes.join(", ")
    )
}

/// `og pgx cpic-report` on `report` with the extra options: (exit code,
/// recommendations text, phenotype rows, comparison rows).
fn run(
    s: &Scratch,
    report: &str,
    extra: &[&str],
) -> (u8, String, Vec<Vec<String>>, Vec<Vec<String>>) {
    let rep = s.put("report.json", report);
    let out = s.0.join("out").to_string_lossy().into_owned();
    let mut args: Vec<String> = [
        "cpic-report",
        "--sample",
        "S",
        "--report",
        &rep,
        "--outdir",
        &out,
        "--date",
        "2026-01-01",
    ]
    .map(str::to_owned)
    .to_vec();
    args.extend(extra.iter().map(|a| (*a).to_owned()));
    let rc = og_pgx::main(&args);
    let rows = |text: String| -> Vec<Vec<String>> {
        text.lines()
            .skip(1)
            .map(|l| l.split('\t').map(str::to_owned).collect())
            .collect()
    };
    (
        rc,
        s.read("out/S_cpic_recommendations.txt"),
        rows(s.read("out/S_phenotypes.tsv")),
        rows(s.read("comparison.tsv")),
    )
}

fn row<'a>(rows: &'a [Vec<String>], gene: &str) -> Option<&'a Vec<String>> {
    rows.iter().find(|r| r.first().is_some_and(|g| g == gene))
}

/// CYP2D6 not called by PharmCAT, CYP2C9 called; pypgx's CYP2D6 and CYP2C9
/// diplotypes as given.
fn pypgx_run(name: &str, cyp2d6: &str, cyp2c9: &str) -> (String, Vec<Vec<String>>) {
    compared(
        name,
        &format!(
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2D6\t{cyp2d6}\tPoor Metabolizer\t.\tbam\nCYP2C9\t{cyp2c9}\tIndeterminate\t.\tvcf\n"
        ),
    )
}

/// The same report beside `table` as pypgx's summary: the recommendations
/// text and the comparison rows.
fn compared(name: &str, table: &str) -> (String, Vec<Vec<String>>) {
    let s = Scratch::new(name);
    let rep = report(&[
        gene("CYP2D6", "Unknown", "Unknown", "No Result", None),
        gene("CYP2C9", "*1", "*1", "Normal Metabolizer", None),
    ]);
    let pg = s.put("pypgx.tsv", table);
    let comp = s.0.join("comparison.tsv").to_string_lossy().into_owned();
    let (rc, rec, _, comp) = run(&s, &rep, &["--pypgx", &pg, "--comparison", &comp]);
    assert_eq!(rc, 0, "{rec}");
    (rec, comp)
}

#[test]
fn indeterminate_pypgx_row_is_no_call() {
    for indeterminate in [
        "Indeterminate",
        "indeterminate",
        "*1/Indeterminate",
        "Indeterminate/Indeterminate",
    ] {
        let (rec, comp) = pypgx_run("indet", indeterminate, indeterminate);
        assert!(
            row(&comp, "CYP2D6").is_none(),
            "{indeterminate}: no caller called CYP2D6, so no comparison row: {comp:?}"
        );
        let c9 = row(&comp, "CYP2C9").expect("PharmCAT called CYP2C9");
        assert_eq!(
            (c9[3].as_str(), c9[4].as_str()),
            ("PharmCAT only", "PharmCAT only"),
            "{indeterminate}: never a mismatch"
        );
        assert!(
            !rec.contains("pypgx (step 32) called") && !rec.contains("Drugs affected by CYP2D6"),
            "{indeterminate}: no warning reads it as a pypgx call: {rec}"
        );
        assert!(
            rec.contains("No gene that PharmCAT could not call has a pypgx call."),
            "{indeterminate}: {rec}"
        );
    }
}

#[test]
fn a_real_pypgx_call_still_warns() {
    let (rec, comp) = pypgx_run("control", "*4/*4", "*1/*2");
    assert!(
        rec.contains(
            "WARNING: PharmCAT has no result for CYP2D6, but pypgx (step 32) called *4/*4 (Poor Metabolizer)."
        ),
        "{rec}"
    );
    assert_eq!(
        row(&comp, "CYP2D6").map(|r| r[3].as_str()),
        Some("pypgx only")
    );
    assert_eq!(row(&comp, "CYP2C9").map(|r| r[3].as_str()), Some("No"));
}

/// Step 32 writes one row for a gene, with `called` beside every diplotype
/// it called. Rows of a gene that differ in any cell (here only the lowest
/// genotype quality, or the count of defining variants) are no call of
/// pypgx, in either order: a gene PharmCAT did not call gets no `pypgx
/// only` row and no warning, and a gene PharmCAT called is unresolved, not
/// confirmed. So is a row with a diplotype beside another status, under
/// any spelling of the header, and every row of a table whose header names
/// the status column twice. The controls are one row, the row twice, and
/// the spaced header with `called`.
#[test]
fn pypgx_rows_that_differ_in_any_cell_or_are_not_called_are_no_pypgx_call() {
    let head = |status: &str| {
        format!(
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t{status}\tDefining_variants\tMin_GQ\n"
        )
    };
    let d6 = |status: &str, variants: &str, gq: &str| {
        format!("CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tbam\t{status}\t{variants}\t{gq}\n")
    };
    let c9 = |gq: &str| format!("CYP2C9\t*1/*1\tNormal Metabolizer\t.\tvcf\tcalled\tnone\t{gq}\n");
    let whole = d6("called", "1/1", "50");
    let d6_state = |name: &str, table: String| {
        let (rec, comp) = compared(name, &table);
        let warned = rec.contains("pypgx (step 32) called");
        (row(&comp, "CYP2D6").map(|r| r[3].clone()), warned, comp)
    };
    let none = (None, false);
    for (name, rows) in [
        ("gq", [whole.clone(), d6("called", "1/1", "10")]),
        ("variants", [whole.clone(), d6("called", "0/1", "50")]),
    ] {
        for (order, rows) in [
            ("", rows.concat()),
            ("-reversed", format!("{}{}", rows[1], rows[0])),
        ] {
            let name = format!("cells-{name}{order}");
            let (state, warned, _) =
                d6_state(&name, format!("{}{rows}{}", head("Status"), c9("60")));
            assert_eq!((state, warned), none, "{name}");
        }
    }
    // The rows of a gene PharmCAT called differ: unresolved, in either order.
    for (name, rows) in [
        ("c9", format!("{}{}", c9("60"), c9("10"))),
        ("c9-reversed", format!("{}{}", c9("10"), c9("60"))),
    ] {
        let (_, _, comp) = d6_state(
            &format!("cells-{name}"),
            format!("{}{whole}{rows}", head("Status")),
        );
        let c9 = row(&comp, "CYP2C9").expect("PharmCAT called CYP2C9");
        assert_eq!(c9[3], "unresolved", "{name}: {c9:?}");
    }
    // A diplotype beside another status than `called`.
    for (name, status_head) in [
        ("exact", "Status"),
        ("spaced", "Status "),
        ("upper", "STATUS"),
    ] {
        let table = format!(
            "{}{}{}",
            head(status_head),
            d6("failed", "1/1", "50"),
            c9("60")
        );
        let (state, warned, _) = d6_state(&format!("failed-{name}"), table);
        assert_eq!((state, warned), none, "{name}");
        let table = format!("{}{}{}", head(status_head), whole, c9("60"));
        let (state, warned, _) = d6_state(&format!("called-{name}"), table);
        assert_eq!(
            (state.as_deref(), warned),
            (Some("pypgx only"), true),
            "{name}"
        );
    }
    // The header names the status column twice: no row says which cell is
    // its status, in either order of the two cells.
    for (name, status) in [
        ("failed-called", "failed\tcalled"),
        ("called-failed", "called\tfailed"),
    ] {
        let table = format!(
            "{}{}CYP2C9\t*1/*1\tNormal Metabolizer\t.\tvcf\tcalled\tcalled\tnone\t60\n",
            head("Status\tStatus"),
            d6(status, "1/1", "50")
        );
        let (state, warned, comp) = d6_state(&format!("twice-{name}"), table);
        assert_eq!((state, warned), none, "{name}");
        let c9 = row(&comp, "CYP2C9").expect("PharmCAT called CYP2C9");
        assert_eq!(c9[3], "unresolved", "{name}: {c9:?}");
    }
    // The control: the row alone, and the row twice.
    for (name, rows) in [("one", whole.clone()), ("twice", format!("{whole}{whole}"))] {
        let table = format!("{}{rows}{}", head("Status"), c9("60"));
        let (state, warned, comp) = d6_state(&format!("control-{name}"), table);
        assert_eq!(
            (state.as_deref(), warned),
            (Some("pypgx only"), true),
            "{name}"
        );
        assert_eq!(
            row(&comp, "CYP2C9").map(|r| r[3].as_str()),
            Some("Yes"),
            "{name}"
        );
    }
}

const CORE_REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";

fn cyp2c19_with_core(marker: &str) -> String {
    let g = gene("CYP2C19", "*1", "*2", "Intermediate Metabolizer", None);
    format!(
        r#"{},"variants":[{{"dbSnpId":"rs4244285","call":"{marker}"}}]}}"#,
        g.strip_suffix('}').unwrap()
    )
}

#[test]
fn cyp2c19_corroboration_reads_the_nested_gene_and_requires_agreement() {
    let s = Scratch::new("nested-cyp2c19");
    let pg = s.put(
        "pypgx.tsv",
        &format!("Gene\tDiplotype\tPhenotype\tDefining_variants\nCYP2C19\tIndeterminate\t{CORE_REVIEW}\trs4244285-A observed (1 copy)\n"),
    );
    let one = cyp2c19_with_core("G/A");
    let two = cyp2c19_with_core("A/A");
    let partial = cyp2c19_with_core("A/.");
    for (entries, expected) in [
        (vec![one.clone()], "*1/*2"),
        (vec![format!(r#""CPIC":{{{one}}}"#)], "*1/*2"),
        (
            vec![format!(r#""CPIC":{{{one}}},"DPWG":{{{one}}}"#)],
            "*1/*2",
        ),
        (
            vec![format!(r#""CPIC":{{{one}}},"DPWG":{{{two}}}"#)],
            "Indeterminate",
        ),
        (
            vec![format!(r#""CPIC":{{{one}}},"DPWG":{{{partial}}}"#)],
            "Indeterminate",
        ),
    ] {
        let (rc, _, rows, _) = run(&s, &report(&entries), &["--pypgx", &pg]);
        assert_eq!(rc, 0, "{entries:?}");
        assert_eq!(row(&rows, "CYP2C19").unwrap()[1], expected, "{entries:?}");
    }
}

/// A PharmCAT no-call with zero rs4244285-A copies (G/G in the report, or
/// step 32's verified dosage 0) is an ordinary no-call: no *2 review, and
/// pypgx's non-normal call keeps its warning, also when the report has no
/// CYP2C19 entry at all. An A copy still holds it.
#[test]
fn a_cyp2c19_no_call_with_zero_a_copies_is_not_held_for_review() {
    let unexplained = "leaves CYP2C19 rs4244285-A evidence unexplained";
    let warning = "WARNING: PharmCAT has no result for CYP2C19, but pypgx (step 32) called *3/*3 (Poor Metabolizer).";
    let no_call = gene("CYP2C19", "Unknown", "Unknown", "No Result", None);
    let with_marker = |marker: &str| {
        format!(
            r#"{},"variants":[{{"dbSnpId":"rs4244285","call":"{marker}"}}]}}"#,
            no_call.strip_suffix('}').unwrap()
        )
    };
    let pypgx = |dosage: &str| {
        format!(
            "Gene\tDiplotype\tPhenotype\tCore_dosage\nCYP2C19\t*3/*3\tPoor Metabolizer\t{dosage}\n"
        )
    };
    for (name, entry, dosage, held) in [
        ("gg-report", with_marker("G/G"), "", false),
        ("zero-pypgx", no_call.clone(), "0", false),
        ("gg-both", with_marker("G/G"), "0", false),
        (
            "absent-zero",
            gene("CYP2C9", "*1", "*1", "Normal Metabolizer", None),
            "0",
            false,
        ),
        ("ag-report", with_marker("A/G"), "", true),
        ("one-pypgx", no_call.clone(), "1", true),
    ] {
        let s = Scratch::new(name);
        let pg = s.put("pypgx.tsv", &pypgx(dosage));
        let (rc, rec, rows, _) = run(&s, &report(&[entry]), &["--pypgx", &pg]);
        assert_eq!(rc, 0, "{name}: {rec}");
        assert_eq!(rec.contains(unexplained), held, "{name}: {rec}");
        assert_eq!(rec.contains(warning), !held, "{name}: {rec}");
        assert_eq!(
            row(&rows, "CYP2C19").unwrap()[2] == CORE_REVIEW,
            held,
            "{name}: {rows:?}"
        );
    }
}

#[test]
fn a_core_dosage_conflict_keeps_both_source_diplotypes_in_the_comparison() {
    let s = Scratch::new("cyp2c19-source-comparison");
    let rep = report(&[cyp2c19_with_core("G/A")]);
    let pg = s.put(
        "pypgx.tsv",
        "Gene\tDiplotype\tPhenotype\tCore_dosage\nCYP2C19\t*1/*1\tNormal Metabolizer\t0\n",
    );
    let comp = s.0.join("comparison.tsv").to_string_lossy().into_owned();
    let (rc, rec, rows, comparison) = run(&s, &rep, &["--pypgx", &pg, "--comparison", &comp]);
    assert_eq!(rc, 0, "{rec}");
    assert_eq!(
        row(&rows, "CYP2C19").unwrap(),
        &["CYP2C19", "Indeterminate", CORE_REVIEW, "not called"]
    );
    assert!(
        rec.contains("Confirm CYP2C19 with a clinical test")
            && rec.contains("No gene with a non-normal phenotype."),
        "{rec}"
    );
    assert_eq!(
        row(&comparison, "CYP2C19").expect("both source calls are available for review"),
        &[
            "CYP2C19",
            "*1/*2",
            "*1/*1",
            "unresolved",
            "unresolved",
            "Intermediate Metabolizer",
            "Normal Metabolizer",
        ]
    );
}

#[test]
fn pypgx_does_not_call_rapid_metabolism_against_a_held_core_result() {
    let s = Scratch::new("held-cyp2c19-comparison");
    let rep = report(&[cyp2c19_with_core("A/A")]);
    let pg = s.put(
        "pypgx.tsv",
        "Gene\tDiplotype\tPhenotype\nCYP2C19\t*1/*17\tRapid Metabolizer\n",
    );
    let comp = s.0.join("comparison.tsv").to_string_lossy().into_owned();
    let (rc, rec, rows, comparison) = run(&s, &rep, &["--pypgx", &pg, "--comparison", &comp]);
    assert_eq!(rc, 0, "{rec}");
    assert_eq!(
        row(&rows, "CYP2C19").unwrap(),
        &["CYP2C19", "Indeterminate", CORE_REVIEW, "not called"]
    );
    let c = row(&comparison, "CYP2C19").expect("review remains visible in comparison");
    assert_eq!(
        &c[1..],
        [
            "*1/*2",
            "*1/*17",
            "unresolved",
            "unresolved",
            "Intermediate Metabolizer",
            "Rapid Metabolizer",
        ]
    );
    assert!(
        rec.contains("excluded from guidance pending confirmation"),
        "{rec}"
    );
    assert!(!rec.contains("pypgx (step 32) called *1/*17"), "{rec}");
}

#[test]
fn matching_diplotypes_stay_unresolved_when_pharmcat_holds_its_call() {
    let s = Scratch::new("held-cyp2c19-matching");
    let held = cyp2c19_with_core("A/A");
    let corroborated = cyp2c19_with_core("G/A");
    let earlier = gene("CYP2C19", "*2", "*2", "Poor Metabolizer", None);
    let object = held.split_once(':').unwrap().1.strip_suffix('}').unwrap();
    let listed = format!(r#"{{"genes":[{object},"geneSymbol":"CYP2C19"}}]}}"#);
    let scalar = r#"{"genes":[{"gene":"CYP2C19","diplotype":"*1/*2",
        "phenotype":"Intermediate Metabolizer","variants":[{"dbSnpId":"rs4244285","call":"A/A"}]}]}"#;
    let legacy = r#"{"geneResults":[{"gene":"CYP2C19","diplotype":"*1/*2",
        "phenotype":"Intermediate Metabolizer"}]}"#;
    let pg = s.put(
        "pypgx.tsv",
        "Gene\tDiplotype\tPhenotype\nCYP2C19\t*1/*2\tIntermediate Metabolizer\n",
    );
    let comp = s.0.join("comparison.tsv").to_string_lossy().into_owned();
    for (layout, rep, expected) in [
        ("flat", report(std::slice::from_ref(&held)), "unresolved"),
        (
            "nested with an earlier accepted source",
            report(&[format!(r#""CPIC":{{{earlier}}},"DPWG":{{{held}}}"#)]),
            "unresolved",
        ),
        ("list", listed, "unresolved"),
        ("scalar list", scalar.to_owned(), "unresolved"),
        ("corroborated", report(&[corroborated]), "Yes"),
        ("legacy", legacy.to_owned(), "Yes"),
    ] {
        let (rc, rec, rows, comparison) = run(&s, &rep, &["--pypgx", &pg, "--comparison", &comp]);
        assert_eq!(rc, 0, "{layout}: {rec}");
        let c = row(&comparison, "CYP2C19").unwrap();
        let called_by = if expected == "Yes" {
            "both"
        } else {
            "unresolved"
        };
        let status = if expected == "Yes" {
            "non-normal"
        } else {
            "not called"
        };
        assert_eq!(
            &c[1..5],
            ["*1/*2", "*1/*2", expected, called_by],
            "{layout}"
        );
        assert_eq!(row(&rows, "CYP2C19").unwrap()[3], status, "{layout}");
    }
}

/// The phenoconversion column of CYP2D6 and the recommendations text for a
/// CYP2D6 call and a medication list.
fn convert(name: &str, cyp2d6: &[&str; 4], meds: &str) -> (String, String) {
    let s = Scratch::new(name);
    let rep = report(&[gene(
        "CYP2D6",
        cyp2d6[0],
        cyp2d6[1],
        cyp2d6[2],
        Some(cyp2d6[3]),
    )]);
    let list = s.put("meds.txt", meds);
    let inh = format!("{ASSETS}pgx_inhibitors.tsv");
    let (rc, rec, rows, _) = run(&s, &rep, &["--medications", &list, "--inhibitors", &inh]);
    assert_eq!(rc, 0, "{rec}");
    let col = row(&rows, "CYP2D6")
        .and_then(|r| r.get(4).cloned())
        .unwrap_or_default();
    (col, rec)
}

const POOR: [&str; 4] = ["*4", "*4", "Poor Metabolizer", "0.0"];
const NORMAL: [&str; 4] = ["*1", "*1", "Normal Metabolizer", "2.0"];

#[test]
fn olanzapine_fluoxetine_is_checked_for_fluoxetine() {
    let (col, rec) = convert("olafluo", &POOR, "olanzapine/fluoxetine 6/25 mg\n");
    assert_eq!(
        col, "Poor Metabolizer (phenoconverted by fluoxetine)",
        "{rec}"
    );
    assert!(!rec.contains("Not in the inhibitor table"), "{rec}");
    // Control: the first drug alone inhibits nothing in the table.
    let (col, rec) = convert("ola", &POOR, "olanzapine 5 mg\n");
    assert_eq!(col, "-", "{rec}");
    assert!(
        rec.contains("Not in the inhibitor table: olanzapine 5 mg."),
        "{rec}"
    );
}

#[test]
fn naltrexone_bupropion_converts_by_bupropion() {
    let (col, rec) = convert("nalbup", &NORMAL, "naltrexone/bupropion 8/90 mg\n");
    assert_eq!(
        col, "Poor Metabolizer (phenoconverted by bupropion)",
        "{rec}"
    );
    assert!(
        rec.contains(
            "WARNING: CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by bupropion), activity score adjusted to 0."
        ),
        "{rec}"
    );
    assert!(!rec.contains("Not in the inhibitor table"), "{rec}");
    // `and`, `+`, `;` and brackets split a line too, and a trailing stop
    // is not part of the drug's name.
    for line in [
        "naltrexone and bupropion",
        "naltrexone + bupropion",
        "naltrexone; bupropion",
        "Contrave (naltrexone/bupropion) 8/90 mg",
        "naltrexone, bupropion.",
    ] {
        let (col, rec) = convert("nalbup2", &NORMAL, &format!("{line}\n"));
        assert_eq!(
            col, "Poor Metabolizer (phenoconverted by bupropion)",
            "{line}: {rec}"
        );
    }
}

/// The contraindication section for one pathogenic POLG hit and a list.
fn contra(name: &str, meds: &str) -> String {
    let s = Scratch::new(name);
    let rep = report(&[gene(
        "CYP2D6",
        "*1",
        "*1",
        "Normal Metabolizer",
        Some("2.0"),
    )]);
    let list = s.put("meds.txt", meds);
    let hits = s.put(
        "hits.tsv",
        "chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\tgq\tdp\tlow_confidence\tconfirmation\nchr15\t89300000\tC\tT\t0/1\t1\tPOLG:1\tLikely_pathogenic\tx\t60\t35\tno\t.\n",
    );
    let (inh, table) = (
        format!("{ASSETS}pgx_inhibitors.tsv"),
        format!("{ASSETS}pgx_contraindications.tsv"),
    );
    let (rc, rec, _, _) = run(
        &s,
        &rep,
        &[
            "--medications",
            &list,
            "--inhibitors",
            &inh,
            "--contraindications",
            &table,
            "--clinvar-hits",
            &hits,
        ],
    );
    assert_eq!(rc, 0, "{rec}");
    rec
}

#[test]
fn an_unsplit_clinvar_record_cannot_warn_for_an_uncarried_alt() {
    let s = Scratch::new("contra-unsplit-alt");
    let rep = report(&[gene(
        "CYP2D6",
        "*1",
        "*1",
        "Normal Metabolizer",
        Some("2.0"),
    )]);
    let hits = s.put(
        "hits.vcf",
        concat!(
            "##fileformat=VCFv4.3\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\tOTHER\n",
            "chr15\t89300000\t.\tC\tT,G\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Likely_pathogenic;CLNALLE=1\tGT:GQ:DP\t0/2:60:30\t0/1:60:30\n",
            "chr15\t89300010\t.\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Likely_pathogenic\tGT:GQ:DP\t0/1:60:30\t0/0:60:30\n",
            "chr15\t89300020\t.\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Likely_pathogenic\tGT:GQ:DP\t./1:60:30\t0/0:60:30\n",
            "chr15\t89300030\t.\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Likely_pathogenic\tGT:GQ:DP\t0/0:60:30\t0/1:60:30\n",
        ),
    );
    let table = format!("{ASSETS}pgx_contraindications.tsv");
    let (rc, rec, _, _) = run(
        &s,
        &rep,
        &["--contraindications", &table, "--clinvar-hits", &hits],
    );
    assert_eq!(rc, 0, "{rec}");
    let warnings: Vec<_> = rec
        .lines()
        .filter(|line| line.trim_start().starts_with("WARNING: valproic acid"))
        .collect();
    assert_eq!(warnings.len(), 2, "{rec}");
    assert!(warnings[0].contains("89300010 C>T, genotype 0/1"));
    assert!(warnings[1].contains("89300020 C>T, genotype ./1"));
    assert!(rec.contains("1 ClinVar hit(s) need clinical confirmation"));
}

#[test]
fn clinvar_hits_sample_must_match_the_header_or_step_06_basename() {
    let s = Scratch::new("clinvar-hits-sample");
    let rep = report(&[gene(
        "CYP2D6",
        "*1",
        "*1",
        "Normal Metabolizer",
        Some("2.0"),
    )]);
    let table = format!("{ASSETS}pgx_contraindications.tsv");
    let absent = "sample \"S\" is absent from the VCF header";
    let duplicate = "sample \"S\" appears more than once in the VCF header";
    let single = "0/1:60:30";
    let multiple = "0/1:60:30\t0/0:60:30";
    fs::create_dir_all(s.0.join("S/clinvar")).unwrap();
    for (path, names, genotypes, error) in [
        ("OTHER_clinvar_hits.vcf", "OTHER", single, Some(absent)),
        ("hits.vcf", "OTHER", single, Some(absent)),
        ("OTHER_S_clinvar_hits.vcf", "OTHER", single, Some(absent)),
        ("hits.vcf", "S", single, None),
        ("S/clinvar/S_clinvar_hits.vcf", "CALLER", single, None),
        ("S_clinvar_hits.vcf", "CALLER", single, None),
        ("S_clinvar_hits.vcf", "OTHER\tTHIRD", multiple, Some(absent)),
        ("S_clinvar_hits.vcf", "S\tS", multiple, Some(duplicate)),
        ("S_clinvar_hits.vcf", "", single, Some(absent)),
    ] {
        let hits = s.put(
            path,
            &format!(
                "##fileformat=VCFv4.3\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}\n\
                 chr15\t89300100\t.\tC\tT\t.\tPASS\tGENEINFO=POLG:5428;CLNSIG=Likely_pathogenic\tGT:GQ:DP\t{genotypes}\n"
            ),
        );
        let (rc, rec, _, _) = run(
            &s,
            &rep,
            &["--contraindications", &table, "--clinvar-hits", &hits],
        );
        let warning = rec.contains("WARNING: valproic acid -- POLG chr15:89300100 C>T");
        assert_eq!(rc, 0, "{path}, {names:?}: {rec}");
        if let Some(error) = error {
            assert!(rec.contains(error), "{path}, {names:?}: {rec}");
            assert!(rec.contains("Not checked:"), "{path}, {names:?}: {rec}");
            assert!(!warning, "{path}, {names:?}: {rec}");
        } else {
            assert!(warning, "{path}, {names:?}: {rec}");
        }
    }
}

#[test]
fn a_combinations_second_drug_is_on_the_list() {
    let want = "  WARNING: valproic acid -- POLG chr15:89300000 C>T, genotype 0/1, ClinVar Likely_pathogenic; ON THE MEDICATION LIST.";
    let rec = contra("contra", "lamotrigine/valproate 100/500 mg\n");
    assert!(rec.lines().any(|l| l == want), "{rec}");
    // A brand name with its generic in brackets.
    for line in [
        "Epilim (sodium valproate) 500 mg",
        "Depakote (divalproex sodium)",
    ] {
        let rec = contra("contra-brand", &format!("{line}\n"));
        assert!(rec.lines().any(|l| l == want), "{line}: {rec}");
    }
    // Control: without valproate the same hit warns, not as on the list.
    let rec = contra("contra-control", "lamotrigine 100 mg\n");
    assert!(
        rec.contains("WARNING: valproic acid -- POLG") && !rec.contains("ON THE MEDICATION LIST"),
        "{rec}"
    );
}

// --- a combination written with a hyphen ------------------------------------

/// `convert` with an inhibitor table of the given CYP2D6 drugs, each a
/// strong inhibitor; the rows are invented for the test.
fn convert_with(name: &str, drugs: &[&str], meds: &str) -> (String, String) {
    let s = Scratch::new(name);
    let rep = report(&[gene(
        "CYP2D6",
        "*1",
        "*1",
        "Normal Metabolizer",
        Some("2.0"),
    )]);
    let list = s.put("meds.txt", meds);
    let mut table =
        "Drug\tGene\tStrength\tActivity_score_factor\tClass_source\tRule_source\n".to_owned();
    for d in drugs {
        table.push_str(&format!("{d}\tCYP2D6\tstrong\t0\tx\tx\n"));
    }
    let inh = s.put("inhibitors.tsv", &table);
    let (rc, rec, rows, _) = run(&s, &rep, &["--medications", &list, "--inhibitors", &inh]);
    assert_eq!(rc, 0, "{rec}");
    let col = row(&rows, "CYP2D6")
        .and_then(|r| r.get(4).cloned())
        .unwrap_or_default();
    (col, rec)
}

#[test]
fn a_hyphenated_combination_is_checked_for_each_drug() {
    let (col, rec) = convert("olafluo-hyphen", &POOR, "olanzapine-fluoxetine 6/25 mg\n");
    assert_eq!(
        col, "Poor Metabolizer (phenoconverted by fluoxetine)",
        "{rec}"
    );
    assert!(!rec.contains("Not in the inhibitor table"), "{rec}");
    let (col, rec) = convert("nalbup-hyphen", &NORMAL, "Naltrexone-Bupropion 8/90 mg\n");
    assert_eq!(
        col, "Poor Metabolizer (phenoconverted by bupropion)",
        "{rec}"
    );
    assert!(!rec.contains("Not in the inhibitor table"), "{rec}");
    // The second drug of a hyphenated combination is on the list for the
    // drug contraindications too.
    let want = "  WARNING: valproic acid -- POLG chr15:89300000 C>T, genotype 0/1, ClinVar Likely_pathogenic; ON THE MEDICATION LIST.";
    let rec = contra("contra-hyphen", "lamotrigine-valproate 100/500 mg\n");
    assert!(rec.lines().any(|l| l == want), "{rec}");
}

#[test]
fn a_hyphenated_drug_name_of_the_table_still_matches_whole() {
    let (col, rec) = convert_with("whole", &["co-trimoxazole"], "Co-trimoxazole 960 mg\n");
    assert_eq!(
        col, "Poor Metabolizer (phenoconverted by co-trimoxazole)",
        "{rec}"
    );
    // A control, green before and after hyphen parts were added: the
    // whole name matches, and its parts add nothing.
    assert!(
        rec.contains(
            "WARNING: CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by co-trimoxazole), activity score adjusted to 0."
        ) && !rec.contains("Not in the inhibitor table"),
        "{rec}"
    );
}

#[test]
fn a_hyphen_part_gives_no_false_hit() {
    // With the shipped table none of these names an inhibitor, whole or by
    // its parts, so each line stays unchecked.
    for line in [
        "co-trimoxazole 960 mg",
        "L-dopa 100 mg",
        "L 5 mg",
        "5-HTP 100 mg",
    ] {
        let (col, rec) = convert("parts", &NORMAL, &format!("{line}\n"));
        assert_eq!(col, "-", "{line}: {rec}");
        assert!(
            rec.contains(&format!("Not in the inhibitor table: {line}.")),
            "{line}: {rec}"
        );
    }
    // A prefix, a lone letter and a number are never drugs: a table that
    // lists them as names still gives no hit for these lines.
    for line in ["co-trimoxazole 960 mg", "L-dopa 100 mg", "5-HTP 100 mg"] {
        let (col, rec) = convert_with("short-parts", &["co", "l", "5"], &format!("{line}\n"));
        assert_eq!(col, "-", "{line}: {rec}");
    }
}

/// A summary whose header cannot be read gives no call, and every gene it
/// names stays unresolved. The genes are the cells under the column the
/// header calls `Gene`, wherever it stands: with the status column named
/// twice and `Gene` in second place, the first cell of a row is a
/// diplotype, not a gene. A header with no status column that is no
/// earlier layout (the name is blank or misspelled) is such a header too,
/// so a `failed` row under it is no call. A gene written in lower case is
/// the gene: its rows are compared with those in upper case, and a single
/// row is the gene's call.
#[test]
fn a_pypgx_table_with_a_damaged_header_or_a_gene_in_lower_case_is_read_by_one_rule() {
    let state = |name: &str, table: &str| {
        let (rec, comp) = compared(name, table);
        (
            row(&comp, "CYP2D6").map(|r| r[3].clone()),
            rec.contains("pypgx (step 32) called"),
            row(&comp, "CYP2C9").map(|r| r[3].clone()),
        )
    };
    let unresolved = (None, false, Some("unresolved".to_owned()));
    // `Gene` is the second column and `Status` is named twice.
    let table = "Diplotype\tGene\tPhenotype\tCNV_call\tSource\tStatus\tStatus\n\
                 *4/*4\tCYP2D6\tPoor Metabolizer\tNormal\tbam\tcalled\tcalled\n\
                 *1/*1\tCYP2C9\tNormal Metabolizer\t.\tvcf\tcalled\tcalled\n";
    assert_eq!(state("gene-second", table), unresolved);
    // No status column, and no earlier layout.
    for (name, status_head) in [("blank", ""), ("misspelled", "Statu")] {
        let table = format!(
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t{status_head}\tDefining_variants\tMin_GQ\n\
             CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tbam\tfailed\t1/1\t50\n\
             CYP2C9\t*1/*1\tNormal Metabolizer\t.\tvcf\tcalled\tnone\t60\n"
        );
        assert_eq!(
            state(&format!("status-{name}"), &table),
            unresolved,
            "{name}"
        );
    }
    // One gene under two spellings: rows that differ, in either order.
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\n";
    let d6 = "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tbam\tcalled\t1/1\t50\n";
    let c9 = |gene: &str, gq: &str| {
        format!("{gene}\t*1/*1\tNormal Metabolizer\t.\tvcf\tcalled\tnone\t{gq}\n")
    };
    for (name, rows) in [
        (
            "lower-first",
            format!("{}{}", c9("cyp2c9", "60"), c9("CYP2C9", "10")),
        ),
        (
            "upper-first",
            format!("{}{}", c9("CYP2C9", "10"), c9("cyp2c9", "60")),
        ),
    ] {
        let got = state(&format!("case-{name}"), &format!("{head}{d6}{rows}"));
        assert_eq!(got.2.as_deref(), Some("unresolved"), "{name}");
    }
    // The control: each gene once, in lower case.
    let table = format!(
        "{head}{}{}",
        d6.replace("CYP2D6", "cyp2d6"),
        c9("cyp2c9", "60")
    );
    assert_eq!(
        state("case-control", &table),
        (Some("pypgx only".to_owned()), true, Some("Yes".to_owned()))
    );
}

/// Two rows of a gene that are the same but for the case of the gene's
/// name, or the spaces around it, are one row: the name is why they are
/// rows of one gene, so it cannot make them differ. The comparison reads
/// the call, in either order. The control is rows of the two spellings
/// that differ in another cell.
#[test]
fn rows_of_one_gene_that_differ_only_in_the_case_of_its_name_are_one_call() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\n";
    let d6 =
        |gene: &str| format!("{gene}\t*4/*4\tPoor Metabolizer\tNormal\tbam\tcalled\t1/1\t50\n");
    let c9 = |gene: &str, gq: &str| {
        format!("{gene}\t*1/*1\tNormal Metabolizer\t.\tvcf\tcalled\tnone\t{gq}\n")
    };
    let state = |name: &str, rows: String| {
        let (rec, comp) = compared(name, &format!("{head}{rows}"));
        (
            row(&comp, "CYP2D6").map(|r| r[3].clone()),
            rec.contains("pypgx (step 32) called"),
            row(&comp, "CYP2C9").map(|r| r[3].clone()),
        )
    };
    let called = (Some("pypgx only".to_owned()), true, Some("Yes".to_owned()));
    for (name, rows) in [
        (
            "lower-first",
            format!(
                "{}{}{}{}",
                d6("cyp2d6"),
                d6("CYP2D6"),
                c9("cyp2c9", "60"),
                c9("CYP2C9", "60")
            ),
        ),
        (
            "lower-last",
            format!(
                "{}{}{}{}",
                d6("CYP2D6"),
                d6(" cyp2d6 "),
                c9("CYP2C9", "60"),
                c9("Cyp2c9", "60")
            ),
        ),
    ] {
        assert_eq!(state(&format!("same-{name}"), rows), called, "{name}");
    }
    let differ = format!(
        "{}{}{}",
        d6("CYP2D6"),
        c9("cyp2c9", "60"),
        c9("CYP2C9", "10")
    );
    assert_eq!(
        state("same-control", differ).2.as_deref(),
        Some("unresolved")
    );
}

/// A CYP2D6 diplotype of pypgx is a call only as a diplotype of star
/// alleles, by the rule step 36 passes a result on with. A row with
/// another text (`*4/*?`, `4/4`, a copy count of 0) is no call of pypgx:
/// a gene PharmCAT could not call gets no `pypgx only` row and no warning.
/// The controls are the forms pypgx writes, a tandem and a duplication
/// among them.
#[test]
fn a_cyp2d6_row_of_pypgx_that_is_no_star_diplotype_is_no_pypgx_call() {
    let mut called = Vec::new();
    for (n, diplotype) in [
        "*4/*?",
        "*4/*Unknown",
        "*4/*4|*5",
        "4/4",
        "*4/*4x0",
        "*4/*4x00",
    ]
    .iter()
    .enumerate()
    {
        let (rec, comp) = pypgx_run(&format!("no-star-{n}"), diplotype, "*1/*1");
        if row(&comp, "CYP2D6").is_some() || rec.contains("pypgx (step 32) called") {
            called.push(format!("{diplotype}: {:?}", row(&comp, "CYP2D6")));
        }
    }
    assert!(called.is_empty(), "{called:#?}");
    for (n, diplotype) in ["*4/*4", "*36+*10/*4", "*1/*2x2", "*1x≥3/*4", "*2/ *1"]
        .iter()
        .enumerate()
    {
        let (rec, comp) = pypgx_run(&format!("star-{n}"), diplotype, "*1/*1");
        assert_eq!(
            row(&comp, "CYP2D6").map(|r| r[3].as_str()),
            Some("pypgx only"),
            "{diplotype}"
        );
        assert!(rec.contains("pypgx (step 32) called"), "{diplotype}: {rec}");
    }
}
