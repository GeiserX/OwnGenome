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
        r#""{name}": {{"sourceDiplotypes": [{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}}, "label": "{a1}/{a2}", "phenotypes": ["{phenotype}"]{score}}}], "relatedDrugs": [{{"name": "codeine"}}]}}"#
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
    let s = Scratch::new(name);
    let rep = report(&[
        gene("CYP2D6", "Unknown", "Unknown", "No Result", None),
        gene("CYP2C9", "*1", "*1", "Normal Metabolizer", None),
    ]);
    let pg = s.put(
        "pypgx.tsv",
        &format!(
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2D6\t{cyp2d6}\tPoor Metabolizer\t.\tbam\nCYP2C9\t{cyp2c9}\tIndeterminate\t.\tvcf\n"
        ),
    );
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

/// A pypgx call whose defining variant step 32 found not carried, not
/// passing or of low quality, or that step 32 never checked against the
/// VCF, is not confirmed: the WARNING line itself says so, since the
/// summary (og summary collect) keeps only the `WARNING:` lines of the
/// recommendations. A call with passing evidence is not qualified.
#[test]
fn a_pypgx_call_on_weak_defining_variants_is_qualified() {
    let s = Scratch::new("weak-evidence");
    let rep = report(&[gene("CYP2C9", "Unknown", "Unknown", "No Result", None)]);
    let not_checked =
        "not checked against the VCF: the pypgx summary has no Defining_filter or Quality column";
    let row = |variants: &str, filter: &str, quality: &str| {
        format!(
            "Gene\tDiplotype\tPhenotype\tDefining_variants\tDefining_filter\tQuality\n\
             CYP2C9\t*1/*3\tIntermediate Metabolizer\t{variants}\t{filter}\t{quality}\n"
        )
    };
    for (table, weak) in [
        (
            row("0/1 in the VCF", "not in the VCF: chr10:94981296 A>C", "ok"),
            Some("not in the VCF: chr10:94981296 A>C"),
        ),
        (
            row(
                "1/1 in the VCF",
                "not PASS: chr10:94981296 A>C sample FT LowGQ",
                "ok",
            ),
            Some("not PASS: chr10:94981296 A>C sample FT LowGQ"),
        ),
        (
            row("1/1 in the VCF", "PASS", "low-confidence: check the reads"),
            Some("low-confidence: check the reads"),
        ),
        (
            row("not looked up", "N/A", "N/A"),
            Some("not checked against the VCF: step 32 did not look up the defining variants"),
        ),
        // A saved summary from before step 32 wrote its evidence columns.
        (
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\n\
             CYP2C9\t*1/*3\tIntermediate Metabolizer\t.\tVCF\n"
                .to_owned(),
            Some(not_checked),
        ),
        (row("1/1 in the VCF", "PASS", "ok"), None),
    ] {
        let pg = s.put("pypgx.tsv", &table);
        let (rc, rec, _, _) = run(&s, &rep, &["--pypgx", &pg]);
        assert_eq!(rc, 0, "{rec}");
        // og summary collect's rule: the text after `WARNING:` of each
        // line that starts with it.
        let warnings: Vec<&str> = rec
            .lines()
            .filter_map(|l| l.trim().strip_prefix("WARNING:"))
            .map(str::trim)
            .filter(|w| w.contains("CYP2C9"))
            .collect();
        assert_eq!(warnings.len(), 1, "{rec}");
        let w = warnings[0];
        assert!(
            w.starts_with("PharmCAT has no result for CYP2C9, but pypgx (step 32) called *1/*3"),
            "{w}"
        );
        match weak {
            Some(why) => assert!(
                w.contains(&format!(
                    "The VCF does not confirm pypgx's call ({why}): it may be wrong. Confirm it before you act on it."
                )),
                "{table}: {w}"
            ),
            None => assert!(!rec.contains("does not confirm"), "{rec}"),
        }
    }
}

/// The comparison og pgx cpic-report writes when PharmCAT and pypgx both
/// call CYP2C9 *1/*3 but step 32 found the defining genotype's FT failed,
/// beside a confirmed CYP2C19 match (og-summary's and og-render's tests
/// read it).
const WEAK_COMPARISON: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../../tests/fixtures/pgx/comparison_weak_pypgx.tsv"
);

/// A failed sample FT on the variant pypgx's call rests on: the same
/// diplotype from PharmCAT is not agreement, so the row is `unresolved`
/// with step 32's evidence beside it, not `Yes`. A confirmed call stays
/// `Yes` with no evidence.
#[test]
fn a_matching_call_on_a_failed_genotype_is_not_counted_as_agreement() {
    let s = Scratch::new("weak-match");
    let rep = report(&[
        gene("CYP2C9", "*1", "*3", "Intermediate Metabolizer", None),
        gene("CYP2C19", "*1", "*2", "Intermediate Metabolizer", None),
    ]);
    let pg = s.put(
        "pypgx.tsv",
        "Gene\tDiplotype\tPhenotype\tDefining_variants\tDefining_filter\tQuality\n\
         CYP2C9\t*1/*3\tIntermediate Metabolizer\t0/1 in the VCF\tnot PASS: chr10:94981296 A>C sample FT LowGQ\tok\n\
         CYP2C19\t*1/*2\tIntermediate Metabolizer\t0/1 in the VCF\tPASS\tok\n",
    );
    let comp = s.0.join("comparison.tsv").to_string_lossy().into_owned();
    let (rc, rec, _, rows) = run(&s, &rep, &["--pypgx", &pg, "--comparison", &comp]);
    assert_eq!(rc, 0, "{rec}");
    assert_eq!(
        s.read("comparison.tsv"),
        fs::read_to_string(WEAK_COMPARISON).unwrap()
    );
    let c9 = row(&rows, "CYP2C9").expect("CYP2C9 row");
    assert_eq!(c9[3], "unresolved", "{c9:?}");
    assert_eq!(c9[7], "not PASS: chr10:94981296 A>C sample FT LowGQ");
    let c19 = row(&rows, "CYP2C19").expect("CYP2C19 row");
    assert_eq!((c19[3].as_str(), c19[7].as_str()), ("Yes", ""));
}

/// A normal pypgx call the VCF does not confirm, for a gene PharmCAT could
/// not call, is a WARNING that says so, not the reassuring NOTE a
/// confirmed normal call gets.
#[test]
fn a_weak_normal_only_call_is_a_warning_with_its_evidence() {
    let s = Scratch::new("weak-normal");
    let rep = report(&[gene("CYP2C9", "Unknown", "Unknown", "No Result", None)]);
    let table = |filter: &str| {
        format!(
            "Gene\tDiplotype\tPhenotype\tDefining_variants\tDefining_filter\tQuality\n\
             CYP2C9\t*1/*1\tNormal Metabolizer\tnone\t{filter}\tlow-confidence: check the reads\n"
        )
    };
    let pg = s.put("pypgx.tsv", &table("PASS"));
    let (rc, rec, _, _) = run(&s, &rep, &["--pypgx", &pg]);
    assert_eq!(rc, 0, "{rec}");
    assert!(
        rec.contains("WARNING: PharmCAT has no result for CYP2C9; pypgx (step 32) called *1/*1 (Normal Metabolizer), but the VCF does not confirm pypgx's call (low-confidence: check the reads): it may be wrong. Confirm it before you act on it."),
        "{rec}"
    );
    assert!(
        !rec.contains("NOTE: PharmCAT has no result for CYP2C9"),
        "{rec}"
    );
    // Confirmed: the NOTE, no warning.
    let pg = s.put(
        "pypgx.tsv",
        &table("PASS").replace("low-confidence: check the reads", "ok"),
    );
    let (_, rec, _, _) = run(&s, &rep, &["--pypgx", &pg]);
    assert!(rec.contains("NOTE: PharmCAT has no result for CYP2C9; pypgx (step 32) called *1/*1 (Normal Metabolizer)."), "{rec}");
    assert!(
        !rec.contains("WARNING: PharmCAT has no result for CYP2C9"),
        "{rec}"
    );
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
        &row(&comparison, "CYP2C19").expect("both source calls are available for review")[..7],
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
        &c[1..7],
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
    // Step 32 confirmed pypgx's call: only PharmCAT's hold can unresolve it.
    let pg = s.put(
        "pypgx.tsv",
        "Gene\tDiplotype\tPhenotype\tDefining_variants\tDefining_filter\tQuality\n\
         CYP2C19\t*1/*2\tIntermediate Metabolizer\t0/1 in the VCF\tPASS\tok\n",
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
        "chrom\tpos\tref\talt\tgenotype\tclinvar_id\tgeneinfo\tclnsig\tclnrevstat\tgq\tdp\nchr15\t89300000\tC\tT\t0/1\t1\tPOLG:1\tLikely_pathogenic\tx\t60\t35\n",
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
