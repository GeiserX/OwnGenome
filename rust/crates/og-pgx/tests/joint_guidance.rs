//! A recommendation PharmCAT gives for several genes together (CPIC's
//! thiopurine rows are for a TPMT and a NUDT15 genotype, its amitriptyline
//! rows for CYP2C19 and CYP2D6) is released under every gene of the
//! combination or under none of them.
//!
//! The property: take a report that releases its combined recommendations,
//! then make one gene of the combination worse (drop its call, leave one of
//! its defining positions unread, give it two possible results, change or
//! remove its step 36 row). The recommendations `og pgx cpic-report` then
//! releases are a subset of the complete report's, and no combined
//! recommendation that names the degraded gene is released under any gene.
//! The order of the genes in the report changes nothing.
//!
//! The deliberate exception stays: a gene whose call already names a changed
//! function keeps the recommendations made for that gene alone when one of
//! its positions was not read.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use og_pgx::guidance::{Source, drug_guidance};
use pycompat::json::{Dump, Value, dumps, loads};

/// A scratch directory of one test: emptied when made, removed when dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pgx-joint-{name}"));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Step 36's consensus table as the step gives it to the verb.
enum Consensus<'a> {
    /// The report has no step 36 outside call: no `--consensus`.
    NotGiven,
    /// `--consensus` names a table that is not there.
    Missing,
    /// The table's rows (`Gene Result Outside_call`).
    Rows(&'a [(&'a str, &'a str, &'a str)]),
}

/// One run of `og pgx cpic-report`: the recommendations text.
fn recommendations(work: &Scratch, name: &str, data: &Value, consensus: &Consensus) -> String {
    let d = work.0.join(name);
    fs::create_dir_all(&d).unwrap();
    let p = |n: &str| d.join(n).to_string_lossy().into_owned();
    fs::write(p("report.json"), dumps(data, &Dump::default()).unwrap()).unwrap();
    let mut args: Vec<String> = ["cpic-report", "--sample", name, "--report"]
        .map(str::to_owned)
        .to_vec();
    args.extend([p("report.json"), "--outdir".to_owned(), p("")]);
    match consensus {
        Consensus::NotGiven => {}
        Consensus::Missing => args.extend(["--consensus".to_owned(), p("absent.tsv")]),
        Consensus::Rows(rows) => {
            let mut text = "Gene\tResult\tOutside_call\tReason\tEvidence\n".to_owned();
            for (gene, result, outside) in *rows {
                text.push_str(&format!("{gene}\t{result}\t{outside}\ttest\ttest\n"));
            }
            fs::write(p("consensus.tsv"), text).unwrap();
            args.extend(["--consensus".to_owned(), p("consensus.tsv")]);
        }
    }
    og_pgx::main(&args);
    fs::read_to_string(p(&format!("{name}_cpic_recommendations.txt")))
        .unwrap_or_else(|e| panic!("{name}: no recommendations text ({e})"))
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

/// A recommendation and the gene it stands under: the gene, then what
/// `Guidance::shown` tells recommendations apart by.
type Row = (String, String, String, String, String, String);

fn row(gene: &str, e: &og_pgx::guidance::Guidance) -> Row {
    let (drug, source, class, population, rec) = e.shown();
    (
        gene.to_owned(),
        drug.to_owned(),
        source.name().to_owned(),
        class.to_owned(),
        population.to_owned(),
        rec.to_owned(),
    )
}

/// The CPIC recommendations of the report that the text gives, under the
/// gene whose block prints them.
fn released(text: &str, data: &Value) -> BTreeSet<Row> {
    let mut out = BTreeSet::new();
    for (gene, entries) in drug_guidance(data) {
        let b = block(text, &gene);
        for e in entries
            .iter()
            .filter(|e| e.source == Source::Cpic && !e.rec.is_empty())
        {
            let head = format!("      - {} [CPIC", e.drug);
            let tail = format!(": {}", e.rec);
            if b.lines()
                .any(|l| l.starts_with(&head) && l.ends_with(&tail))
            {
                out.insert(row(&gene, e));
            }
        }
    }
    out
}

/// Every recommendation of the report made for `gene` together with another
/// gene, under each gene of the combination.
fn combined_with(data: &Value, gene: &str) -> BTreeSet<Row> {
    let mut out = BTreeSet::new();
    for (under, entries) in drug_guidance(data) {
        for e in entries.iter().filter(|e| !e.rec.is_empty()) {
            let names = e.co_genes.iter().any(|co| co.gene == gene);
            if names || (under == gene && !e.co_genes.is_empty()) {
                out.insert(row(&under, e));
            }
        }
    }
    out
}

/// The property, for one degraded copy of a report.
fn assert_degraded(
    what: &str,
    gene: &str,
    complete: &BTreeSet<Row>,
    degraded: &BTreeSet<Row>,
    data: &Value,
) {
    assert!(
        degraded.is_subset(complete),
        "{what}: the degraded report releases a recommendation the complete one does not: {:?}",
        degraded.difference(complete).collect::<Vec<_>>()
    );
    let combined = combined_with(data, gene);
    assert!(!combined.is_empty(), "{what}: the fixture names {gene}");
    assert!(
        degraded.is_disjoint(&combined),
        "{what}: a combined recommendation that names {gene} is still released: {:?}",
        degraded.intersection(&combined).collect::<Vec<_>>()
    );
}

#[derive(Clone, Copy, PartialEq)]
enum Nudt15 {
    Called,
    Dropped,
    TwoResults,
}

/// TPMT *1/*3A and NUDT15 *1/*2, both intermediate, with CPIC's azathioprine
/// recommendation for the two together and a thioguanine recommendation
/// for NUDT15 alone.
#[derive(Clone, Copy)]
struct Thiopurine {
    /// PharmCAT's call at each gene's defining position (`None`: not read).
    tpmt_site: Option<&'static str>,
    nudt15_site: Option<&'static str>,
    nudt15: Nudt15,
    /// NUDT15 before TPMT, in the genes and in the annotation.
    swapped: bool,
}

const COMPLETE: Thiopurine = Thiopurine {
    tpmt_site: Some("C/T"),
    nudt15_site: Some("C/C"),
    nudt15: Nudt15::Called,
    swapped: false,
};

const JOINT: &str = "Synthetic joint recommendation for TPMT intermediate and NUDT15 intermediate.";
const ALONE: &str = "Synthetic recommendation for NUDT15 intermediate alone.";

impl Thiopurine {
    fn report(self) -> Value {
        let call = |c: Option<&str>| c.map_or("null".to_owned(), |c| format!("\"{c}\""));
        let im = "Intermediate Metabolizer";
        let tpmt = format!(
            r#""TPMT": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                "allele1": {{"name": "*1"}}, "allele2": {{"name": "*3A"}},
                "label": "*1/*3A", "phenotypes": ["{im}"]}}],
                "variants": [{{"position": 2, "dbSnpId": "rs1800460", "call": {}, "alleles": ["*3A", "*3B"]}}]}}"#,
            call(self.tpmt_site)
        );
        let second = if self.nudt15 == Nudt15::TwoResults {
            r#", {"allele1": {"name": "*2"}, "allele2": {"name": "*3"},
                "label": "*2/*3", "phenotypes": ["Poor Metabolizer"]}"#
        } else {
            ""
        };
        let nudt15 = format!(
            r#""NUDT15": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                "allele1": {{"name": "*1"}}, "allele2": {{"name": "*2"}},
                "label": "*1/*2", "phenotypes": ["{im}"]}}{second}],
                "variants": [{{"position": 1, "dbSnpId": "rs116855232", "call": {}, "alleles": ["*3"]}}]}}"#,
            call(self.nudt15_site)
        );
        let mut genes = vec![tpmt];
        if self.nudt15 != Nudt15::Dropped {
            genes.push(nudt15);
        }
        let mut phenotypes = [format!(r#""TPMT": "{im}""#), format!(r#""NUDT15": "{im}""#)];
        let mut diplotypes = [
            r#"{"gene": "TPMT", "label": "*1/*3A"}"#,
            r#"{"gene": "NUDT15", "label": "*1/*2"}"#,
        ];
        if self.swapped {
            genes.reverse();
            phenotypes.reverse();
            diplotypes.reverse();
        }
        let text = format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{{}}},
            "drugs": {{"CPIC Guideline Annotation": {{
                "azathioprine": {{"name": "azathioprine", "guidelines": [{{"annotations": [{{
                    "classification": "Strong", "drugRecommendation": "{JOINT}",
                    "phenotypes": {{{}}},
                    "genotypes": [{{"diplotypes": [{}]}}]}}]}}]}},
                "thioguanine": {{"name": "thioguanine", "guidelines": [{{"annotations": [{{
                    "classification": "Strong", "drugRecommendation": "{ALONE}",
                    "phenotypes": {{"NUDT15": "{im}"}},
                    "genotypes": [{{"diplotypes": [{{"gene": "NUDT15", "label": "*1/*2"}}]}}]}}]}}]}}
            }}}}}}"#,
            genes.join(",\n"),
            phenotypes.join(", "),
            diplotypes.join(", "),
        );
        loads(&text).unwrap()
    }
}

#[test]
fn a_degraded_thiopurine_report_releases_no_combined_recommendation() {
    let work = Scratch::new("thiopurine");
    let run = |name: &str, t: Thiopurine| {
        let data = t.report();
        let text = recommendations(&work, name, &data, &Consensus::NotGiven);
        (released(&text, &data), data)
    };
    let (complete, _) = run("COMPLETE", COMPLETE);
    let s = |x: &str| x.to_owned();
    let cpic = |gene: &str, drug: &str, rec: &str| {
        (s(gene), s(drug), s("CPIC"), s("Strong"), s(""), s(rec))
    };
    let alone = cpic("NUDT15", "thioguanine", ALONE);
    assert_eq!(
        complete,
        BTreeSet::from([
            cpic("TPMT", "azathioprine", JOINT),
            cpic("NUDT15", "azathioprine", JOINT),
            alone.clone(),
        ]),
        "the complete report releases the combined recommendation under both genes"
    );
    let faults = [
        (
            "NUDT15DROPPED",
            "NUDT15",
            Thiopurine {
                nudt15: Nudt15::Dropped,
                ..COMPLETE
            },
            None,
        ),
        // NUDT15 *1/*2 with its *3 position not read may be *2/*3: the
        // recommendation for the pair is held under both genes, and the one
        // for NUDT15 alone stays (the call already names a changed function).
        (
            "NUDT15UNREAD",
            "NUDT15",
            Thiopurine {
                nudt15_site: None,
                ..COMPLETE
            },
            Some(&alone),
        ),
        (
            "TPMTUNREAD",
            "TPMT",
            Thiopurine {
                tpmt_site: None,
                ..COMPLETE
            },
            Some(&alone),
        ),
        (
            "NUDT15TWORESULTS",
            "NUDT15",
            Thiopurine {
                nudt15: Nudt15::TwoResults,
                ..COMPLETE
            },
            None,
        ),
    ];
    for (name, gene, fault, kept) in faults {
        let (degraded, data) = run(name, fault);
        assert_degraded(name, gene, &complete, &degraded, &data);
        assert_eq!(
            degraded,
            kept.into_iter().cloned().collect(),
            "{name}: what stays released"
        );
        // The same fault with the genes in the other order.
        let name = format!("{name}SWAPPED");
        let (swapped, data) = run(
            &name,
            Thiopurine {
                swapped: true,
                ..fault
            },
        );
        assert_degraded(&name, gene, &complete, &swapped, &data);
        assert_eq!(swapped, degraded, "{name}: the order of the genes");
    }
    let (swapped, _) = run(
        "COMPLETESWAPPED",
        Thiopurine {
            swapped: true,
            ..COMPLETE
        },
    );
    assert_eq!(swapped, complete, "the order of the genes changes nothing");
}

/// CYP2C19 *2/*2 with CYP2D6 *4/*4 as a step 36 outside call, both poor
/// metabolizers, and CPIC's amitriptyline recommendation for the two
/// together. `cyp2d6` leaves the CYP2D6 gene out when false.
fn amitriptyline(cyp2d6: bool, swapped: bool) -> Value {
    let pm = "Poor Metabolizer";
    let c19 = format!(
        r#""CYP2C19": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
            "allele1": {{"name": "*2"}}, "allele2": {{"name": "*2"}},
            "label": "*2/*2", "phenotypes": ["{pm}"]}}]}}"#
    );
    let d6 = format!(
        r#""CYP2D6": {{"callSource": "OUTSIDE", "sourceDiplotypes": [{{
            "allele1": {{"name": "*4"}}, "allele2": {{"name": "*4"}},
            "label": "*4/*4", "phenotypes": ["{pm}"]}}]}}"#
    );
    let mut genes = vec![c19];
    if cyp2d6 {
        genes.push(d6);
    }
    let mut phenotypes = [
        format!(r#""CYP2C19": "{pm}""#),
        format!(r#""CYP2D6": "{pm}""#),
    ];
    let mut diplotypes = [
        r#"{"gene": "CYP2C19", "label": "*2/*2"}"#,
        r#"{"gene": "CYP2D6", "label": "*4/*4"}"#,
    ];
    if swapped {
        genes.reverse();
        phenotypes.reverse();
        diplotypes.reverse();
    }
    let text = format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{{}}},
        "drugs": {{"CPIC Guideline Annotation": {{
            "amitriptyline": {{"name": "amitriptyline", "guidelines": [{{"annotations": [{{
                "classification": "Optional",
                "drugRecommendation": "Synthetic joint recommendation for CYP2C19 poor and CYP2D6 poor.",
                "phenotypes": {{{}}},
                "genotypes": [{{"diplotypes": [{}]}}]}}]}}]}}
        }}}}}}"#,
        genes.join(",\n"),
        phenotypes.join(", "),
        diplotypes.join(", "),
    );
    loads(&text).unwrap()
}

#[test]
fn a_degraded_amitriptyline_report_releases_no_combined_recommendation() {
    let work = Scratch::new("amitriptyline");
    let passed = [("CYP2D6", "*4/*4", "yes")];
    let run = |name: &str, data: &Value, consensus: &Consensus| {
        released(&recommendations(&work, name, data, consensus), data)
    };
    let data = amitriptyline(true, false);
    let complete = run("COMPLETE", &data, &Consensus::Rows(&passed));
    assert_eq!(
        complete.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(),
        ["CYP2C19", "CYP2D6"],
        "the complete report releases the combined recommendation under both genes: {complete:?}"
    );
    let withheld = [("CYP2D6", "indeterminate", "no")];
    let another = [("CYP2D6", "*1/*4", "yes")];
    let no_row = [("HLA-B", "*07:02/*08:01", "yes")];
    // Rows of one gene that disagree confirm nothing, in either order.
    let passed_then_withheld = [passed[0], withheld[0]];
    let withheld_then_passed = [withheld[0], passed[0]];
    let two_passed = [passed[0], another[0]];
    let two_passed_reversed = [another[0], passed[0]];
    let faults = [
        ("WITHHELD", Consensus::Rows(&withheld)),
        ("ANOTHERCALL", Consensus::Rows(&another)),
        ("NOROW", Consensus::Rows(&no_row)),
        ("NOTABLE", Consensus::Missing),
        // The gene is in the report as an outside call and the verb gets no
        // table: nothing confirms the call.
        ("NOTGIVEN", Consensus::NotGiven),
        ("PASSEDTHENWITHHELD", Consensus::Rows(&passed_then_withheld)),
        ("WITHHELDTHENPASSED", Consensus::Rows(&withheld_then_passed)),
        ("TWOPASSED", Consensus::Rows(&two_passed)),
        ("TWOPASSEDREVERSED", Consensus::Rows(&two_passed_reversed)),
    ];
    for (name, consensus) in &faults {
        for swapped in [false, true] {
            let name = format!("{name}{}", if swapped { "SWAPPED" } else { "" });
            let data = amitriptyline(true, swapped);
            let degraded = run(&name, &data, consensus);
            assert_degraded(&name, "CYP2D6", &complete, &degraded, &data);
        }
    }
    let dropped = amitriptyline(false, false);
    let degraded = run("DROPPED", &dropped, &Consensus::NotGiven);
    assert_degraded("DROPPED", "CYP2D6", &complete, &degraded, &dropped);
    let swapped = amitriptyline(true, true);
    assert_eq!(
        run("COMPLETESWAPPED", &swapped, &Consensus::Rows(&passed)),
        complete,
        "the order of the genes changes nothing"
    );
}

/// One gene of a joint recommendation, called with a result that names a
/// changed function, so that the text gives the gene a drug list.
#[derive(Clone, Copy)]
struct Side {
    gene: &'static str,
    /// The diplotype the recommendations are for, and its phenotype.
    label: &'static str,
    phenotype: &'static str,
    /// Another diplotype of the gene, with another phenotype.
    other: (&'static str, &'static str),
    /// A gene whose call step 36 hands to PharmCAT.
    outside: bool,
}

const fn side(
    gene: &'static str,
    label: &'static str,
    phenotype: &'static str,
    other: (&'static str, &'static str),
) -> Side {
    Side {
        gene,
        label,
        phenotype,
        other,
        outside: false,
    }
}

const fn handed_over(
    gene: &'static str,
    label: &'static str,
    phenotype: &'static str,
    other: (&'static str, &'static str),
) -> Side {
    Side {
        gene,
        label,
        phenotype,
        other,
        outside: true,
    }
}

const CPIC: &str = "CPIC Guideline Annotation";
const FDA: &str = "FDA Label Annotation";
const IM: &str = "Intermediate Metabolizer";
const PM: &str = "Poor Metabolizer";
const MHS: &str = "Malignant Hyperthermia Susceptibility";

const CYP2C9: Side = side("CYP2C9", "*1/*3", IM, ("*3/*3", PM));
const SLCO1B1: Side = side(
    "SLCO1B1",
    "*1/*5",
    "Decreased Function",
    ("*5/*5", "Poor Function"),
);

/// Every pair of genes the checked-in PharmCAT reports give a joint
/// recommendation for, each with a drug and the source the reports have it
/// under, and last the HLA-A with HLA-B pair of CPIC's carbamazepine rows,
/// which the checked-in reports hold only without an HLA-A result.
/// [`the_pairs_are_those_of_the_checked_in_reports`] keeps the list whole.
const PAIRS: [(&str, &str, Side, Side); 9] = [
    (
        "amitriptyline",
        CPIC,
        side("CYP2C19", "*2/*2", PM, ("*1/*2", IM)),
        handed_over("CYP2D6", "*4/*4", PM, ("*1/*4", IM)),
    ),
    (
        "azathioprine",
        CPIC,
        side("NUDT15", "*1/*2", IM, ("*2/*3", PM)),
        side("TPMT", "*1/*3A", IM, ("*3A/*3A", PM)),
    ),
    (
        "desflurane",
        CPIC,
        side(
            "CACNA1S",
            "Reference/c.520C>T",
            MHS,
            ("Reference/Reference", "Uncertain Susceptibility"),
        ),
        side(
            "RYR1",
            "Reference/c.1840C>T",
            MHS,
            ("Reference/Reference", "Uncertain Susceptibility"),
        ),
    ),
    ("fluvastatin", CPIC, CYP2C9, SLCO1B1),
    (
        "phenytoin",
        CPIC,
        CYP2C9,
        handed_over(
            "HLA-B",
            "*15:02/*57:01",
            "*15:02 positive",
            ("*07:02/*08:01", "*15:02 negative"),
        ),
    ),
    (
        "rosuvastatin",
        CPIC,
        side(
            "ABCG2",
            "rs2231142 reference (G)/rs2231142 variant (T)",
            "Decreased Function",
            (
                "rs2231142 variant (T)/rs2231142 variant (T)",
                "Poor Function",
            ),
        ),
        SLCO1B1,
    ),
    (
        "sertraline",
        CPIC,
        side("CYP2B6", "*1/*6", IM, ("*6/*6", PM)),
        side("CYP2C19", "*1/*2", IM, ("*2/*2", PM)),
    ),
    (
        "warfarin",
        FDA,
        CYP2C9,
        side(
            "VKORC1",
            "rs9923231 reference (C)/rs9923231 variant (T)",
            "-1639 AG",
            ("rs9923231 variant (T)/rs9923231 variant (T)", "-1639 AA"),
        ),
    ),
    (
        "carbamazepine",
        CPIC,
        handed_over(
            "HLA-A",
            "*31:01/*02:01",
            "*31:01 positive",
            ("*02:01/*03:01", "*31:01 negative"),
        ),
        handed_over(
            "HLA-B",
            "*15:02/*07:02",
            "*15:02 positive",
            ("*07:02/*08:01", "*15:02 negative"),
        ),
    ),
];

/// What is wrong with one gene of a pair, in PharmCAT's report.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Fault {
    /// The gene is not in the report.
    Dropped,
    /// PharmCAT gives the gene no result.
    NoResult,
    /// A position that defines an allele was not read.
    Unread,
    /// Two possible diplotypes with different phenotypes.
    TwoResults,
    /// The call is another diplotype than the recommendations are for.
    AnotherGenotype,
    /// The joint annotation lists the gene's diplotype with another
    /// diplotype of the other gene, and the other gene's diplotype in a
    /// genotype that leaves the gene out.
    PartialGenotype,
    /// The joint annotation's genotype names the gene with no result.
    UnknownGenotype,
    /// The report holds a second entry of the gene that differs from the
    /// first: PharmCAT's own call beside the outside call of a gene handed
    /// over, another diplotype for any other gene.
    TwoEntries,
    /// The same two entries, the second one first.
    TwoEntriesReversed,
    /// The joint annotation depends on the gene (it has an implication for
    /// it) and gives no genotype and no phenotype of it.
    UncheckableDependency,
    /// The joint annotation has an implication for the gene, and names it
    /// in no genotype and in no phenotype (the key is not there).
    OmittedDependency,
    /// The same annotation, and PharmCAT gives the gene no result.
    OmittedDependencyNoResult,
    /// The report holds a second entry of the gene with an empty diplotype
    /// list: the gene has no call there.
    EmptyEntry,
    /// The same two entries, the empty one first.
    EmptyEntryReversed,
    /// The same, with `null` for the empty entry's diplotype list.
    NullEntry,
    /// The same two entries, the `null` one first.
    NullEntryReversed,
    /// The report names the gene a second time with `null` in place of an
    /// entry: the gene is named there with no result.
    NamedNull,
    /// The same, the `null` first.
    NamedNullReversed,
    /// The second entry, with an empty diplotype list, names the gene with
    /// spaces around it.
    SpacedEmptyEntry,
    /// The same two entries, the empty one first.
    SpacedEmptyEntryReversed,
    /// The second entry names the gene with spaces around it and holds no
    /// diplotype list, but another object (`metadata`), as a guidance
    /// source of the 2.x layout does.
    NestedEmptyEntry,
    /// The same two entries, the one with no result first.
    NestedEmptyEntryReversed,
    /// Not a fault: no genotype of the joint annotation names the gene, so
    /// only the annotation's phenotype speaks for it.
    PhenotypeOnly,
}

impl Fault {
    /// PharmCAT gives the gene no result.
    fn no_result(self) -> bool {
        matches!(self, Fault::NoResult | Fault::OmittedDependencyNoResult)
    }

    /// The joint annotation has an implication for the gene and nothing to
    /// check the gene's call against.
    fn implied_only(self) -> bool {
        matches!(
            self,
            Fault::UncheckableDependency
                | Fault::OmittedDependency
                | Fault::OmittedDependencyNoResult
        )
    }

    /// The second entry of the gene comes before the first.
    fn second_first(self) -> bool {
        matches!(
            self,
            Fault::TwoEntriesReversed
                | Fault::EmptyEntryReversed
                | Fault::NullEntryReversed
                | Fault::NamedNullReversed
                | Fault::SpacedEmptyEntryReversed
                | Fault::NestedEmptyEntryReversed
        )
    }
}

/// What step 36's table says of one gene handed to PharmCAT.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Table {
    Withheld,
    AnotherCall,
    NoRow,
    PassedThenWithheld,
    WithheldThenPassed,
    /// The withheld row names the gene with a space after it.
    PassedThenWithheldSpaced,
    WithheldSpacedThenPassed,
    TwoPassed,
    TwoPassedReversed,
    /// `--consensus` names a table that is not there.
    Missing,
    /// No `--consensus`.
    NotGiven,
}

/// One report of a pair: the complete one, or one with a fault at a gene.
#[derive(Clone, Copy)]
struct Case {
    drug: &'static str,
    source: &'static str,
    sides: [Side; 2],
    fault: Option<(usize, Fault)>,
    table: Option<(usize, Table)>,
    /// What the report writes as the `callSource` of one gene, in place of
    /// `MATCHER` or `OUTSIDE`; an empty text leaves the key out.
    call_source: Option<(usize, &'static str)>,
    /// The second gene before the first, in the genes and in the annotation.
    swapped: bool,
}

fn joint_words(c: &Case) -> String {
    format!(
        "Synthetic joint recommendation for {} and {}.",
        c.sides[0].gene, c.sides[1].gene
    )
}

fn alone_words(s: &Side) -> String {
    format!("Synthetic recommendation for {} alone.", s.gene)
}

fn alone_drug(s: &Side) -> String {
    format!("only{}", s.gene.to_lowercase().replace('-', ""))
}

impl Case {
    fn fault_of(&self, i: usize) -> Option<Fault> {
        self.fault.filter(|(at, _)| *at == i).map(|(_, f)| f)
    }

    fn gene(&self, i: usize) -> Option<String> {
        let s = &self.sides[i];
        let fault = self.fault_of(i);
        if fault == Some(Fault::Dropped) {
            return None;
        }
        let dip = |label: &str, phenotype: &str| {
            let (a1, a2) = label.split_once('/').unwrap();
            format!(
                r#"{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}},
                    "label": "{label}", "phenotypes": ["{phenotype}"]}}"#
            )
        };
        let dips = match fault {
            Some(f) if f.no_result() => r#"{"allele1": {"name": "Unknown"},
                "allele2": {"name": "Unknown"}, "label": "Unknown/Unknown", "phenotypes": []}"#
                .to_owned(),
            Some(Fault::TwoResults) => {
                format!(
                    "{}, {}",
                    dip(s.label, s.phenotype),
                    dip(s.other.0, s.other.1)
                )
            }
            Some(Fault::AnotherGenotype) => dip(s.other.0, s.other.1),
            _ => dip(s.label, s.phenotype),
        };
        let source = match (fault, s.outside) {
            (Some(f), _) if f.no_result() => "NONE",
            (_, true) => "OUTSIDE",
            (_, false) => "MATCHER",
        };
        let source = match self.call_source.filter(|(at, _)| *at == i) {
            Some((_, text)) => text,
            None => source,
        };
        let source = if source.is_empty() {
            String::new()
        } else {
            format!(r#""callSource": "{source}", "#)
        };
        let variants = if fault == Some(Fault::Unread) {
            r#", "variants": [{"position": 7, "dbSnpId": "rs7", "call": null, "alleles": ["*99"]}]"#
        } else {
            ""
        };
        Some(format!(
            r#""{}": {{{source}"sourceDiplotypes": [{dips}]{variants}}}"#,
            s.gene
        ))
    }

    /// A second entry of the faulted gene, in a section of its own (the
    /// layout that lists the genes of each guidance source): PharmCAT's own
    /// call of the same diplotype beside an outside call, another diplotype
    /// for any other gene.
    fn second_entry(&self) -> Option<String> {
        let (x, fault) = self.fault?;
        let s = &self.sides[x];
        // The name and the value of a second entry that gives no result.
        let spaced = format!(" {} ", s.gene);
        let nested = format!(
            r#"{{"geneSymbol": "{}", "callSource": "NONE", "metadata": {{}}}}"#,
            s.gene
        );
        let empty = match fault {
            Fault::TwoEntries | Fault::TwoEntriesReversed => None,
            Fault::EmptyEntry | Fault::EmptyEntryReversed => {
                Some((s.gene, r#"{"callSource": "NONE", "sourceDiplotypes": []}"#))
            }
            Fault::NullEntry | Fault::NullEntryReversed => Some((
                s.gene,
                r#"{"callSource": "NONE", "sourceDiplotypes": null}"#,
            )),
            Fault::NamedNull | Fault::NamedNullReversed => Some((s.gene, "null")),
            Fault::SpacedEmptyEntry | Fault::SpacedEmptyEntryReversed => Some((
                spaced.as_str(),
                r#"{"callSource": "NONE", "sourceDiplotypes": []}"#,
            )),
            Fault::NestedEmptyEntry | Fault::NestedEmptyEntryReversed => {
                Some((spaced.as_str(), nested.as_str()))
            }
            _ => return None,
        };
        if let Some((name, value)) = empty {
            return Some(format!(r#""DPWG": {{"{name}": {value}}}"#));
        }
        let (label, phenotype) = if s.outside {
            (s.label, s.phenotype)
        } else {
            s.other
        };
        let (a1, a2) = label.split_once('/').unwrap();
        Some(format!(
            r#""DPWG": {{"{}": {{"callSource": "MATCHER", "sourceDiplotypes": [{{
                "allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}},
                "label": "{label}", "phenotypes": ["{phenotype}"]}}]}}}}"#,
            s.gene
        ))
    }

    fn report(&self) -> Value {
        let order: [usize; 2] = if self.swapped { [1, 0] } else { [0, 1] };
        let mut genes: Vec<String> = order.iter().filter_map(|i| self.gene(*i)).collect();
        if let Some(second) = self.second_entry() {
            if self.fault.is_some_and(|(_, f)| f.second_first()) {
                genes.insert(0, second);
            } else {
                genes.push(second);
            }
        }
        let uncheckable = match self.fault {
            Some((x, f)) if f.implied_only() => Some(x),
            _ => None,
        };
        // The annotation leaves the gene's phenotype key out.
        let omitted = match self.fault {
            Some((x, Fault::OmittedDependency | Fault::OmittedDependencyNoResult)) => Some(x),
            _ => None,
        };
        let phenotypes: Vec<String> = order
            .iter()
            .filter(|i| omitted != Some(**i))
            .map(|i| {
                let phenotype = if uncheckable == Some(*i) {
                    "N/A"
                } else {
                    self.sides[*i].phenotype
                };
                format!(r#""{}": "{phenotype}""#, self.sides[*i].gene)
            })
            .collect();
        let implications = uncheckable.map_or(String::new(), |x| {
            format!(
                r#""implications": ["{}: Synthetic implication."],"#,
                self.sides[x].gene
            )
        });
        // One genotype of the joint annotation: the diplotype of each gene,
        // or the gene left out.
        let genotype = |labels: [Option<&str>; 2]| {
            let diplotypes: Vec<String> = order
                .iter()
                .filter_map(|i| {
                    let gene = self.sides[*i].gene;
                    labels[*i].map(|l| format!(r#"{{"gene": "{gene}", "label": "{l}"}}"#))
                })
                .collect();
            format!(r#"{{"diplotypes": [{}]}}"#, diplotypes.join(", "))
        };
        let own = [Some(self.sides[0].label), Some(self.sides[1].label)];
        let genotypes: Vec<String> = match self.fault {
            Some((x, Fault::PartialGenotype)) => {
                let (mut first, mut second) = (own, own);
                first[1 - x] = Some(self.sides[1 - x].other.0);
                second[x] = None;
                vec![genotype(first), genotype(second)]
            }
            Some((x, Fault::UnknownGenotype)) => {
                let mut one = own;
                one[x] = Some("Unknown/Unknown");
                vec![genotype(one)]
            }
            Some((x, f)) if f == Fault::PhenotypeOnly || f.implied_only() => {
                let mut one = own;
                one[x] = None;
                vec![genotype(one)]
            }
            _ => vec![genotype(own)],
        };
        let alone = |s: &Side| {
            format!(
                r#""{drug}": {{"name": "{drug}", "guidelines": [{{"annotations": [{{
                    "classification": "Strong", "drugRecommendation": "{}",
                    "phenotypes": {{"{gene}": "{}"}},
                    "genotypes": [{{"diplotypes": [{{"gene": "{gene}", "label": "{}"}}]}}]}}]}}]}}"#,
                alone_words(s),
                s.phenotype,
                s.label,
                drug = alone_drug(s),
                gene = s.gene,
            )
        };
        let joint = format!(
            r#""{drug}": {{"name": "{drug}", "guidelines": [{{"annotations": [{{
                "classification": "Strong", {implications} "drugRecommendation": "{}",
                "phenotypes": {{{}}},
                "genotypes": [{}]}}]}}]}}"#,
            joint_words(self),
            phenotypes.join(", "),
            genotypes.join(", "),
            drug = self.drug,
        );
        // The recommendations for one gene alone are CPIC's, so that the
        // text prints them whatever the source of the joint one.
        let drugs = if self.source == CPIC {
            format!(
                r#""{CPIC}": {{{joint}, {}, {}}}"#,
                alone(&self.sides[0]),
                alone(&self.sides[1])
            )
        } else {
            format!(
                r#""{CPIC}": {{{}, {}}}, "{}": {{{joint}}}"#,
                alone(&self.sides[0]),
                alone(&self.sides[1]),
                self.source
            )
        };
        let text = format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{{}}}, "drugs": {{{drugs}}}}}"#,
            genes.join(",\n")
        );
        loads(&text).unwrap_or_else(|e| panic!("{e:?}: {text}"))
    }

    /// The table step 36 would have written, or none when no gene of the
    /// pair is handed over.
    fn run(&self, work: &Scratch, name: &str) -> (String, Value) {
        let mut rows: Vec<(&str, &str, &str)> = Vec::new();
        let mut given = self.sides.iter().any(|s| s.outside);
        let mut missing = false;
        for (i, s) in self.sides.iter().enumerate().filter(|(_, s)| s.outside) {
            let passed = (s.gene, s.label, "yes");
            let withheld = (s.gene, "indeterminate", "no");
            let spaced: &'static str = Box::leak(format!("{} ", s.gene).into_boxed_str());
            let withheld_spaced = (spaced, "indeterminate", "no");
            let another = (s.gene, s.other.0, "yes");
            match self.table.filter(|(at, _)| *at == i).map(|(_, t)| t) {
                None => rows.push(passed),
                Some(Table::Withheld) => rows.push(withheld),
                Some(Table::AnotherCall) => rows.push(another),
                Some(Table::NoRow) => {}
                Some(Table::PassedThenWithheld) => rows.extend([passed, withheld]),
                Some(Table::WithheldThenPassed) => rows.extend([withheld, passed]),
                Some(Table::PassedThenWithheldSpaced) => rows.extend([passed, withheld_spaced]),
                Some(Table::WithheldSpacedThenPassed) => rows.extend([withheld_spaced, passed]),
                Some(Table::TwoPassed) => rows.extend([passed, another]),
                Some(Table::TwoPassedReversed) => rows.extend([another, passed]),
                Some(Table::Missing) => missing = true,
                Some(Table::NotGiven) => given = false,
            }
        }
        let consensus = if missing {
            Consensus::Missing
        } else if given {
            Consensus::Rows(&rows)
        } else {
            Consensus::NotGiven
        };
        let data = self.report();
        (recommendations(work, name, &data, &consensus), data)
    }
}

fn cpic_row(gene: &str, drug: &str, rec: &str) -> Row {
    let s = |x: &str| x.to_owned();
    (s(gene), s(drug), s("CPIC"), s("Strong"), s(""), s(rec))
}

/// The property, for every pair, each gene, every fault and both orders of
/// the genes. A fault at one gene leaves exactly this released: the
/// recommendation for the other gene alone, and the one for the gene alone
/// when its own call still stands (an unread position under a call that
/// names a changed function, or a fault of the joint annotation only).
#[test]
fn every_joint_pair_holds_its_recommendation_when_either_gene_is_degraded() {
    let work = Scratch::new("pairs");
    let mut runs = 0;
    for (n, (drug, _, a, b)) in PAIRS.iter().enumerate() {
        // CPIC's is the source whose recommendations the text prints: the
        // pair is checked as one of its rows whatever source has it today.
        let complete_case = Case {
            drug,
            source: CPIC,
            sides: [*a, *b],
            fault: None,
            table: None,
            call_source: None,
            swapped: false,
        };
        let joint = joint_words(&complete_case);
        let alone = |s: &Side| cpic_row(s.gene, &alone_drug(s), &alone_words(s));
        let (text, data) = complete_case.run(&work, &format!("P{n}COMPLETE"));
        let complete = released(&text, &data);
        assert_eq!(
            complete,
            BTreeSet::from([
                cpic_row(a.gene, drug, &joint),
                cpic_row(b.gene, drug, &joint),
                alone(a),
                alone(b),
            ]),
            "{drug}: the complete report releases the joint recommendation under both genes"
        );
        let (text, data) = Case {
            swapped: true,
            ..complete_case
        }
        .run(&work, &format!("P{n}COMPLETESWAPPED"));
        assert_eq!(
            released(&text, &data),
            complete,
            "{drug}: the order of the genes changes nothing"
        );
        for i in [0, 1] {
            let (x, y) = (&complete_case.sides[i], &complete_case.sides[1 - i]);
            // The control of the two genotype faults: a gene the joint
            // annotation names by phenotype alone, whose call has that
            // phenotype, holds nothing back.
            for swapped in [false, true] {
                let (text, data) = Case {
                    fault: Some((i, Fault::PhenotypeOnly)),
                    swapped,
                    ..complete_case
                }
                .run(&work, &format!("P{n}G{i}PHENOTYPEONLY{swapped}"));
                assert_eq!(
                    released(&text, &data),
                    complete,
                    "{drug}: {} named by phenotype alone",
                    x.gene
                );
            }
            let mut cases: Vec<(String, Case, BTreeSet<Row>)> = Vec::new();
            for fault in [
                Fault::Dropped,
                Fault::NoResult,
                Fault::Unread,
                Fault::TwoResults,
                Fault::AnotherGenotype,
                Fault::PartialGenotype,
                Fault::UnknownGenotype,
                Fault::TwoEntries,
                Fault::TwoEntriesReversed,
                Fault::UncheckableDependency,
                Fault::OmittedDependency,
                Fault::OmittedDependencyNoResult,
                Fault::EmptyEntry,
                Fault::EmptyEntryReversed,
                Fault::NullEntry,
                Fault::NullEntryReversed,
                Fault::NamedNull,
                Fault::NamedNullReversed,
                Fault::SpacedEmptyEntry,
                Fault::SpacedEmptyEntryReversed,
                Fault::NestedEmptyEntry,
                Fault::NestedEmptyEntryReversed,
            ] {
                // An outside call reads no position, so none can be unread.
                if fault == Fault::Unread && x.outside {
                    continue;
                }
                let own_call_stands = matches!(
                    fault,
                    Fault::Unread
                        | Fault::PartialGenotype
                        | Fault::UnknownGenotype
                        | Fault::UncheckableDependency
                        | Fault::OmittedDependency
                );
                let mut kept = BTreeSet::from([alone(y)]);
                if own_call_stands {
                    kept.insert(alone(x));
                }
                let case = Case {
                    fault: Some((i, fault)),
                    ..complete_case
                };
                cases.push((format!("{fault:?}"), case, kept));
            }
            for table in [
                Table::Withheld,
                Table::AnotherCall,
                Table::NoRow,
                Table::PassedThenWithheld,
                Table::WithheldThenPassed,
                Table::PassedThenWithheldSpaced,
                Table::WithheldSpacedThenPassed,
                Table::TwoPassed,
                Table::TwoPassedReversed,
                Table::Missing,
                Table::NotGiven,
            ] {
                if !x.outside {
                    continue;
                }
                // Without a table no outside call stands, the other gene's
                // included when step 36 handed that one over too.
                let no_table = matches!(table, Table::Missing | Table::NotGiven);
                let kept = if no_table && y.outside {
                    BTreeSet::new()
                } else {
                    BTreeSet::from([alone(y)])
                };
                let case = Case {
                    table: Some((i, table)),
                    ..complete_case
                };
                cases.push((format!("{table:?}"), case, kept.clone()));
                // `OUTSIDE` spelled another way is the same outside call,
                // held back in the same states of the table.
                for (tag, spelled) in [("Spaced", "OUTSIDE "), ("Lower", "outside")] {
                    let case = Case {
                        call_source: Some((i, spelled)),
                        ..case
                    };
                    cases.push((format!("{tag}{table:?}"), case, kept.clone()));
                }
            }
            if x.outside {
                // The control: spelled another way and passed on by the
                // table, the outside call stands as before.
                for spelled in ["OUTSIDE ", "outside"] {
                    for swapped in [false, true] {
                        let (text, data) = Case {
                            call_source: Some((i, spelled)),
                            swapped,
                            ..complete_case
                        }
                        .run(&work, &format!("P{n}G{i}SPELLED{}{swapped}", spelled.len()));
                        assert_eq!(
                            released(&text, &data),
                            complete,
                            "{drug}: {} with the source {spelled:?}",
                            x.gene
                        );
                    }
                }
                // A call of a step 36 gene whose source the report does not
                // give is never used, whatever the table says of the gene:
                // passed on (no table state), or any state above.
                let states = [
                    None,
                    Some(Table::Withheld),
                    Some(Table::AnotherCall),
                    Some(Table::NoRow),
                    Some(Table::PassedThenWithheld),
                    Some(Table::WithheldThenPassed),
                    Some(Table::PassedThenWithheldSpaced),
                    Some(Table::WithheldSpacedThenPassed),
                    Some(Table::TwoPassed),
                    Some(Table::TwoPassedReversed),
                    Some(Table::Missing),
                    Some(Table::NotGiven),
                ];
                for (tag, unknown) in [("None", "NONE"), ("Absent", ""), ("Other", "INFERRED")] {
                    for table in states {
                        let no_table = matches!(table, Some(Table::Missing | Table::NotGiven));
                        let kept = if no_table && y.outside {
                            BTreeSet::new()
                        } else {
                            BTreeSet::from([alone(y)])
                        };
                        let case = Case {
                            call_source: Some((i, unknown)),
                            table: table.map(|t| (i, t)),
                            ..complete_case
                        };
                        cases.push((format!("Source{tag}{table:?}"), case, kept));
                    }
                }
            }
            for (fault, case, kept) in cases {
                for swapped in [false, true] {
                    let order = if swapped { "SWAPPED" } else { "" };
                    let name: String = format!("P{n}G{i}{}{order}", fault.to_uppercase())
                        .chars()
                        .filter(char::is_ascii_alphanumeric)
                        .collect();
                    let what = format!("{drug}, {} {fault}{order}", x.gene);
                    let (text, data) = Case { swapped, ..case }.run(&work, &name);
                    let degraded = released(&text, &data);
                    assert_degraded(&what, x.gene, &complete, &degraded, &data);
                    assert_eq!(degraded, kept, "{what}: what stays released");
                    assert!(
                        !text.contains(&joint),
                        "{what}: the joint recommendation is printed"
                    );
                    runs += 1;
                }
            }
        }
    }
    // 22 faults at each gene, less the unread position of the 4 outside
    // calls. For each outside call: 11 table states under 3 spellings of
    // `OUTSIDE`, and 12 table states under 3 unknown sources. All in both
    // orders.
    assert_eq!(
        runs,
        2 * ((PAIRS.len() * 2 * 22 - 4) + 4 * (11 * 3 + 12 * 3))
    );
}

/// A pair under a source whose recommendations the text does not print (the
/// FDA's warfarin row for CYP2C9 with VKORC1) releases nothing in any state.
#[test]
fn a_joint_recommendation_of_a_source_that_is_not_printed_is_never_released() {
    let work = Scratch::new("pairs-other-source");
    let mut seen = 0;
    for (n, (drug, source, a, b)) in PAIRS.iter().enumerate() {
        if *source == CPIC {
            continue;
        }
        seen += 1;
        let complete = Case {
            drug,
            source,
            sides: [*a, *b],
            fault: None,
            table: None,
            call_source: None,
            swapped: false,
        };
        let joint = joint_words(&complete);
        let mut cases = vec![complete];
        for i in [0, 1] {
            for fault in [Fault::Dropped, Fault::Unread, Fault::PartialGenotype] {
                cases.push(Case {
                    fault: Some((i, fault)),
                    ..complete
                });
            }
        }
        for (k, case) in cases.iter().enumerate() {
            let (text, data) = case.run(&work, &format!("S{n}C{k}"));
            // The control: the report does hold the recommendation.
            assert!(
                drug_guidance(&data)
                    .values()
                    .flatten()
                    .any(|e| e.rec == joint && e.source != Source::Cpic),
                "{drug}: case {k}"
            );
            assert!(!text.contains(&joint), "{drug}: case {k}: {text}");
            // The recommendations for each gene alone are not touched by it.
            let alone: BTreeSet<Row> = released(&text, &data);
            assert!(
                alone.iter().all(|r| r.1.starts_with("only")),
                "{drug}: case {k}: {alone:?}"
            );
        }
    }
    assert_eq!(seen, 1, "the pairs of another source than CPIC");
}

/// The genes of each joint recommendation in the checked-in PharmCAT
/// reports, and whether CPIC is a source of it.
fn checked_in_pairs() -> BTreeSet<(String, bool)> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures/pharmcat");
    // A pair counts when the recommendation depends on each of its genes:
    // it is then listed under each of them, with the other as its co-gene.
    // (A carbamazepine row is also listed under HLA-A when the report gives
    // HLA-A no result, but HLA-B's copy of it names no co-gene.)
    let mut seen: BTreeMap<(String, bool), BTreeSet<String>> = BTreeMap::new();
    let mut reports = 0;
    for entry in fs::read_dir(&dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display())) {
        let path = entry.unwrap().path();
        if path.extension().is_none_or(|x| x != "json") {
            continue;
        }
        let data = loads(&fs::read_to_string(&path).unwrap()).unwrap();
        reports += 1;
        for (gene, entries) in drug_guidance(&data) {
            for e in entries
                .iter()
                .filter(|e| !e.rec.is_empty() && !e.co_genes.is_empty())
            {
                let mut genes: Vec<&str> = e.co_genes.iter().map(|c| c.gene.as_str()).collect();
                genes.push(&gene);
                genes.sort_unstable();
                seen.entry((genes.join("/"), e.source == Source::Cpic))
                    .or_default()
                    .insert(gene.clone());
            }
        }
    }
    assert!(reports >= 5, "{}: {reports} reports", dir.display());
    seen.into_iter()
        .filter(|((genes, _), under)| genes.split('/').all(|g| under.contains(g)))
        .map(|(pair, _)| pair)
        .collect()
}

#[test]
fn the_pairs_are_those_of_the_checked_in_reports() {
    let found = checked_in_pairs();
    let pairs: BTreeSet<String> = found.iter().map(|(genes, _)| genes.clone()).collect();
    let name = |a: &Side, b: &Side| {
        let mut genes = [a.gene, b.gene];
        genes.sort_unstable();
        genes.join("/")
    };
    // The last pair of the list is the one no checked-in report has: they
    // give HLA-A no result, so their carbamazepine rows rest on HLA-B alone.
    let (listed, synthetic) = PAIRS.split_at(PAIRS.len() - 1);
    assert_eq!(
        pairs,
        listed.iter().map(|(_, _, a, b)| name(a, b)).collect(),
        "a pair of the checked-in reports is not in PAIRS, or the reverse"
    );
    assert_eq!(name(&synthetic[0].2, &synthetic[0].3), "HLA-A/HLA-B");
    assert!(!pairs.contains("HLA-A/HLA-B"));
    // The source the list gives each pair: CPIC wherever CPIC has the pair.
    for (_, source, a, b) in listed {
        let pair = name(a, b);
        assert_eq!(
            found.contains(&(pair.clone(), true)),
            *source == CPIC,
            "{pair}"
        );
    }
}

/// One entry of the report gives at most one gene a call. An entry filed
/// under one gene that names another one in `geneSymbol` is a call of
/// neither, in the flat layout and under a guidance source: read as an
/// entry of both, it alone met a recommendation made for the two genes
/// together. Beside an entry that calls one of the two it is a result of
/// that gene that differs, in either order. The control is one entry for
/// each gene.
#[test]
fn an_entry_filed_under_one_gene_that_names_another_calls_neither() {
    let work = Scratch::new("one-entry");
    let pm = "Poor Metabolizer";
    let entry = |key: &str, symbol: &str, source: &str| {
        format!(
            r#""{key}": {{"geneSymbol": "{symbol}", "callSource": "{source}", "sourceDiplotypes": [{{
                "allele1": {{"name": "*4"}}, "allele2": {{"name": "*4"}},
                "label": "*4/*4", "phenotypes": ["{pm}"]}}]}}"#
        )
    };
    let report = |genes: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{{genes}}},
            "drugs": {{"CPIC Guideline Annotation": {{
                "amitriptyline": {{"name": "amitriptyline", "guidelines": [{{"annotations": [{{
                    "classification": "Optional",
                    "drugRecommendation": "Synthetic joint recommendation for CYP2C19 poor and CYP2D6 poor.",
                    "phenotypes": {{"CYP2C19": "{pm}", "CYP2D6": "{pm}"}},
                    "genotypes": [{{"diplotypes": [
                        {{"gene": "CYP2C19", "label": "*4/*4"}},
                        {{"gene": "CYP2D6", "label": "*4/*4"}}]}}]}}]}}]}}
            }}}}}}"#
        ))
        .unwrap()
    };
    let passed = [("CYP2D6", "*4/*4", "yes")];
    let mut n = 0;
    let mut run = |data: &Value, consensus: &Consensus| {
        n += 1;
        let text = recommendations(&work, &format!("E{n}"), data, consensus);
        (released(&text, data), text)
    };
    let both = format!(
        "{}, {}",
        entry("CYP2C19", "CYP2C19", "MATCHER"),
        entry("CYP2D6", "CYP2D6", "OUTSIDE")
    );
    let (complete, _) = run(&report(&both), &Consensus::Rows(&passed));
    assert_eq!(
        complete.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(),
        ["CYP2C19", "CYP2D6"],
        "one entry for each gene releases the recommendation: {complete:?}"
    );
    for (key, symbol) in [
        ("CYP2C19", "CYP2D6"),
        ("CYP2D6", "CYP2C19"),
        ("CYP2C19", "cyp2d6"),
        ("CYP2C19", " CYP2D6 "),
    ] {
        for source in ["MATCHER", "OUTSIDE"] {
            let one = entry(key, symbol, source);
            let real_d6 = entry("CYP2D6", "CYP2D6", "OUTSIDE");
            let real_c19 = entry("CYP2C19", "CYP2C19", "MATCHER");
            let mut layouts = vec![
                ("flat", one.clone()),
                ("sourced", format!(r#""CPIC": {{{one}}}"#)),
            ];
            // Beside the one entry that calls a gene it names. (Two
            // entries under one key are not a report.)
            let beside = if key == "CYP2C19" {
                &real_d6
            } else {
                &real_c19
            };
            layouts.push(("beside", format!("{one}, {beside}")));
            layouts.push(("beside-first", format!("{beside}, {one}")));
            for (layout, genes) in layouts {
                let data = report(&genes);
                for (given, consensus) in [
                    ("no table", Consensus::NotGiven),
                    ("passed", Consensus::Rows(&passed)),
                ] {
                    let (released, text) = run(&data, &consensus);
                    let what = format!("{key} naming {symbol:?}, {source}, {layout}, {given}");
                    assert!(released.is_empty(), "{what}: {released:?}");
                    assert!(!text.contains("- amitriptyline [CPIC"), "{what}: {text}");
                }
            }
        }
    }
}

/// A row of step 36 confirms the outside call of the gene it names. The
/// `HLA-` prefix is part of the names of the HLA genes only, so a row
/// for `HLA-CYP2D6` is no row of CYP2D6: it confirms nothing, and the
/// recommendation made for CYP2D6 with CYP2C19 is not released. The
/// control is the row of the gene itself.
#[test]
fn a_row_of_step36_under_another_name_with_the_hla_prefix_confirms_no_call() {
    let work = Scratch::new("hla-prefix");
    let data = amitriptyline(true, false);
    let run = |name: &str, consensus: &Consensus| {
        released(&recommendations(&work, name, &data, consensus), &data)
    };
    let complete = run("COMPLETE", &Consensus::Rows(&[("CYP2D6", "*4/*4", "yes")]));
    assert_eq!(
        complete.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(),
        ["CYP2C19", "CYP2D6"],
        "{complete:?}"
    );
    for (name, gene) in [
        ("PREFIXED", "HLA-CYP2D6"),
        ("LOWER", "hla-cyp2d6"),
        ("TWICE", "HLA-HLA-CYP2D6"),
    ] {
        let degraded = run(name, &Consensus::Rows(&[(gene, "*4/*4", "yes")]));
        assert_degraded(name, "CYP2D6", &complete, &degraded, &data);
        assert!(
            degraded.iter().all(|r| r.0 != "CYP2D6"),
            "{name}: {degraded:?}"
        );
    }
}

/// An entry names its gene in `geneSymbol` and in `gene`. Both are read:
/// a `geneSymbol` that names nothing (`null`, a text of spaces) does not
/// stand in front of a `gene` that names another gene than the one the
/// entry is filed under. Such an entry is a call of neither gene, so an
/// entry of CYP2C19 filed under CYP2D6 does not give CYP2D6 a call beside
/// CYP2C19's own entry, in the flat layout and under a guidance source,
/// in either order. An entry whose two names differ from each other is
/// the same. The controls are names that agree with the key, and a
/// `geneSymbol` that names nothing beside a `gene` that agrees.
#[test]
fn an_entry_whose_gene_field_names_another_gene_calls_neither() {
    let work = Scratch::new("gene-field");
    let pm = "Poor Metabolizer";
    let entry = |key: &str, names: &str, source: &str| {
        format!(
            r#""{key}": {{{names}"callSource": "{source}", "sourceDiplotypes": [{{
                "allele1": {{"name": "*4"}}, "allele2": {{"name": "*4"}},
                "label": "*4/*4", "phenotypes": ["{pm}"]}}]}}"#
        )
    };
    let report = |genes: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{{genes}}},
            "drugs": {{"CPIC Guideline Annotation": {{
                "amitriptyline": {{"name": "amitriptyline", "guidelines": [{{"annotations": [{{
                    "classification": "Optional",
                    "drugRecommendation": "Synthetic joint recommendation for CYP2C19 poor and CYP2D6 poor.",
                    "phenotypes": {{"CYP2C19": "{pm}", "CYP2D6": "{pm}"}},
                    "genotypes": [{{"diplotypes": [
                        {{"gene": "CYP2C19", "label": "*4/*4"}},
                        {{"gene": "CYP2D6", "label": "*4/*4"}}]}}]}}]}}]}}
            }}}}}}"#
        ))
        .unwrap()
    };
    let passed = [("CYP2D6", "*4/*4", "yes")];
    let mut n = 0;
    let mut run = |data: &Value, consensus: &Consensus| {
        n += 1;
        let text = recommendations(&work, &format!("G{n}"), data, consensus);
        (released(&text, data), text)
    };
    let c19 = entry("CYP2C19", r#""geneSymbol": "CYP2C19", "#, "MATCHER");
    for (name, names) in [
        (
            "both agree",
            r#""geneSymbol": "CYP2D6", "gene": "cyp2d6", "#,
        ),
        (
            "null beside the gene",
            r#""geneSymbol": null, "gene": "CYP2D6", "#,
        ),
        (
            "spaces beside the gene",
            r#""geneSymbol": " ", "gene": " CYP2D6 ", "#,
        ),
        ("no name", ""),
    ] {
        let d6 = entry("CYP2D6", names, "OUTSIDE");
        let (complete, _) = run(&report(&format!("{c19}, {d6}")), &Consensus::Rows(&passed));
        assert_eq!(
            complete.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(),
            ["CYP2C19", "CYP2D6"],
            "{name}: {complete:?}"
        );
    }
    for (name, names) in [
        ("null", r#""geneSymbol": null, "gene": "CYP2C19", "#),
        ("spaces", r#""geneSymbol": " ", "gene": "CYP2C19", "#),
        ("empty", r#""geneSymbol": "", "gene": "cyp2c19", "#),
        ("number", r#""geneSymbol": 7, "gene": "CYP2C19", "#),
        (
            "symbol agrees",
            r#""geneSymbol": "CYP2D6", "gene": "CYP2C19", "#,
        ),
        (
            "gene agrees",
            r#""geneSymbol": "CYP2C19", "gene": "CYP2D6", "#,
        ),
        (
            "both differ",
            r#""geneSymbol": "TPMT", "gene": "CYP2C19", "#,
        ),
    ] {
        for source in ["MATCHER", "OUTSIDE"] {
            let masked = entry("CYP2D6", names, source);
            for (layout, genes) in [
                ("flat", format!("{c19}, {masked}")),
                ("flat, the masked entry first", format!("{masked}, {c19}")),
                (
                    "sourced",
                    format!(r#""CPIC": {{{c19}}}, "DPWG": {{{masked}}}"#),
                ),
                (
                    "sourced, the masked entry first",
                    format!(r#""CPIC": {{{masked}}}, "DPWG": {{{c19}}}"#),
                ),
                ("alone", masked.clone()),
            ] {
                let data = report(&genes);
                for (given, consensus) in [
                    ("no table", Consensus::NotGiven),
                    ("passed", Consensus::Rows(&passed)),
                ] {
                    let (released, text) = run(&data, &consensus);
                    let what = format!("{name}, {source}, {layout}, {given}");
                    assert!(released.is_empty(), "{what}: {released:?}");
                    assert!(!text.contains("- amitriptyline [CPIC"), "{what}: {text}");
                }
            }
        }
    }
}

/// An entry of a list has no key, so `geneSymbol` and `gene` are all that
/// name its gene. An entry whose two names differ is a call of neither
/// gene in every list layout, whichever field the layout reads first: the
/// `genes` list reads `geneSymbol` first and the `geneResults` list reads
/// `gene` first, so each gave the first name a call the second one denied.
/// Such an entry gives CYP2D6 no call beside CYP2C19's own entry, in
/// either order, and the gene it names beside its own entry has no result.
/// The controls are entries whose names agree, and entries with one name.
#[test]
fn a_list_entry_that_names_two_genes_calls_neither_in_every_list_layout() {
    use og_pgx::report::{Parsed, parse_genes};
    let work = Scratch::new("list-names");
    let pm = "Poor Metabolizer";
    let entry = |layout: &str, names: &str, source: &str| {
        if layout == "genes" {
            format!(
                r#"{{{names}"callSource": "{source}", "sourceDiplotypes": [{{
                    "allele1": {{"name": "*4"}}, "allele2": {{"name": "*4"}},
                    "label": "*4/*4", "phenotypes": ["{pm}"]}}]}}"#
            )
        } else {
            format!(
                r#"{{{names}"callSource": "{source}", "diplotype": "*4/*4", "phenotype": "{pm}"}}"#
            )
        }
    };
    let report = |layout: &str, entries: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "{layout}": [{entries}],
            "drugs": {{"CPIC Guideline Annotation": {{
                "amitriptyline": {{"name": "amitriptyline", "guidelines": [{{"annotations": [{{
                    "classification": "Optional",
                    "drugRecommendation": "Synthetic joint recommendation for CYP2C19 poor and CYP2D6 poor.",
                    "phenotypes": {{"CYP2C19": "{pm}", "CYP2D6": "{pm}"}},
                    "genotypes": [{{"diplotypes": [
                        {{"gene": "CYP2C19", "label": "*4/*4"}},
                        {{"gene": "CYP2D6", "label": "*4/*4"}}]}}]}}]}}]}}
            }}}}}}"#
        ))
        .unwrap()
    };
    let called = |data: &Value| -> Vec<String> {
        match parse_genes(data) {
            Parsed::Ok(calls) => calls
                .into_iter()
                .filter(|c| c.called)
                .map(|c| c.gene)
                .collect(),
            _ => Vec::new(),
        }
    };
    let passed = [("CYP2D6", "*4/*4", "yes")];
    let mut n = 0;
    let mut run = |data: &Value, consensus: &Consensus| {
        n += 1;
        let text = recommendations(&work, &format!("L{n}"), data, consensus);
        (released(&text, data), text)
    };
    // Every case runs, so a failure names all the cases that gave a call.
    let mut wrong = Vec::new();
    for layout in ["genes", "geneResults"] {
        let c19 = entry(layout, r#""gene": "CYP2C19", "#, "MATCHER");
        for (name, names) in [
            ("one name", r#""gene": "CYP2D6", "#),
            (
                "both agree",
                r#""geneSymbol": "CYP2D6", "gene": " CYP2D6 ", "#,
            ),
            (
                "a symbol that names nothing",
                r#""geneSymbol": null, "gene": "CYP2D6", "#,
            ),
        ] {
            let d6 = entry(layout, names, "OUTSIDE");
            let data = report(layout, &format!("{c19}, {d6}"));
            assert_eq!(called(&data), ["CYP2C19", "CYP2D6"], "{layout}, {name}");
            let (complete, _) = run(&data, &Consensus::Rows(&passed));
            assert_eq!(
                complete.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(),
                ["CYP2C19", "CYP2D6"],
                "{layout}, {name}: {complete:?}"
            );
        }
        for (name, names, beside) in [
            (
                "the symbol is CYP2D6",
                r#""geneSymbol": "CYP2D6", "gene": "CYP2C19", "#,
                &[][..],
            ),
            (
                "the gene is CYP2D6",
                r#""geneSymbol": "CYP2C19", "gene": "CYP2D6", "#,
                &[][..],
            ),
            (
                "the symbol is CYP2D6 in lower case",
                r#""geneSymbol": " cyp2d6 ", "gene": "CYP2C19", "#,
                &[][..],
            ),
            (
                "a third gene and CYP2D6",
                r#""geneSymbol": "TPMT", "gene": "CYP2D6", "#,
                &["CYP2C19"][..],
            ),
            (
                "CYP2D6 and a third gene",
                r#""geneSymbol": "CYP2D6", "gene": "TPMT", "#,
                &["CYP2C19"][..],
            ),
        ] {
            for source in ["MATCHER", "OUTSIDE"] {
                let masked = entry(layout, names, source);
                for (order, entries, want) in [
                    ("after", format!("{c19}, {masked}"), beside),
                    ("before", format!("{masked}, {c19}"), beside),
                    ("alone", masked.clone(), &[][..]),
                ] {
                    let data = report(layout, &entries);
                    let what = format!("{layout}, {name}, {source}, {order}");
                    let got = called(&data);
                    if got != want {
                        wrong.push(format!("{what}: called {got:?}"));
                    }
                    for (given, consensus) in [
                        ("no table", Consensus::NotGiven),
                        ("passed", Consensus::Rows(&passed)),
                    ] {
                        let (released, text) = run(&data, &consensus);
                        if !released.is_empty() {
                            wrong.push(format!("{what}, {given}: released {released:?}"));
                        }
                        // With no gene called there is no block to print it in.
                        if want.is_empty() && text.contains("- amitriptyline [CPIC") {
                            wrong.push(format!("{what}, {given}: guidance printed"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The four layouts a report can give its genes in.
const LAYOUTS: [&str; 4] = ["genes map", "genes by source", "genes list", "geneResults"];

/// A report with one CYP2D6 entry in `layout`, named `name`, and one CPIC
/// recommendation for the gene under the name `key`. `alleles` are the
/// names of the two allele objects of a layout that has them (`None`: the
/// entry has a label only).
fn cyp2d6_report(
    layout: &str,
    name: &str,
    key: &str,
    source: &str,
    label: &str,
    alleles: Option<[&str; 2]>,
) -> Value {
    let label = label.replace('"', "\\\"");
    let alleles = alleles.map_or_else(String::new, |[a, b]| {
        format!(r#""allele1": {{"name": "{a}"}}, "allele2": {{"name": "{b}"}}, "#)
    });
    let listed = format!(
        r#""callSource": "{source}", "sourceDiplotypes": [{{{alleles}"label": "{label}", "phenotypes": ["{PM}"]}}]"#
    );
    let genes = match layout {
        "genes map" => format!(r#""genes": {{"{name}": {{{listed}}}}}"#),
        "genes by source" => format!(r#""genes": {{"CPIC": {{"{name}": {{{listed}}}}}}}"#),
        "genes list" => format!(r#""genes": [{{"geneSymbol": "{name}", {listed}}}]"#),
        _ => format!(
            r#""geneResults": [{{"gene": "{name}", "callSource": "{source}", "diplotype": "{label}", "phenotype": "{PM}"}}]"#
        ),
    };
    loads(&format!(
        r#"{{"pharmcatVersion": "3.4.0", {genes},
        "drugs": {{"{CPIC}": {{
            "codeine": {{"name": "codeine", "guidelines": [{{"annotations": [{{
                "classification": "Strong",
                "drugRecommendation": "Synthetic recommendation for CYP2D6 poor.",
                "phenotypes": {{"{key}": "{PM}"}},
                "genotypes": [{{"diplotypes": [{{"gene": "{key}", "label": "*4/*4"}}]}}]}}]}}]}}
        }}}}}}"#
    ))
    .unwrap()
}

/// The genes of a report that have a call, by the reader of the report.
fn called_genes(data: &Value) -> Vec<String> {
    match og_pgx::report::parse_genes(data) {
        og_pgx::report::Parsed::Ok(calls) => calls
            .into_iter()
            .filter(|c| c.called)
            .map(|c| c.gene)
            .collect(),
        _ => Vec::new(),
    }
}

/// A gene is one gene in any spelling of its name. An outside call of
/// `cyp2d6`, with the drug annotations keyed `cyp2d6` too, is an outside
/// call of CYP2D6: it needs step 36's consensus as `CYP2D6` does, in every
/// layout. With the name read as written, it was no gene of step 36, and
/// its recommendation was released with no table, with a table that is
/// not there, with an empty one and with one that holds the gene back.
/// The controls are the same reports beside a table that passes the call
/// on, and the report in upper case.
#[test]
fn an_outside_call_under_another_spelling_of_cyp2d6_needs_step36_in_every_layout() {
    let work = Scratch::new("spelling");
    let withheld = [("CYP2D6", "indeterminate", "no")];
    let other = [("CYP2D6", "*1/*1", "yes")];
    let passed = [("CYP2D6", "*4/*4", "yes")];
    let mut n = 0;
    let mut run = |data: &Value, consensus: &Consensus| {
        n += 1;
        let text = recommendations(&work, &format!("S{n}"), data, consensus);
        released(&text, data)
    };
    // Every case runs, so a failure names all the cases that released.
    let (mut wrong, mut lost) = (Vec::new(), Vec::new());
    for layout in LAYOUTS {
        for (name, key) in [
            ("cyp2d6", "cyp2d6"),
            ("Cyp2D6", "Cyp2D6"),
            (" cyp2d6 ", "cyp2d6"),
            ("cyp2d6", "CYP2D6"),
            ("CYP2D6", "cyp2d6"),
            ("CYP2D6", "CYP2D6"),
        ] {
            let data = cyp2d6_report(layout, name, key, "OUTSIDE", "*4/*4", Some(["*4", "*4"]));
            let what = format!("{layout}, {name:?} with annotations under {key:?}");
            for (given, consensus) in [
                ("no table", Consensus::NotGiven),
                ("a table that is not there", Consensus::Missing),
                ("an empty table", Consensus::Rows(&[])),
                (
                    "a table that holds the gene back",
                    Consensus::Rows(&withheld),
                ),
                (
                    "a table that passes another call on",
                    Consensus::Rows(&other),
                ),
            ] {
                let got = run(&data, &consensus);
                if !got.is_empty() {
                    wrong.push(format!("{what}, {given}: released {got:?}"));
                }
            }
            // The control: the same report beside a table that passes
            // the call on.
            let got = run(&data, &Consensus::Rows(&passed));
            let genes: Vec<&str> = got.iter().map(|r| r.0.as_str()).collect();
            if genes != ["CYP2D6"] || called_genes(&data) != ["CYP2D6"] {
                lost.push(format!("{what}, passed: {got:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    assert!(lost.is_empty(), "no recommendation under CYP2D6: {lost:#?}");
}

/// A CYP2D6 diplotype in the report is a call only as a diplotype of star
/// alleles, also when the report says the call is PharmCAT's own
/// (`MATCHER`), which needs no consensus. A text that names no resolved
/// pair (`indeterminate`, `.`, `*4/Indeterminate`, `*4/N/A`, `*4/*4/*4`,
/// `*4/*?`, `4/4`) is no call in any layout, as a label and as the names
/// of the two alleles under a label that reads as a call, and releases no
/// recommendation. The controls are PharmCAT's own calls in the forms it
/// writes, which stand alone as before.
#[test]
fn a_cyp2d6_diplotype_of_the_report_that_is_no_resolved_call_is_no_call_from_any_source() {
    let work = Scratch::new("resolved");
    let mut n = 0;
    let mut run = |data: &Value| {
        n += 1;
        let text = recommendations(&work, &format!("R{n}"), data, &Consensus::NotGiven);
        released(&text, data)
    };
    let mut wrong = Vec::new();
    for layout in LAYOUTS {
        for label in [
            "indeterminate",
            "Indeterminate",
            ".",
            "?",
            "*4/Indeterminate",
            "Indeterminate/*4",
            "*4/N/A",
            "N/A/*4",
            "*4/*4/*4",
            "*4/*?",
            "*4/*Unknown",
            "*4/*4|*5",
            "*4/*4+*.",
            "4/4",
            "*4",
            "*4/",
            "*4/*4 or *4/*5",
        ] {
            for source in ["MATCHER", "matcher", "OUTSIDE"] {
                let data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", source, label, None);
                let what = format!("{layout}, {source}, the label {label:?}");
                let called = called_genes(&data);
                if !called.is_empty() {
                    wrong.push(format!("{what}: called {called:?}"));
                }
                let got = run(&data);
                if !got.is_empty() {
                    wrong.push(format!("{what}: released {got:?}"));
                }
            }
        }
        // A label that reads as a call over allele names that are none.
        if layout != "geneResults" {
            for alleles in [
                ["*4", "Indeterminate"],
                ["*4", "N/A"],
                ["*4", "*?"],
                ["4", "4"],
                ["*4/*4", "*4"],
            ] {
                let data = cyp2d6_report(
                    layout,
                    "CYP2D6",
                    "CYP2D6",
                    "MATCHER",
                    "*4/*4",
                    Some(alleles),
                );
                let what = format!("{layout}, MATCHER, the alleles {alleles:?}");
                let called = called_genes(&data);
                if !called.is_empty() {
                    wrong.push(format!("{what}: called {called:?}"));
                }
                let got = run(&data);
                if !got.is_empty() {
                    wrong.push(format!("{what}: released {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    for layout in LAYOUTS {
        let data = cyp2d6_report(
            layout,
            "CYP2D6",
            "CYP2D6",
            "MATCHER",
            "*4/*4",
            Some(["*4", "*4"]),
        );
        let got = run(&data);
        let genes: Vec<&str> = got.iter().map(|r| r.0.as_str()).collect();
        assert_eq!(genes, ["CYP2D6"], "{layout}: {got:?}");
        for label in ["*1/*4", "*1x2/*4", "*1x≥3/*4", "*36+*10/*4", "*4.013/*10"] {
            let (a, b) = label.split_once('/').unwrap();
            let data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", "MATCHER", label, Some([a, b]));
            assert_eq!(called_genes(&data), ["CYP2D6"], "{layout}, {label}");
        }
    }
}

/// A report that holds a `genes` section and a `geneResults` list is one
/// report: every collection is read, and an entry of one that differs from
/// an entry of the other leaves the gene with no result, as two entries of
/// one collection do. With `geneResults` read only when there was no
/// `genes`, a call in `genes` stood beside a `geneResults` entry that gave
/// the gene another diplotype, or none. The controls are the `genes`
/// section alone, beside an empty `geneResults`, beside an entry of
/// another gene, and beside the same entry.
#[test]
fn an_entry_of_gene_results_that_speaks_against_the_genes_section_leaves_no_call() {
    let work = Scratch::new("mixed");
    let entry = |diplotype: &str, phenotype: &str| {
        format!(
            r#"{{"gene": "CYP2D6", "callSource": "MATCHER", "diplotype": "{diplotype}", "phenotype": "{phenotype}"}}"#
        )
    };
    let with_results = |layout: &str, results: Option<&str>| {
        let mut data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", "MATCHER", "*4/*4", None);
        if let (Value::Object(top), Some(results)) = (&mut data, results) {
            top.insert("geneResults".to_owned(), loads(results).unwrap());
        }
        data
    };
    let mut n = 0;
    let mut run = |data: &Value| {
        n += 1;
        let text = recommendations(&work, &format!("M{n}"), data, &Consensus::NotGiven);
        released(&text, data)
    };
    let mut wrong = Vec::new();
    for layout in ["genes map", "genes by source", "genes list"] {
        for (tag, results) in [
            (
                "another diplotype",
                format!("[{}]", entry("*1/*1", "Normal Metabolizer")),
            ),
            (
                "another phenotype",
                format!("[{}]", entry("*4/*4", "Normal Metabolizer")),
            ),
            ("no result", format!("[{}]", entry("N/A", "N/A"))),
            (
                "an unresolved text",
                format!("[{}]", entry("*4/Indeterminate", PM)),
            ),
            (
                "another spelling of the gene",
                format!(
                    "[{}]",
                    entry("*1/*1", "Normal Metabolizer").replace("CYP2D6", " cyp2d6 ")
                ),
            ),
        ] {
            let data = with_results(layout, Some(&results));
            let what = format!("{layout}, geneResults with {tag}");
            let called = called_genes(&data);
            if !called.is_empty() {
                wrong.push(format!("{what}: called {called:?}"));
            }
            let got = run(&data);
            if !got.is_empty() {
                wrong.push(format!("{what}: released {got:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    let tpmt = r#"[{"gene": "TPMT", "callSource": "MATCHER", "diplotype": "*1/*1", "phenotype": "Normal Metabolizer"}]"#;
    for layout in ["genes map", "genes by source", "genes list"] {
        for (tag, results, also) in [
            ("alone", None, &[][..]),
            ("an empty list", Some("[]"), &[][..]),
            ("another gene", Some(tpmt), &["TPMT"][..]),
        ] {
            let data = with_results(layout, results);
            let mut want = vec!["CYP2D6"];
            want.extend(also);
            assert_eq!(called_genes(&data), want, "{layout}, {tag}");
            let got = run(&data);
            let genes: Vec<&str> = got.iter().map(|r| r.0.as_str()).collect();
            assert_eq!(genes, ["CYP2D6"], "{layout}, {tag}: {got:?}");
        }
    }
    // The same entry in both collections is one result.
    let same = format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": [{e}], "geneResults": [{e}]}}"#,
        e = entry("*4/*4", PM)
    );
    assert_eq!(called_genes(&loads(&same).unwrap()), ["CYP2D6"]);
}

/// A report with TPMT `tpmt` and NUDT15 `nudt15`, each from PharmCAT's own
/// matcher, and three CPIC recommendations that name exactly those texts:
/// azathioprine for the two genes together, mercaptopurine for TPMT alone
/// and thioguanine for NUDT15 alone.
fn thiopurine_pair(tpmt: &str, nudt15: &str, swapped: bool) -> Value {
    let entry = |gene: &str, label: &str| {
        format!(
            r#""{gene}": {{"callSource": "MATCHER", "sourceDiplotypes": [{{"label": "{label}", "phenotypes": ["{IM}"]}}]}}"#
        )
    };
    let named = |gene: &str, label: &str| format!(r#"{{"gene": "{gene}", "label": "{label}"}}"#);
    let mut genes = [entry("TPMT", tpmt), entry("NUDT15", nudt15)];
    let mut phenotypes = [format!(r#""TPMT": "{IM}""#), format!(r#""NUDT15": "{IM}""#)];
    let mut diplotypes = [named("TPMT", tpmt), named("NUDT15", nudt15)];
    if swapped {
        genes.reverse();
        phenotypes.reverse();
        diplotypes.reverse();
    }
    let alone = |drug: &str, gene: &str, label: &str| {
        format!(
            r#""{drug}": {{"name": "{drug}", "guidelines": [{{"annotations": [{{
                "classification": "Strong",
                "drugRecommendation": "Synthetic recommendation for {gene} intermediate alone.",
                "phenotypes": {{"{gene}": "{IM}"}},
                "genotypes": [{{"diplotypes": [{}]}}]}}]}}]}}"#,
            named(gene, label)
        )
    };
    loads(&format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{{}}},
        "drugs": {{"{CPIC}": {{
            "azathioprine": {{"name": "azathioprine", "guidelines": [{{"annotations": [{{
                "classification": "Strong", "drugRecommendation": "{JOINT}",
                "phenotypes": {{{}}},
                "genotypes": [{{"diplotypes": [{}]}}]}}]}}]}},
            {},
            {}
        }}}}}}"#,
        genes.join(", "),
        phenotypes.join(", "),
        diplotypes.join(", "),
        alone("mercaptopurine", "TPMT", tpmt),
        alone("thioguanine", "NUDT15", nudt15),
    ))
    .unwrap()
}

/// A diplotype with an allele PharmCAT could not name (`*1/Unknown`,
/// `*1/?`, `*1/.`) is no genotype, and a text of three haplotypes
/// (`*1/*1/*1`) is no pair. A recommendation that names the same text is
/// then for no genotype of the sample: none is released under the gene,
/// and none for the two genes together under either of them. The other
/// gene keeps the recommendation made for it alone. The control is the
/// same report with two named alleles.
#[test]
fn a_call_with_an_allele_that_has_no_name_releases_no_guidance_under_any_gene() {
    let work = Scratch::new("partial");
    let mut n = 0;
    let mut run = |data: &Value| {
        n += 1;
        let text = recommendations(&work, &format!("P{n}"), data, &Consensus::NotGiven);
        released(&text, data)
    };
    let drugs = |rows: &BTreeSet<Row>| -> Vec<(String, String)> {
        rows.iter().map(|r| (r.0.clone(), r.1.clone())).collect()
    };
    let pair = |a: &str, b: &str| (a.to_owned(), b.to_owned());
    for swapped in [false, true] {
        let complete = run(&thiopurine_pair("*1/*3A", "*1/*2", swapped));
        assert_eq!(
            drugs(&complete),
            [
                pair("NUDT15", "azathioprine"),
                pair("NUDT15", "thioguanine"),
                pair("TPMT", "azathioprine"),
                pair("TPMT", "mercaptopurine"),
            ],
            "the complete report releases all four"
        );
    }
    let mut wrong = Vec::new();
    for label in [
        "*1/Unknown",
        "Unknown/*1",
        "*1/unknown",
        "*1/?",
        "*1/.",
        "*1/*?",
        "*1/",
        "*1/*1/*1",
        "*1/*1/Unknown",
        "?/?",
        "./.",
    ] {
        for swapped in [false, true] {
            for (gene, other, data) in [
                (
                    "TPMT",
                    pair("NUDT15", "thioguanine"),
                    thiopurine_pair(label, "*1/*2", swapped),
                ),
                (
                    "NUDT15",
                    pair("TPMT", "mercaptopurine"),
                    thiopurine_pair("*1/*3A", label, swapped),
                ),
            ] {
                let got = drugs(&run(&data));
                if got != [other] {
                    wrong.push(format!("{gene} {label}, swapped {swapped}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    // A name that is no star allele and no no-call text is a name: a gene
    // of one site and a gene PharmCAT names by a word keep their calls.
    for label in [
        "Reference/Reference",
        "rs9923231 reference (C)/rs9923231 variant (T)",
        "c.1905+1G>A (*2A)/Reference",
        "B (reference)",
    ] {
        assert!(og_pgx::report::resolved_call("DPYD", label), "{label}");
    }
}

/// An implication names its gene before the colon, and a gene is one gene
/// in any case. A recommendation that names CYP2C19 and has an
/// implication for `cyp2d6` rests on CYP2D6 as one for `CYP2D6` does: it
/// is held while CYP2D6 has no confirmed call, and so is one that rests on
/// a gene the report does not call (`hla-b`, `cyp3a4`). A word of ordinary
/// text before the colon is no gene, in either case: the recommendation
/// stays.
#[test]
fn an_implication_that_names_a_gene_in_another_case_holds_the_recommendation() {
    let work = Scratch::new("implied-case");
    let report = |implication: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{
            "CYP2C19": {{"callSource": "MATCHER", "sourceDiplotypes": [{{"label": "*2/*2", "phenotypes": ["{PM}"]}}]}},
            "CYP2D6": {{"callSource": "OUTSIDE", "sourceDiplotypes": [{{"label": "*4/*4", "phenotypes": ["{PM}"]}}]}}}},
            "drugs": {{"{CPIC}": {{
                "amitriptyline": {{"name": "amitriptyline", "guidelines": [{{"annotations": [{{
                    "classification": "Optional",
                    "drugRecommendation": "Synthetic recommendation that rests on another gene too.",
                    "implications": ["{implication}: Synthetic implication."],
                    "phenotypes": {{"CYP2C19": "{PM}"}},
                    "genotypes": [{{"diplotypes": [{{"gene": "CYP2C19", "label": "*2/*2"}}]}}]}}]}}]}}
            }}}}}}"#
        ))
        .unwrap()
    };
    let withheld = [("CYP2D6", "indeterminate", "no")];
    let mut n = 0;
    let mut run = |implication: &str| {
        n += 1;
        let data = report(implication);
        let text = recommendations(&work, &format!("I{n}"), &data, &Consensus::Rows(&withheld));
        released(&text, &data)
    };
    let mut wrong = Vec::new();
    for gene in [
        "CYP2D6", "cyp2d6", "CyP2D6", " cyp2d6 ", "HLA-B", "hla-b", "Hla-B", "CYP3A4", "cyp3a4",
        "tpmt",
    ] {
        let got = run(gene);
        if !got.is_empty() {
            wrong.push(format!("{gene}: released {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    for words in [
        "Note",
        "note",
        "Other considerations",
        "other considerations",
    ] {
        let got = run(words);
        let genes: Vec<&str> = got.iter().map(|r| r.0.as_str()).collect();
        assert_eq!(genes, ["CYP2C19"], "{words}: {got:?}");
    }
}

/// The same result in `genes` and in `geneResults` is one result, in every
/// layout of `genes`. An entry with a list of diplotypes that carry no
/// activity score and an entry with no such list say the same of the
/// score: nothing. Read as a list of one missing score beside no list,
/// the two differed, and the gene lost its call. Scores that are given
/// are still compared: two that differ, or one beside none, leave no
/// call.
#[test]
fn the_same_entry_in_genes_and_gene_results_is_one_call_in_every_layout() {
    let work = Scratch::new("mixed-same");
    let result = |score: &str| {
        loads(&format!(
            r#"[{{"gene": "CYP2D6", "callSource": "MATCHER", "diplotype": "*4/*4", "phenotype": "{PM}"{score}}}]"#
        ))
        .unwrap()
    };
    let mut wrong = Vec::new();
    for layout in ["genes map", "genes by source", "genes list"] {
        let mut data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", "MATCHER", "*4/*4", None);
        if let Value::Object(top) = &mut data {
            top.insert("geneResults".to_owned(), result(""));
        }
        let called = called_genes(&data);
        if called != ["CYP2D6"] {
            wrong.push(format!("{layout}: called {called:?}"));
        }
        let text = recommendations(
            &work,
            &layout.replace(' ', "-"),
            &data,
            &Consensus::NotGiven,
        );
        let got = released(&text, &data);
        let genes: Vec<&str> = got.iter().map(|r| r.0.as_str()).collect();
        if genes != ["CYP2D6"] {
            wrong.push(format!("{layout}: released {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    // Scores that were given are evidence.
    let scored = |listed: &str, scalar: &str| {
        let data = loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CYP2D6": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "*4/*4", "phenotypes": ["{PM}"]{listed}}}]}}}}}}"#
        ));
        let mut data = data.unwrap();
        if let Value::Object(top) = &mut data {
            top.insert("geneResults".to_owned(), result(scalar));
        }
        called_genes(&data)
    };
    let zero = r#", "activityScore": "0.0""#;
    let one = r#", "activityScore": "1.0""#;
    assert_eq!(scored(zero, zero), ["CYP2D6"], "the same score in both");
    assert_eq!(scored("", ""), ["CYP2D6"], "no score in either");
    for (what, listed, scalar) in [
        ("two scores that differ", zero, one),
        ("a score in the list only", zero, ""),
        ("a score in geneResults only", "", zero),
    ] {
        assert!(scored(listed, scalar).is_empty(), "{what}");
    }
}

/// An allele PharmCAT could not name is none in any spelling of the text
/// that stands for it, with any space around it, and after either
/// separator of a pair (`/`, or `|` for a phased one): `*1/ N/A`,
/// `N/A /*1`, `*1|?`, `*1/No Result`. The label is split on both
/// separators and each part is read without its spaces before the one
/// no-call rule is asked, so no recommendation is released under the gene
/// or for the two genes together. The control is the complete pair.
#[test]
fn an_unnamed_allele_in_any_spelling_or_after_any_separator_releases_no_guidance() {
    let work = Scratch::new("partial-spellings");
    let mut n = 0;
    let mut run = |data: &Value| {
        n += 1;
        let text = recommendations(&work, &format!("S{n}"), data, &Consensus::NotGiven);
        released(&text, data)
            .iter()
            .map(|r| (r.0.clone(), r.1.clone()))
            .collect::<Vec<_>>()
    };
    let pair = |a: &str, b: &str| (a.to_owned(), b.to_owned());
    assert_eq!(
        run(&thiopurine_pair("*1/*3A", "*1/*2", false)).len(),
        4,
        "the complete report releases all four"
    );
    let mut wrong = Vec::new();
    for label in [
        "*1/ N/A",
        "N/A /*1",
        "*1 / n/a",
        "*1|?",
        "?|*1",
        "*1|Unknown",
        "*1/No Result",
        "*1/ no result ",
        "*1/Not Called",
        "*1/Not Evaluated",
        "*1/not_called",
        "*1/Undetermined",
        "*1 / Unknown",
        "*1/ ? ",
    ] {
        for swapped in [false, true] {
            for (gene, other, data) in [
                (
                    "TPMT",
                    pair("NUDT15", "thioguanine"),
                    thiopurine_pair(label, "*1/*2", swapped),
                ),
                (
                    "NUDT15",
                    pair("TPMT", "mercaptopurine"),
                    thiopurine_pair("*1/*3A", label, swapped),
                ),
            ] {
                let got = run(&data);
                if got != [other] {
                    wrong.push(format!("{gene} {label:?}, swapped {swapped}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A thiopurine report whose TPMT entry holds the diplotype objects
/// `tpmt` (the JSON of each), beside a complete NUDT15. The joint
/// recommendation and TPMT's own name the diplotype `*1/*1`.
fn thiopurine_candidates(tpmt: &[String]) -> Value {
    let named = |gene: &str, label: &str| format!(r#"{{"gene": "{gene}", "label": "{label}"}}"#);
    loads(&format!(
        r#"{{"pharmcatVersion": "3.4.0", "genes": {{
            "TPMT": {{"callSource": "MATCHER", "sourceDiplotypes": [{}]}},
            "NUDT15": {{"callSource": "MATCHER", "sourceDiplotypes": [{{"label": "*1/*2", "phenotypes": ["{IM}"]}}]}}}},
        "drugs": {{"{CPIC}": {{
            "azathioprine": {{"name": "azathioprine", "guidelines": [{{"annotations": [{{
                "classification": "Strong", "drugRecommendation": "{JOINT}",
                "phenotypes": {{"TPMT": "{IM}", "NUDT15": "{IM}"}},
                "genotypes": [{{"diplotypes": [{}, {}]}}]}}]}}]}},
            "mercaptopurine": {{"name": "mercaptopurine", "guidelines": [{{"annotations": [{{
                "classification": "Strong",
                "drugRecommendation": "Synthetic recommendation for TPMT intermediate alone.",
                "phenotypes": {{"TPMT": "{IM}"}},
                "genotypes": [{{"diplotypes": [{}]}}]}}]}}]}},
            "thioguanine": {{"name": "thioguanine", "guidelines": [{{"annotations": [{{
                "classification": "Strong",
                "drugRecommendation": "Synthetic recommendation for NUDT15 intermediate alone.",
                "phenotypes": {{"NUDT15": "{IM}"}},
                "genotypes": [{{"diplotypes": [{}]}}]}}]}}]}}
        }}}}}}"#,
        tpmt.join(", "),
        named("TPMT", "*1/*1"),
        named("NUDT15", "*1/*2"),
        named("TPMT", "*1/*1"),
        named("NUDT15", "*1/*2"),
    ))
    .unwrap()
}

/// The (gene, drug) pairs a report releases.
fn released_drugs(work: &Scratch, name: &str, data: &Value) -> Vec<(String, String)> {
    let text = recommendations(work, name, data, &Consensus::NotGiven);
    released(&text, data)
        .iter()
        .map(|r| (r.0.clone(), r.1.clone()))
        .collect()
}

/// The possible diplotypes of one entry are one result, read whole: one
/// of them with an allele PharmCAT could not name, or one that is no call
/// beside one that is, leaves the gene with no genotype, whatever its
/// place in the list. The call state, the partial state and the guidance
/// are the same in both orders, and no recommendation for TPMT or for the
/// two genes together is released. The control is two complete
/// diplotypes of one phenotype.
#[test]
fn the_possible_diplotypes_of_a_gene_give_one_result_in_either_order() {
    let work = Scratch::new("candidates");
    let dip = |label: &str| format!(r#"{{"label": "{label}", "phenotypes": ["{IM}"]}}"#);
    let tpmt = |data: &Value| match og_pgx::report::parse_genes(data) {
        og_pgx::report::Parsed::Ok(calls) => calls
            .into_iter()
            .find(|c| c.gene == "TPMT")
            .map(|c| (c.called, c.partial(), c.phenotype)),
        _ => None,
    };
    let only_nudt15 = [("NUDT15".to_owned(), "thioguanine".to_owned())];
    let control = thiopurine_candidates(&[dip("*1/*1"), dip("*1/*1")]);
    assert_eq!(
        released_drugs(&work, "control", &control).len(),
        4,
        "two complete diplotypes release all four"
    );
    let mut wrong = Vec::new();
    for (n, pair) in [
        ["*1/*1", "*1/Unknown"],
        ["*1/*1", "Unknown/Unknown"],
        ["*1/*1", "*1|?"],
        ["*1/*1", "N/A"],
        ["*1/*1", "?"],
    ]
    .iter()
    .enumerate()
    {
        let forward = thiopurine_candidates(&[dip(pair[0]), dip(pair[1])]);
        let backward = thiopurine_candidates(&[dip(pair[1]), dip(pair[0])]);
        if tpmt(&forward) != tpmt(&backward) {
            wrong.push(format!(
                "{pair:?}: {:?} one way, {:?} the other",
                tpmt(&forward),
                tpmt(&backward)
            ));
        }
        for (way, data) in [("forward", &forward), ("backward", &backward)] {
            let got = released_drugs(&work, &format!("C{n}-{way}"), data);
            if got != only_nudt15 {
                wrong.push(format!("{pair:?} {way}: released {got:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The allele names of a diplotype are evidence beside its label. A label
/// that reads as a complete call over a name that is none (`*1/*1` over
/// `*1` and `Unknown`) hides an allele PharmCAT could not name, and a
/// label of other star alleles than the names (`*4/*4` over `*1` and
/// `*1`) leaves nothing to say which is the result. Neither is a call
/// that takes guidance, for a gene of step 36 or any other. The controls
/// are names that are the alleles of the label, in either order.
#[test]
fn allele_names_that_speak_against_the_label_leave_no_call_to_guide() {
    let work = Scratch::new("names-vs-label");
    let dip = |label: &str, names: [&str; 2]| {
        format!(
            r#"{{"label": "{label}", "phenotypes": ["{IM}"],
            "allele1": {{"name": "{}"}}, "allele2": {{"name": "{}"}}}}"#,
            names[0], names[1]
        )
    };
    let only_nudt15 = [("NUDT15".to_owned(), "thioguanine".to_owned())];
    let control = thiopurine_candidates(&[dip("*1/*1", ["*1", "*1"])]);
    assert_eq!(released_drugs(&work, "control", &control).len(), 4);
    let mut wrong = Vec::new();
    for (n, names) in [
        ["*1", "Unknown"],
        ["Unknown", "*1"],
        ["*1", "?"],
        ["*1", "."],
        ["*1", "N/A"],
        ["*1", "Indeterminate"],
        ["*1", "No Result"],
        ["*1", "*3A"],
        ["*3A", "*3A"],
    ]
    .iter()
    .enumerate()
    {
        let data = thiopurine_candidates(&[dip("*1/*1", *names)]);
        let got = released_drugs(&work, &format!("N{n}"), &data);
        if got != only_nudt15 {
            wrong.push(format!("TPMT *1/*1 over {names:?}: released {got:?}"));
        }
    }
    // An outside call of CYP2D6 that step 36's table confirms by its label.
    let rows = [("CYP2D6", "*4/*4", "yes")];
    let confirmed = Consensus::Rows(&rows);
    for layout in ["genes map", "genes by source", "genes list"] {
        let tag = layout.replace(' ', "-");
        let same = cyp2d6_report(
            layout,
            "CYP2D6",
            "CYP2D6",
            "OUTSIDE",
            "*4/*4",
            Some(["*4", "*4"]),
        );
        let text = recommendations(&work, &format!("D-same-{tag}"), &same, &confirmed);
        assert_eq!(
            released(&text, &same).len(),
            1,
            "{layout}: names that are the label's alleles keep the call"
        );
        for (n, names) in [["*1", "*1"], ["*4", "*1"], ["*4", "Unknown"]]
            .iter()
            .enumerate()
        {
            let data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", "OUTSIDE", "*4/*4", Some(*names));
            if called_genes(&data) != Vec::<String>::new() {
                wrong.push(format!("{layout}: CYP2D6 *4/*4 over {names:?} is a call"));
            }
            let text = recommendations(&work, &format!("D{n}-{tag}"), &data, &confirmed);
            let got = released(&text, &data);
            if !got.is_empty() {
                wrong.push(format!(
                    "{layout}: CYP2D6 *4/*4 over {names:?} released {got:?}"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// CYP4F2 has no function phenotype in PharmCAT, so its warfarin rule is
/// read from the number of `*3` copies. A diplotype with an allele
/// PharmCAT could not name gives no such number: the copy without a name
/// may be `*3` or not. With no read of the position either, no dose rule
/// and no copy count is printed. The control is the complete diplotype.
#[test]
fn a_partial_cyp4f2_diplotype_gives_no_warfarin_rule_and_no_copy_count() {
    let work = Scratch::new("cyp4f2-partial");
    let report = |label: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CYP4F2": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "{label}", "phenotypes": []}}]}}}},
            "drugs": {{"{CPIC}": {{}}}}}}"#
        ))
        .unwrap()
    };
    let text = recommendations(&work, "control", &report("*1/*3"), &Consensus::NotGiven);
    assert!(
        text.contains("Warfarin (CPIC)") && text.contains("the diplotype names *3"),
        "the complete diplotype gives the rule: {text}"
    );
    let mut wrong = Vec::new();
    for (n, label) in [
        "*3/Unknown",
        "*3/?",
        "*3/.",
        "Unknown/*3",
        "*3|?",
        "*3/No Result",
    ]
    .iter()
    .enumerate()
    {
        let text = recommendations(
            &work,
            &format!("P{n}"),
            &report(label),
            &Consensus::NotGiven,
        );
        if text.contains("Warfarin (CPIC)") || text.contains("the diplotype names *3") {
            wrong.push(format!("{label}: {text}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The bases PharmCAT read at rs4244285 belong to the sample, in
/// whichever collection of the report the entry with them stands. A
/// CYP2C19 `*38/*38` beside `A/A` at the position is held for review in
/// the `genes` section, in `geneResults`, and in both, and when only the
/// entry of the other collection holds the read. The control is the same
/// entries beside `G/G`.
#[test]
fn a_cyp2c19_marker_read_holds_the_call_in_every_collection_of_the_report() {
    let work = Scratch::new("c19-collections");
    const NM: &str = "Normal Metabolizer";
    let variants = |call: &str| {
        format!(
            r#", "variants": [{{"position": 94781859, "dbSnpId": "rs4244285", "call": "{call}", "alleles": ["*2"]}}]"#
        )
    };
    let listed = |read: &str| {
        format!(
            r#""genes": {{"CYP2C19": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "*38/*38", "phenotypes": ["{NM}"]}}]{read}}}}}"#
        )
    };
    let scalar = |read: &str| {
        format!(
            r#""geneResults": [{{"gene": "CYP2C19", "callSource": "MATCHER",
            "diplotype": "*38/*38", "phenotype": "{NM}"{read}}}]"#
        )
    };
    let report = |collections: &[String]| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", {},
            "drugs": {{"{CPIC}": {{
                "amitriptyline": {{"name": "amitriptyline", "guidelines": [{{"annotations": [{{
                    "classification": "Strong",
                    "drugRecommendation": "Synthetic recommendation for CYP2C19 normal.",
                    "phenotypes": {{"CYP2C19": "{NM}"}},
                    "genotypes": [{{"diplotypes": [{{"gene": "CYP2C19", "label": "*38/*38"}}]}}]}}]}}]}}
            }}}}}}"#,
            collections.join(", ")
        ))
        .unwrap()
    };
    let places = |read: &str| {
        let (with, none) = (variants(read), String::new());
        vec![
            ("genes", vec![listed(&with)]),
            ("geneResults", vec![scalar(&with)]),
            ("both", vec![listed(&with), scalar(&with)]),
            (
                "read in geneResults only",
                vec![listed(&none), scalar(&with)],
            ),
            ("read in genes only", vec![listed(&with), scalar(&none)]),
        ]
    };
    let review = |data: &Value| match og_pgx::report::parse_genes(data) {
        og_pgx::report::Parsed::Ok(calls) => calls
            .iter()
            .any(|c| c.gene == "CYP2C19" && !c.called && c.phenotype.contains("rs4244285")),
        _ => false,
    };
    let mut wrong = Vec::new();
    for (place, collections) in places("G/G") {
        let data = report(&collections);
        if called_genes(&data) != ["CYP2C19"] {
            wrong.push(format!("G/G, {place}: CYP2C19 is not called"));
        }
    }
    for (place, collections) in places("A/A") {
        let data = report(&collections);
        if !review(&data) {
            wrong.push(format!("A/A, {place}: CYP2C19 is not held for review"));
        }
        let got = released_drugs(&work, &format!("held-{}", place.replace(' ', "-")), &data);
        if !got.is_empty() {
            wrong.push(format!("A/A, {place}: released {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A defining position is read only when its genotype names every base.
/// A genotype with a no-call text in the place of one (`./.`, `.|.`,
/// `A/.`, `N/A`, `No Result`, with or without spaces) is a position that
/// was not read, as `null` and a blank are: the call rests on it, so the
/// gene is incomplete. The control is a complete genotype.
#[test]
fn a_genotype_with_a_part_that_names_no_base_is_a_position_not_read() {
    let unread = |call: &str| {
        let data = loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{"TPMT": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}}],
            "variants": [{{"position": 18143724, "dbSnpId": "rs1800460", "call": {call}, "alleles": ["*3B"]}}]}}}}}}"#
        ))
        .unwrap();
        match og_pgx::report::parse_genes(&data) {
            og_pgx::report::Parsed::Ok(calls) => (calls[0].unread.clone(), calls[0].incomplete()),
            other => panic!("{call}: {other:?}"),
        }
    };
    assert_eq!(unread(r#""C/C""#), (Vec::<String>::new(), false));
    assert_eq!(unread(r#""C|T""#), (Vec::<String>::new(), false));
    assert_eq!(unread("null"), (vec!["rs1800460".to_owned()], true));
    let mut wrong = Vec::new();
    for call in [
        "./.",
        ".|.",
        "A/.",
        "./A",
        " ./. ",
        ". / .",
        "N/A",
        "No Result",
        "?/?",
        "A|?",
        "Unknown",
    ] {
        let got = unread(&format!(r#""{call}""#));
        if got != (vec!["rs1800460".to_owned()], true) {
            wrong.push(format!("{call:?}: {got:?}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Every row of rs4244285 in the report is a read of the sample. Two rows
/// with `A/A`, two that differ in either order, a row with spaces around
/// its bases and rows in two collections that differ all hold CYP2C19
/// `*38/*38` for review: more than one row is never "no evidence". The
/// controls are rows that all read `G/G`.
#[test]
fn every_cyp2c19_marker_row_is_read_and_rows_that_differ_hold_the_call() {
    const NM: &str = "Normal Metabolizer";
    let row = |call: &str| {
        format!(
            r#"{{"position": 94781859, "dbSnpId": "rs4244285", "call": "{call}", "alleles": ["*2"]}}"#
        )
    };
    let variants = |calls: &[&str]| {
        if calls.is_empty() {
            String::new()
        } else {
            let rows: Vec<String> = calls.iter().map(|c| row(c)).collect();
            format!(r#", "variants": [{}]"#, rows.join(", "))
        }
    };
    let report = |listed: &[&str], scalar: Option<&[&str]>| {
        let mut collections = vec![format!(
            r#""genes": {{"CYP2C19": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "*38/*38", "phenotypes": ["{NM}"]}}]{}}}}}"#,
            variants(listed)
        )];
        if let Some(calls) = scalar {
            collections.push(format!(
                r#""geneResults": [{{"gene": "CYP2C19", "callSource": "MATCHER",
                "diplotype": "*38/*38", "phenotype": "{NM}"{}}}]"#,
                variants(calls)
            ));
        }
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", {}}}"#,
            collections.join(", ")
        ))
        .unwrap()
    };
    let review = |data: &Value| match og_pgx::report::parse_genes(data) {
        og_pgx::report::Parsed::Ok(calls) => calls
            .iter()
            .any(|c| c.gene == "CYP2C19" && !c.called && c.phenotype.contains("rs4244285")),
        _ => false,
    };
    let mut wrong = Vec::new();
    for (what, listed, scalar) in [
        ("G/G twice", &["G/G", "G/G"][..], None),
        ("G / G", &["G / G"][..], None),
        ("G/G in both", &["G/G"][..], Some(&["G/G"][..])),
    ] {
        if called_genes(&report(listed, scalar)) != ["CYP2C19"] {
            wrong.push(format!("{what}: CYP2C19 is not called"));
        }
    }
    for (what, listed, scalar) in [
        ("A/A twice", &["A/A", "A/A"][..], None),
        ("A/A then G/G", &["A/A", "G/G"][..], None),
        ("G/G then A/A", &["G/G", "A/A"][..], None),
        ("A / A", &["A / A"][..], None),
        ("A | A", &["A | A"][..], None),
        (
            "A/A then a row with three bases",
            &["A/A", "A/A/A"][..],
            None,
        ),
        (
            "G/G in genes, A/A in geneResults",
            &["G/G"][..],
            Some(&["A/A"][..]),
        ),
        (
            "A/A in genes, G/G in geneResults",
            &["A/A"][..],
            Some(&["G/G"][..]),
        ),
        (
            "A/A twice in geneResults",
            &[][..],
            Some(&["A/A", "A/A"][..]),
        ),
    ] {
        if !review(&report(listed, scalar)) {
            wrong.push(format!("{what}: CYP2C19 is not held for review"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The read of rs2108622 that gives CYP4F2's warfarin rule for a partial
/// diplotype is every row for the position, in every collection and
/// layout of the report. The rule is printed only when all of them give
/// one complete genotype, whatever their order: rows that differ, and a
/// row without a complete genotype, give no rule. One row gives the rule
/// in the `genes` map, by gene and by source, in the `genes` list and in
/// `geneResults`.
#[test]
fn the_cyp4f2_read_is_every_row_in_every_layout_and_in_any_order() {
    let work = Scratch::new("cyp4f2-reads");
    let variants = |calls: &[&str]| {
        let rows: Vec<String> = calls
            .iter()
            .map(|c| format!(r#"{{"position": 15879621, "dbSnpId": "rs2108622", "call": "{c}"}}"#))
            .collect();
        format!(r#""variants": [{}]"#, rows.join(", "))
    };
    let report = |layout: &str, calls: &[&str]| {
        let listed = format!(
            r#""callSource": "MATCHER", "sourceDiplotypes": [{{"label": "*3/Unknown", "phenotypes": []}}], {}"#,
            variants(calls)
        );
        let genes = match layout {
            "genes map" => format!(r#""genes": {{"CYP4F2": {{{listed}}}}}"#),
            "genes by source" => format!(r#""genes": {{"CPIC": {{"CYP4F2": {{{listed}}}}}}}"#),
            "genes list" => format!(r#""genes": [{{"geneSymbol": "CYP4F2", {listed}}}]"#),
            _ => format!(
                r#""geneResults": [{{"gene": "CYP4F2", "callSource": "MATCHER", "diplotype": "*3/Unknown",
                "phenotype": "no phenotype assigned", {}}}]"#,
                variants(calls)
            ),
        };
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", {genes}, "drugs": {{"{CPIC}": {{}}}}}}"#
        ))
        .unwrap()
    };
    let mut wrong = Vec::new();
    let mut n = 0;
    let mut rule = |layout: &str, calls: &[&str]| {
        n += 1;
        let text = recommendations(
            &work,
            &format!("R{n}"),
            &report(layout, calls),
            &Consensus::NotGiven,
        );
        (text.contains("Warfarin (CPIC)"), text)
    };
    for layout in LAYOUTS {
        for (calls, shown) in [
            (&["C/T"][..], "rs2108622 reads C/T, one copy"),
            (&["C/T", "C/T"][..], "rs2108622 reads C/T, one copy"),
            (&["T/C", "C/T"][..], "rs2108622 reads T/C, one copy"),
            (&["C / T"][..], "rs2108622 reads C/T, one copy"),
            (&["T/T", "T/T"][..], "rs2108622 reads T/T, two copies"),
        ] {
            let (given, text) = rule(layout, calls);
            if !given || !text.contains(shown) {
                wrong.push(format!(
                    "{layout}, {calls:?}: no rule from the read: {text}"
                ));
            }
        }
        for calls in [
            &["C/T", "C/C"][..],
            &["C/C", "C/T"][..],
            &["T/T", "C/T"][..],
            &["C/T", "T/T"][..],
            &["C/T", "./."][..],
            &["./.", "C/T"][..],
            &["C/T", "C/"][..],
            &["C/T/T"][..],
        ] {
            let (given, text) = rule(layout, calls);
            if given {
                wrong.push(format!("{layout}, {calls:?}: a rule is printed: {text}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// An entry of the diplotype list that is no object (`null`, a text) is a
/// possible diplotype that cannot be read, so it holds the gene as an
/// empty object does, in either order. Without a label, the allele names
/// are all a diplotype says: a second allele that is given and has no
/// name (`null`, an empty object, a `null` name) is an allele PharmCAT
/// could not name. Beside a label, `"allele2": null` is how PharmCAT
/// writes a diplotype of one allele, and it stays a call.
#[test]
fn a_candidate_that_is_no_object_and_an_allele_given_without_a_name_hold_the_gene() {
    let work = Scratch::new("malformed-candidates");
    let whole = format!(r#"{{"label": "*1/*1", "phenotypes": ["{IM}"]}}"#);
    let named = |second: &str| {
        format!(r#"{{"phenotypes": ["{IM}"], "allele1": {{"name": "*1"}}{second}}}"#)
    };
    let only_nudt15 = [("NUDT15".to_owned(), "thioguanine".to_owned())];
    for (what, control) in [
        ("one whole diplotype", vec![whole.clone()]),
        (
            "two names and no label",
            vec![named(r#", "allele2": {"name": "*1"}"#)],
        ),
    ] {
        let data = thiopurine_candidates(&control);
        let tag = format!("control-{}", what.replace(' ', "-"));
        assert_eq!(released_drugs(&work, &tag, &data).len(), 4, "{what}");
    }
    let mut wrong = Vec::new();
    for (n, (what, candidates)) in [
        ("null last", vec![whole.clone(), "null".to_owned()]),
        ("null first", vec!["null".to_owned(), whole.clone()]),
        ("a text last", vec![whole.clone(), r#""*1/*1""#.to_owned()]),
        ("a number first", vec!["7".to_owned(), whole.clone()]),
        ("an empty object last", vec![whole.clone(), "{}".to_owned()]),
        (
            "allele2 null, no label",
            vec![named(r#", "allele2": null"#)],
        ),
        ("allele2 empty, no label", vec![named(r#", "allele2": {}"#)]),
        (
            "allele2 with a null name, no label",
            vec![named(r#", "allele2": {"name": null}"#)],
        ),
        (
            "allele2 with no name, no label",
            vec![named(r#", "allele2": {"function": "x"}"#)],
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let data = thiopurine_candidates(&candidates);
        let got = released_drugs(&work, &format!("M{n}"), &data);
        if got != only_nudt15 {
            wrong.push(format!("{what}: released {got:?}"));
        }
    }
    // PharmCAT's own layout of a diplotype with one allele.
    let one_allele = loads(
        r#"{"pharmcatVersion": "3.4.0", "genes": {"MT-RNR1": {"callSource": "MATCHER",
        "sourceDiplotypes": [{"label": "1555A>G", "phenotypes": ["increased risk of aminoglycoside-induced hearing loss"],
        "allele1": {"name": "1555A>G"}, "allele2": null}]}}}"#,
    )
    .unwrap();
    if called_genes(&one_allele) != ["MT-RNR1"] {
        wrong.push("a labelled diplotype of one allele is no call".to_owned());
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// `N/A` after the `*` of a star allele is `N/A`: `*1/*N/A`, `*N/A/*1`,
/// `*1|*N/A` and `*1/*n / a` name one allele and no pair. No
/// recommendation is released for them, and CYP4F2 `*3/*N/A` gives no
/// warfarin rule.
#[test]
fn not_applicable_after_a_star_is_no_allele_and_releases_no_guidance() {
    let work = Scratch::new("star-na");
    assert_eq!(
        released_drugs(&work, "control", &thiopurine_pair("*1/*3A", "*1/*2", false)).len(),
        4
    );
    let mut wrong = Vec::new();
    for (n, label) in [
        "*1/*N/A",
        "*N/A/*1",
        "*1|*N/A",
        "*1/*n / a",
        "*1/* N/A",
        "*1/*2/*3",
    ]
    .iter()
    .enumerate()
    {
        for (gene, other, data) in [
            (
                "TPMT",
                ("NUDT15".to_owned(), "thioguanine".to_owned()),
                thiopurine_pair(label, "*1/*2", false),
            ),
            (
                "NUDT15",
                ("TPMT".to_owned(), "mercaptopurine".to_owned()),
                thiopurine_pair("*1/*3A", label, true),
            ),
        ] {
            let got = released_drugs(&work, &format!("L{n}-{gene}"), &data);
            if got != [other] {
                wrong.push(format!("{gene} {label:?}: {got:?}"));
            }
        }
    }
    let cyp4f2 = |label: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CYP4F2": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "{label}", "phenotypes": []}}]}}}},
            "drugs": {{"{CPIC}": {{}}}}}}"#
        ))
        .unwrap()
    };
    let text = recommendations(&work, "F-control", &cyp4f2("*1/*3"), &Consensus::NotGiven);
    assert!(text.contains("Warfarin (CPIC)"), "{text}");
    for (n, label) in ["*3/*N/A", "*N/A/*3", "*3|*n/a"].iter().enumerate() {
        let text = recommendations(
            &work,
            &format!("F{n}"),
            &cyp4f2(label),
            &Consensus::NotGiven,
        );
        if text.contains("Warfarin (CPIC)") {
            wrong.push(format!("CYP4F2 {label}: {text}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// One CYP2D6 diplotype in two spellings of its repeated copies is one
/// diplotype: a label of `*1/*36x2+*10` over the names `*36+*36+*10` and
/// `*1` is the call step 36 passed on, and the report reader keeps it.
/// Names that are other alleles than the label still leave no call.
#[test]
fn a_cyp2d6_label_and_names_in_two_spellings_of_a_tandem_are_one_call() {
    let mut wrong = Vec::new();
    for layout in ["genes map", "genes by source", "genes list"] {
        for (label, names) in [
            ("*1/*36x2+*10", ["*36+*36+*10", "*1"]),
            ("*1/*36+*36+*10", ["*1", "*36x2+*10"]),
            ("*1x2/*4", ["*4", "*1+*1"]),
            ("*4/*1+*1", ["*1x2", "*4"]),
        ] {
            let data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", "OUTSIDE", label, Some(names));
            if called_genes(&data) != ["CYP2D6"] {
                wrong.push(format!("{layout}: {label} over {names:?} is no call"));
            }
        }
        for (label, names) in [
            ("*4/*4", ["*1", "*1"]),
            ("*1/*36x2+*10", ["*36+*10", "*1"]),
            ("*1x2/*4", ["*4", "*1"]),
        ] {
            let data = cyp2d6_report(layout, "CYP2D6", "CYP2D6", "OUTSIDE", label, Some(names));
            if !called_genes(&data).is_empty() {
                wrong.push(format!("{layout}: {label} over {names:?} is a call"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A name is one allele. A diplotype in the place of one allele name
/// (`*1/*1` under `allele1`, with `allele2` `null` or left out, or the
/// other way round) is no proof of the label above it: the names are
/// counted, one for each allele of the label, before two spellings of a
/// CYP2D6 tandem are compared. No recommendation is released on such an
/// entry, and CYP2D6 has no call. The controls are the same labels over
/// one name for each allele.
#[test]
fn a_diplotype_in_the_place_of_one_allele_name_is_no_proof_of_the_label() {
    let work = Scratch::new("name-slots");
    let tpmt =
        |alleles: &str| format!(r#"{{"label": "*1/*1", "phenotypes": ["{IM}"], {alleles}}}"#);
    let control = thiopurine_candidates(&[tpmt(
        r#""allele1": {"name": "*1"}, "allele2": {"name": "*1"}"#,
    )]);
    assert_eq!(released_drugs(&work, "control", &control).len(), 4);
    let only_nudt15 = [("NUDT15".to_owned(), "thioguanine".to_owned())];
    let mut wrong = Vec::new();
    for (n, (what, alleles)) in [
        (
            "allele1 is the pair, allele2 null",
            r#""allele1": {"name": "*1/*1"}, "allele2": null"#,
        ),
        (
            "allele1 null, allele2 is the pair",
            r#""allele1": null, "allele2": {"name": "*1/*1"}"#,
        ),
        (
            "allele1 is the pair, no allele2",
            r#""allele1": {"name": "*1/*1"}"#,
        ),
        (
            "allele2 is the pair, no allele1",
            r#""allele2": {"name": "*1/*1"}"#,
        ),
        (
            "allele1 is a phased pair, allele2 null",
            r#""allele1": {"name": "*1|*1"}, "allele2": null"#,
        ),
        (
            "allele1 is the pair with spaces, allele2 null",
            r#""allele1": {"name": " *1 / *1 "}, "allele2": null"#,
        ),
        (
            "one name for two alleles",
            r#""allele1": {"name": "*1"}, "allele2": null"#,
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let data = thiopurine_candidates(&[tpmt(alleles)]);
        let got = released_drugs(&work, &format!("S{n}"), &data);
        if got != only_nudt15 {
            wrong.push(format!("TPMT, {what}: released {got:?}"));
        }
    }
    let cyp2d6 = |label: &str, alleles: &str| {
        loads(&format!(
            r#"{{"pharmcatVersion": "3.4.0", "genes": {{"CYP2D6": {{"callSource": "MATCHER",
            "sourceDiplotypes": [{{"label": "{label}", "phenotypes": ["{PM}"], {alleles}}}]}}}}}}"#
        ))
        .unwrap()
    };
    for (label, alleles) in [
        (
            "*4/*4",
            r#""allele1": {"name": "*4"}, "allele2": {"name": "*4"}"#,
        ),
        (
            "*1/*36x2+*10",
            r#""allele1": {"name": "*36+*36+*10"}, "allele2": {"name": "*1"}"#,
        ),
    ] {
        assert_eq!(called_genes(&cyp2d6(label, alleles)), ["CYP2D6"], "{label}");
    }
    for (label, alleles) in [
        ("*4/*4", r#""allele1": {"name": "*4/*4"}, "allele2": null"#),
        ("*4/*4", r#""allele1": null, "allele2": {"name": "*4/*4"}"#),
        ("*4/*4", r#""allele1": {"name": "*4/*4"}"#),
        (
            "*1/*36x2+*10",
            r#""allele1": {"name": "*36+*36+*10/*1"}, "allele2": null"#,
        ),
        (
            "*1x2/*4",
            r#""allele1": {"name": "*4/*1+*1"}, "allele2": null"#,
        ),
    ] {
        if !called_genes(&cyp2d6(label, alleles)).is_empty() {
            wrong.push(format!("CYP2D6 {label} over {alleles} is a call"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
