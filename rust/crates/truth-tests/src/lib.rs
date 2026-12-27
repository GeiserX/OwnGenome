//! Rebuild a synthetic run after removing one piece of evidence. Every
//! fault must change its own result as well as obey the cross-report rules.
#![cfg(test)]

#[path = "../../og-couple/tests/common/mod.rs"]
mod common;
mod family;
mod fixture;
mod mcp;
mod properties;

use common::{Dir, repo};
use properties::Claims;
use pycompat::json as py;
use serde_json::{Value, json};
use std::{fs, path::Path, sync::OnceLock};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Fault {
    Complete,
    MissingChromosome,
    Intervals,
    Unreadable,
    NoHeader,
    InvalidLength,
    LowQuality,
    UnreadPosition,
    Withdrawn,
    UnnamedAllele,
}

fn json_value(value: &py::Value) -> Value {
    serde_json::from_str(&py::dumps(value, &py::Dump::default()).unwrap()).unwrap()
}

fn rows(v: &Value) -> &[Value] {
    v.as_array().expect("expected a list")
}

struct Reference;
impl og_facts::build::Genome for Reference {
    fn get(&mut self, _: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((beg..end).map(|p| b"ACGT"[(p % 4) as usize]).collect())
    }
}

struct Run {
    summary: Value,
    live: Value,
    mcp: mcp::Answers,
    claims: Claims,
}

impl Run {
    fn build(fault: Fault) -> Self {
        Self::with_export(fault, |_| {})
    }

    fn with_export(fault: Fault, change: impl FnOnce(&mut Value)) -> Self {
        let d = fixture::directory(fault);
        let summary = fixture::collect(&d, fault);
        let raw = py::loads(&summary.to_string()).unwrap();
        let live = json_value(&og_live::results::build("S", &raw, None).unwrap());
        let mcp = mcp::read(&d, &summary);
        let panels = og_facts::panels::Panels::load(Path::new(&repo("assets"))).unwrap();
        let built =
            og_facts::build::build("S", Path::new(&d.path("")), &panels, &mut Reference).unwrap();
        let mut doc = json_value(&built.doc);
        change(&mut doc);
        let claims = Claims::read(&doc, &built.warnings, &summary, &live, &mcp.assessment, &d);
        Self {
            summary,
            live,
            mcp,
            claims,
        }
    }

    fn card(&self, id: &str) -> &Value {
        rows(&self.live["chapters"])
            .iter()
            .flat_map(|ch| rows(&ch["sections"]))
            .find(|card| card["id"] == id)
            .unwrap()
    }
}

fn complete() -> &'static Run {
    static CONTROL: OnceLock<Run> = OnceLock::new();
    CONTROL.get_or_init(|| {
        let run = Run::build(Fault::Complete);
        assert_eq!(run.mcp.report["state"], "ready");
        assert_eq!(run.mcp.screen_status, "assessed");
        let [hit] = rows(&run.mcp.cftr) else {
            panic!("expected one CFTR finding")
        };
        assert_eq!(hit["gene"], "CFTR");
        assert_eq!(hit["level"], "carrier");
        assert_eq!(run.mcp.assessment["gene_status"], "assessed");
        assert_eq!(run.summary["scope"]["partial"], false);
        assert_eq!(run.summary["scope"]["autosomes_covered"], 22);
        assert!(run.summary["sections"]["roh"]["data"]["relationship"].is_string());
        for key in ["clinvar", "roh", "cpic"] {
            assert_eq!(run.summary["sections"][key]["state"], "ok");
            assert_eq!(run.card(key)["state"], "ran");
            assert!(run.claims.head(key).ran);
        }
        run.claims.check_control();
        run
    })
}

fn weaken(fault: Fault) -> Run {
    let before = complete();
    let after = Run::build(fault);
    before.claims.check(&after.claims);
    if matches!(
        fault,
        Fault::MissingChromosome
            | Fault::Intervals
            | Fault::Unreadable
            | Fault::NoHeader
            | Fault::InvalidLength
    ) {
        assert_eq!(after.mcp.screen_status, "partly_assessed");
        assert_eq!(after.mcp.assessment["status"], "partly_assessed");
    }
    assert_eq!(after.mcp.report["scope"], after.mcp.assessment["scope"]);
    assert_eq!(
        after.mcp.report["scope"]["partial"],
        after.summary["scope"]["partial"]
    );
    after
}

fn limited(fault: Fault) -> Run {
    let run = weaken(fault);
    run.claims.brca1_not_assessed();
    assert_eq!(run.mcp.assessment["gene_status"], "outside_scope");
    assert_eq!(run.summary["scope"]["partial"], true);
    assert!(run.summary["sections"]["roh"]["data"]["relationship"].is_null());
    for key in ["clinvar", "roh"] {
        let mark = run.summary["sections"][key]["partial"].as_str().unwrap();
        assert!(mark.starts_with("partial:"));
        assert!(run.claims.text.contains(mark));
        assert!(
            run.claims
                .html_section(key)
                .contains(og_render::escape::e(mark).as_ref())
        );
        assert!(run.claims.head(key).lines.join("\n").contains(mark));
        assert!(
            rows(&run.card(key)["notes"])
                .iter()
                .any(|note| note.as_str().unwrap().contains(mark))
        );
    }
    run
}

#[test]
fn missing_chromosome() {
    let run = limited(Fault::MissingChromosome);
    assert_eq!(
        run.mcp.report["scope"]["autosomes"]
            .as_array()
            .unwrap()
            .len(),
        21
    );
    assert!(!rows(&run.mcp.report["scope"]["autosomes"]).contains(&json!("chr17")));
}

#[test]
fn intervals_with_all_chromosomes_present() {
    let run = limited(Fault::Intervals);
    assert_eq!(run.summary["scope"]["autosomes_covered"], 22);
    assert!(complete().summary["sections"]["roh"]["data"]["f_roh"].is_number());
    assert!(run.summary["sections"]["roh"]["data"]["f_roh"].is_null());
}

fn unreadable(fault: Fault, key: &str) {
    let run = weaken(fault);
    assert_eq!(run.summary["sections"][key]["state"], "unreadable");
    assert!(!run.claims.head(key).ran);
    assert!(run.claims.html_section(key).contains(">Unreadable<"));
    assert!(run.claims.html_section(key).contains("could not be read"));
    assert!(run.claims.text.contains("could not be read"));
    assert_eq!(run.card(key)["state"], "failed");
    assert_eq!(run.card(key)["attention"], true);
    assert_eq!(run.mcp.report["state"], "unreadable");
    for gaps in [&run.live["not_run"], &run.mcp.assessment["not_run"]] {
        assert!(
            rows(gaps)
                .iter()
                .any(|line| line.as_str().unwrap().contains("(unreadable)"))
        );
    }
    if key == "clinvar" {
        run.claims.brca1_not_assessed();
        assert_eq!(run.mcp.assessment["gene_status"], "unreadable");
        assert!(!run.claims.confidence.contains_key("CFTR"));
    }
}

#[test]
fn unreadable_saved_section_with_old_counts() {
    unreadable(Fault::Unreadable, "clinvar");
}

#[test]
fn missing_hits_header() {
    unreadable(Fault::NoHeader, "clinvar");
}

#[test]
fn nonnumeric_segment_length() {
    unreadable(Fault::InvalidLength, "roh");
}

#[test]
fn low_genotype_quality() {
    let run = weaken(Fault::LowQuality);
    assert_eq!(
        run.summary["sections"]["clinvar"]["data"]["hits"][0]["low_confidence"],
        true
    );
    assert!(!complete().claims.text.contains("low-confidence call (GQ 5"));
    assert!(run.claims.text.contains("low-confidence call (GQ 5"));
    assert!(run.claims.confidence["CFTR"] < complete().claims.confidence["CFTR"]);
    let level = |run: &Run| {
        rows(&run.live["findings"])
            .iter()
            .find(|r| r["gene"] == "CFTR")
            .unwrap()["level"]
            .clone()
    };
    assert_eq!(level(complete()), "carrier");
    assert_eq!(level(&run), "review");
    let hits = rows(&run.mcp.cftr);
    assert!(hits.len() <= rows(&complete().mcp.cftr).len());
    for hit in hits {
        assert_eq!(hit["gene"], "CFTR");
        assert_eq!(hit["level"], "review");
    }
    family::weak_call();
}

#[test]
fn unread_defining_position() {
    let run = weaken(Fault::UnreadPosition);
    run.claims.holds_pair("NUDT15", "TPMT", "azathioprine");
    assert!(run.claims.text.contains("rs116855232"));
    assert!(run.claims.confidence["NUDT15"] < complete().claims.confidence["NUDT15"]);
    assert!(
        run.card("cpic")["table"]
            .to_string()
            .contains("rs116855232")
    );
}

#[test]
fn unnamed_allele() {
    let run = weaken(Fault::UnnamedAllele);
    run.claims.holds_pair("TPMT", "NUDT15", "azathioprine");
    assert!(run.claims.text.contains("*1/Unknown"));
    assert!(run.claims.confidence["TPMT"] < complete().claims.confidence["TPMT"]);
}

#[test]
fn withdrawn_consensus() {
    let run = weaken(Fault::Withdrawn);
    run.claims.holds_pair("CYP2D6", "CYP2C19", "amitriptyline");
    // The withdrawn call must remove the joint row from the other
    // gene's matched list, even if a later check would hide its text.
    assert!(
        !run.claims
            .cpic_for("CYP2C19")
            .contains("- amitriptyline [CPIC")
    );
    assert!(!run.claims.confidence.contains_key("CYP2D6"));
    assert_eq!(run.summary["sections"]["cpic"]["data"]["not_called"], 1);
}
