use super::*;
use og_render::{model::Summary, text};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Confidence {
    Low,
    Medium,
    High,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Assessment {
    NotAssessed,
    Partial,
    Assessed,
}

type Coverage = BTreeMap<(String, String), Assessment>;
type Evidence = BTreeSet<(String, String)>;

#[derive(Default)]
pub struct Claims {
    coverage: Coverage,
    coverage_notes: BTreeMap<(String, String), String>,
    pub confidence: BTreeMap<String, Confidence>,
    gaps: Evidence,
    guidance: Evidence,
    pub text: String,
    html: String,
    cpic: String,
    heads: BTreeMap<String, text::Head>,
}

impl Claims {
    pub fn head(&self, key: &str) -> &text::Head {
        &self.heads[key]
    }

    pub fn html_section(&self, key: &str) -> &str {
        self.html
            .split_once(&format!(r#" id="{key}">"#))
            .expect("section in HTML report")
            .1
            .split_once("</section>")
            .unwrap()
            .0
    }

    pub fn read(
        doc: &Value,
        warnings: &[String],
        summary: &Value,
        live: &Value,
        assessment: &Value,
        d: &Dir,
    ) -> Self {
        let mut out = Self::default();
        for row in rows(&doc["coverage"]) {
            let key = (string(&row["panel"]), string(&row["id"]));
            let state = match row["state"].as_str().unwrap() {
                "assessed" => Assessment::Assessed,
                "partial" => Assessment::Partial,
                "not_assessed" => Assessment::NotAssessed,
                other => panic!("unknown coverage {other}"),
            };
            if let Some(note) = row["note"].as_str().filter(|note| !note.is_empty()) {
                out.coverage_notes.insert(key.clone(), note.to_owned());
            }
            assert!(out.coverage.insert(key, state).is_none());
        }
        for fact in rows(&doc["facts"]) {
            let gene = string(&fact["gene"]);
            let level = match fact["confidence"]["level"].as_str().unwrap() {
                "high" => Confidence::High,
                "medium" => Confidence::Medium,
                "low" => Confidence::Low,
                other => panic!("unknown confidence {other}"),
            };
            // The fixture has at most one fact per gene. A second one must
            // not silently overwrite the first in the comparison.
            assert!(out.confidence.insert(gene.clone(), level).is_none());
            if let Some(limits) = fact.get("limitations") {
                out.notes(&gene, limits);
            }
            if let Some(drugs) = fact.get("drug_guidance") {
                for drug in rows(drugs) {
                    assert!(out.guidance.insert((gene.clone(), drug.to_string())));
                }
            }
        }
        for warning in warnings {
            out.gaps.insert(("export".into(), warning.clone()));
        }
        for (source, v) in [("summary", summary), ("live", live), ("mcp", assessment)] {
            for key in ["not_run", "not_assessed"] {
                out.notes(&format!("{source}/{key}"), &v[key]);
            }
        }
        out.notes("cpic", &summary["sections"]["cpic"]["data"]["warnings"]);
        for card in rows(&live["chapters"])
            .iter()
            .flat_map(|ch| rows(&ch["sections"]))
        {
            for key in ["caveat", "notes"] {
                out.notes(&format!("live/{}/{key}", card["id"]), &card[key]);
            }
        }
        for finding in rows(&live["findings"]) {
            let level = string(&finding["level"]);
            if matches!(level.as_str(), "act" | "medicine") {
                out.guidance
                    .insert((format!("live/{level}"), string(&finding["id"])));
            }
        }
        let parsed = Summary::parse(&summary.to_string()).unwrap();
        let (text, failed) = text::report_using(&parsed, og_render::chapters::writer).unwrap();
        assert!(failed.is_empty(), "report writers failed: {failed:?}");
        out.text = text;
        let (html, failed_html) =
            og_render::html::report_using(&parsed, None, og_render::chapters::writer).unwrap();
        assert!(
            failed_html.is_empty(),
            "HTML writers failed: {failed_html:?}"
        );
        out.html = html;
        for gap in text::gaps(&parsed, &failed).unwrap() {
            assert!(out.text.contains(&gap), "missing report gap {gap}");
            out.gaps.insert(("report".into(), gap));
        }
        for key in ["clinvar", "roh", "cpic"] {
            out.heads
                .insert(key.into(), text::head(&parsed, key, None).unwrap().unwrap());
        }
        out.cpic = fs::read_to_string(d.path("cpic/S_cpic_recommendations.txt")).unwrap();
        for line in out
            .cpic
            .lines()
            .map(str::trim)
            .filter(|l| l.starts_with("- ") && !l.contains("]: Not given here."))
        {
            out.guidance.insert(("cpic".into(), line.into()));
        }
        out
    }

    fn notes(&mut self, source: &str, notes: &Value) {
        for note in rows(notes) {
            self.gaps.insert((source.into(), string(note)));
        }
    }

    pub fn check(&self, after: &Self) {
        assert_eq!(
            after.coverage.len(),
            self.coverage.len(),
            "lost coverage rows"
        );
        for (key, level) in &after.coverage {
            assert!(
                *level <= self.coverage[key],
                "assessment increased for {key:?}"
            );
        }
        // A stronger hold can replace the previous explanation, for
        // example when a partially measured gene falls outside scope.
        for (key, note) in &self.coverage_notes {
            let remaining = after
                .coverage_notes
                .get(key)
                .unwrap_or_else(|| panic!("lost coverage limitation for {key:?}"));
            if self.coverage[key] == after.coverage[key] {
                assert_eq!(remaining, note, "lost coverage limitation for {key:?}");
            }
        }
        for (gene, level) in &after.confidence {
            assert!(
                self.confidence.get(gene).is_some_and(|old| level <= old),
                "confidence increased for {gene}"
            );
        }
        assert!(
            self.gaps.is_subset(&after.gaps),
            "lost warning: {:?}",
            self.gaps.difference(&after.gaps).next()
        );
        assert!(
            after.guidance.is_subset(&self.guidance),
            "new guidance: {:?}",
            after.guidance.difference(&self.guidance).next()
        );
    }

    pub fn check_control(&self) {
        assert!(!self.gaps.is_empty());
        assert!(!self.coverage_notes.is_empty());
        assert_eq!(self.confidence["CFTR"], Confidence::High);
        assert_eq!(self.coverage[&brca1()], Assessment::Assessed);
        for (gene, drug) in [
            ("NUDT15", "azathioprine"),
            ("TPMT", "azathioprine"),
            ("CYP2D6", "amitriptyline"),
            ("CYP2C19", "amitriptyline"),
        ] {
            assert_eq!(self.confidence[gene], Confidence::High);
            assert_eq!(
                self.coverage[&("cpic".into(), gene.into())],
                Assessment::Assessed
            );
            assert!(
                self.guidance
                    .iter()
                    .any(|(g, row)| g == gene && row.contains(drug))
            );
        }
        for (gene, drug) in [("TPMT", "azathioprine"), ("CYP2C19", "amitriptyline")] {
            assert!(
                self.cpic_for(gene).contains(&format!("- {drug} [CPIC")),
                "missing {drug} under {gene}"
            );
            assert!(
                self.guidance
                    .iter()
                    .any(|(g, line)| g == "cpic" && line.starts_with(&format!("- {drug} ["))),
                "missing CPIC recommendation for {drug}"
            );
        }
    }

    pub fn cpic_for(&self, gene: &str) -> &str {
        let head = format!("  {gene} -- ");
        self.cpic
            .split_once("Affected Medications:")
            .unwrap()
            .1
            .split_once(&head)
            .map_or("", |(_, block)| block.split("\n\n").next().unwrap())
    }

    pub fn brca1_not_assessed(&self) {
        assert_eq!(
            self.coverage[&brca1()],
            Assessment::NotAssessed,
            "BRCA1 coverage did not drop"
        );
    }

    pub fn holds_pair(&self, gene: &str, partner: &str, drug: &str) {
        assert!(self.coverage[&("cpic".into(), gene.into())] < Assessment::Assessed);
        for item @ (source, row) in &complete().claims.guidance {
            // A live finding may also move to review or disappear.
            if source.starts_with("live/") {
                continue;
            }
            let held =
                source == gene || source == partner || (source == "cpic" && row.contains(drug));
            assert_eq!(self.guidance.contains(item), !held, "{source}: {row}");
        }
    }
}

fn brca1() -> (String, String) {
    (og_facts::build::ACMG_SF.into(), "BRCA1".into())
}

fn string(v: &Value) -> String {
    v.as_str().unwrap().to_owned()
}

#[test]
#[should_panic(expected = "assessment increased")]
fn rejects_false_reassurance() {
    let mut before = Claims::default();
    let key = ("clinical".to_owned(), "BRCA1".to_owned());
    before.coverage.insert(key.clone(), Assessment::NotAssessed);
    let mut after = Claims::default();
    after.coverage.insert(key, Assessment::Assessed);
    before.check(&after);
}

#[test]
#[should_panic(expected = "confidence increased")]
fn rejects_confidence_upgrade() {
    let mut before = Claims::default();
    before.confidence.insert("CFTR".into(), Confidence::Low);
    let mut after = Claims::default();
    after.confidence.insert("CFTR".into(), Confidence::High);
    before.check(&after);
}

#[test]
#[should_panic(expected = "lost warning")]
fn rejects_removed_limit() {
    let mut before = Claims::default();
    before.notes("TPMT", &json!(["NUDT15 position not read"]));
    before.check(&Claims::default());
}

#[test]
#[should_panic(expected = "new guidance")]
fn rejects_added_recommendation() {
    let mut after = Claims::default();
    after
        .guidance
        .insert(("TPMT".into(), "Synthetic recommendation".into()));
    Claims::default().check(&after);
}

#[test]
#[should_panic(expected = "lost coverage rows")]
fn rejects_missing_coverage_row() {
    let after = Run::with_export(Fault::LowQuality, |doc| {
        doc["coverage"]
            .as_array_mut()
            .unwrap()
            .retain(|row| row["id"] != "BRCA1");
    });
    complete().claims.check(&after.claims);
}

#[test]
#[should_panic(expected = "lost coverage limitation")]
fn rejects_missing_coverage_limitation() {
    let after = Run::with_export(Fault::UnreadPosition, |doc| {
        let (panel, gene) = complete().claims.coverage_notes.keys().next().unwrap();
        let row = doc["coverage"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|row| row["panel"] == *panel && row["id"] == *gene)
            .unwrap();
        row.as_object_mut().unwrap().remove("note").unwrap();
    });
    complete().claims.check(&after.claims);
}

#[test]
#[should_panic(expected = "BRCA1 coverage did not drop")]
fn rejects_assessed_gene_outside_scope() {
    let after = Run::with_export(Fault::MissingChromosome, |doc| {
        let row = doc["coverage"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|row| row["id"] == "BRCA1")
            .unwrap();
        assert_eq!(row["state"], "not_assessed");
        row["state"] = json!("assessed");
    });
    after.claims.brca1_not_assessed();
}
