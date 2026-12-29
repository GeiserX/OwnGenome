//! What the caller passes on stdin: `{"results": <the results body the page
//! gets>, "scope": <the scope of the summary those results were built from>}`,
//! and the person's sex.
//!
//! - Sex: the sex step 16 (indexcov) infers, from `{run}/{run}_sex_check.tsv`,
//!   when it is male or female, or unknown from a whole genome (`assessed` is
//!   yes: the copy numbers fit neither sex); else the results body's
//!   `person.inferred_sex`, by the same rule (`inferred_sex_assessed`), then
//!   `person.declared_sex`; else unknown.
//! - Findings: `results.findings`, one object per finding, in the page's
//!   order. Each keeps the fields the map places and labels it with.
//! - The gated APOE result: the traits card keeps APOE behind its own
//!   warning (`hidden` on the card `traits-panel`). It is not a row of
//!   `results.findings`, so the map adds it as one finding, `apoe`, with
//!   `gate` set, on the APOE gene. Only that the card holds it is read: the
//!   hidden text, which names the genotype, never enters the map.
//! - The run's intervals: `scope.intervals`. They come with the results and
//!   never from the run's `summary.json`, which another run can rewrite
//!   between the read that gave the results and this one.

use pycompat::json::{self, Value};
use std::io::BufRead;
use std::path::Path;

/// Where step 16 writes the sex it infers, under GENOME_DIR. A row of
/// `assets/output_contract.tsv` (the contract-path test checks it).
pub const SEX_PATH: &str = "{sample}/{sample}_sex_check.tsv";

/// The card that keeps APOE behind its warning, and the finding the map
/// makes of it.
pub const GATED_CARD: &str = "traits-panel";
pub const APOE_ID: &str = "apoe";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
    /// Neither measured nor declared: no flag that depends on sex is set.
    Unknown,
}

impl Sex {
    pub fn word(self) -> &'static str {
        match self {
            Sex::Male => "male",
            Sex::Female => "female",
            Sex::Unknown => "unknown",
        }
    }

    fn from_word(s: &str) -> Sex {
        match s.trim().to_ascii_lowercase().as_str() {
            "male" => Sex::Male,
            "female" => Sex::Female,
            _ => Sex::Unknown,
        }
    }
}

/// One finding of the results body, as the map reads it.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Finding {
    pub id: String,
    /// `act`, `medicine`, `review`, `carrier`, `trust` or `info`.
    pub level: String,
    /// True for a finding below `act` that the page closes with the act ones
    /// (an unconfirmed class 5 structural variant, a held CPSR match).
    pub close_with_act: bool,
    /// Set for a finding the page keeps behind its own warning (`apoe`).
    pub gate: Option<String>,
    /// `chrom:pos` or `chrom:start-end`, 1-based, as the page's reads link.
    pub viewer: Option<String>,
    pub gene: Option<String>,
    pub title: String,
    /// The evidence row `Variant`, when there is one.
    pub hgvs: Option<String>,
    /// The evidence row `Genotype`, when there is one.
    pub genotype: Option<String>,
    /// Whether the finding carries a `Genotype caveat` evidence row: its
    /// genotype is a caller's call to confirm (a structural variant's).
    pub genotype_caveat: bool,
    pub steps: Vec<String>,
}

/// The findings part of stdin.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Findings {
    /// No results body, or one without `findings`.
    Missing,
    /// `findings` is there but is not a list: the reason.
    Unreadable(String),
    Read(Vec<Finding>),
}

/// How `summary.scope` affects genome-wide ROH completeness.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RohScope {
    /// Whole genome, or a genotyping array covering all 22 autosomes (arrays
    /// remain complete for ROH per og-summary's scope rules).
    GenomeWide,
    /// Fewer than 22 autosomes were covered.
    MissingAutosomes,
    /// Exome capture or targeted intervals: sites may appear on all 22
    /// autosomes, but calls cover only the targeted regions.
    PartialRegions,
}

/// The facts the map needs from stdin.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Facts {
    /// The sex the results body gives (the TSV is read apart: [`sex_file`]).
    pub sex: Sex,
    pub findings: Findings,
    /// `scope.intervals`: the regions the run was limited to, as written.
    pub intervals: Option<String>,
    /// Whether `scope` restricts ROH from being a whole-genome result.
    pub roh_scope: RohScope,
}

fn text(v: Option<&Value>) -> Option<String> {
    match v {
        Some(Value::Str(s)) if !s.trim().is_empty() => Some(s.clone()),
        _ => None,
    }
}

/// The value of the evidence row named `name`, if any.
fn evidence(f: &Object, name: &str) -> Option<String> {
    let Some(Value::Array(rows)) = f.get("evidence") else {
        return None;
    };
    rows.iter().find_map(|r| match r {
        Value::Array(pair) if pair.len() == 2 && pair[0] == Value::Str(name.to_owned()) => {
            text(pair.get(1))
        }
        _ => None,
    })
}

fn finding(v: &Value) -> Option<Finding> {
    let Value::Object(f) = v else {
        return None;
    };
    let id = text(f.get("id"))?;
    let steps = match f.get("steps") {
        Some(Value::Array(a)) => a
            .iter()
            .filter_map(|s| match s {
                Value::Str(s) => Some(s.clone()),
                Value::Int(i) => Some(i.to_string()),
                _ => None,
            })
            .collect(),
        _ => Vec::new(),
    };
    Some(Finding {
        id,
        level: text(f.get("level")).unwrap_or_else(|| "info".to_owned()),
        close_with_act: f.get("close_with_act") == Some(&Value::Bool(true)),
        gate: text(f.get("gate")),
        viewer: text(f.get("viewer")),
        gene: text(f.get("gene")),
        title: text(f.get("title")).unwrap_or_default(),
        hgvs: evidence(f, "Variant"),
        genotype: evidence(f, "Genotype"),
        genotype_caveat: evidence(f, "Genotype caveat").is_some_and(|c| !c.trim().is_empty()),
        steps,
    })
}

type Object = indexmap::IndexMap<String, Value>;

/// The card of the results body that keeps APOE behind its warning, when
/// it holds something there.
fn gated_card(results: &Object) -> Option<&Object> {
    let Some(Value::Array(chapters)) = results.get("chapters") else {
        return None;
    };
    chapters
        .iter()
        .filter_map(|ch| match ch {
            Value::Object(ch) => match ch.get("sections") {
                Some(Value::Array(cards)) => Some(cards),
                _ => None,
            },
            _ => None,
        })
        .flatten()
        .find_map(|c| match c {
            Value::Object(c)
                if c.get("id") == Some(&Value::Str(GATED_CARD.to_owned()))
                    && c.get("hidden").is_some_and(pycompat::value::truthy) =>
            {
                Some(c)
            }
            _ => None,
        })
}

/// The gated APOE finding: placed on the APOE gene, with the card's steps
/// and never a genotype.
fn apoe(card: &Object) -> Finding {
    let steps = match card.get("steps") {
        Some(Value::Array(s)) => s
            .iter()
            .filter_map(|x| match x {
                Value::Str(s) => Some(s.clone()),
                _ => None,
            })
            .collect(),
        _ => Vec::new(),
    };
    Finding {
        id: APOE_ID.to_owned(),
        level: "info".to_owned(),
        gate: Some(APOE_ID.to_owned()),
        gene: Some("APOE".to_owned()),
        title: "APOE".to_owned(),
        steps,
        ..Finding::default()
    }
}

/// Parses the stdin body. Empty input is no facts; anything else must be a
/// JSON object.
pub fn parse(bytes: &[u8]) -> Result<Facts, String> {
    let text = std::str::from_utf8(bytes).map_err(|_| "stdin is not UTF-8".to_owned())?;
    if text.trim().is_empty() {
        return Ok(Facts {
            sex: Sex::Unknown,
            findings: Findings::Missing,
            intervals: None,
            roh_scope: RohScope::GenomeWide,
        });
    }
    let v = json::loads(text).map_err(|e| format!("stdin is not JSON: {e}"))?;
    let Value::Object(top) = v else {
        return Err("stdin is not a JSON object".to_owned());
    };
    let results = match top.get("results") {
        Some(Value::Object(r)) => Some(r),
        _ => None,
    };
    let person = results.and_then(|r| r.get("person"));
    let word = |key: &str| match person {
        Some(Value::Object(p)) => match p.get(key) {
            Some(Value::Str(s)) => Sex::from_word(s),
            _ => Sex::Unknown,
        },
        _ => Sex::Unknown,
    };
    // Missing or null in a results body from before the field was there: the
    // declared sex is then used, as before.
    let assessed = matches!(person, Some(Value::Object(p))
        if matches!(p.get("inferred_sex_assessed"), Some(Value::Bool(true))));
    let sex = match word("inferred_sex") {
        Sex::Unknown if !assessed => word("declared_sex"),
        known => known,
    };
    let findings = match results.map(|r| (r, r.get("findings"))) {
        None | Some((_, None)) => Findings::Missing,
        Some((r, Some(Value::Array(list)))) => {
            let mut out: Vec<Finding> = list.iter().filter_map(finding).collect();
            let has_apoe = out
                .iter()
                .any(|f| f.id == APOE_ID || f.gate.as_deref() == Some(APOE_ID));
            if !has_apoe && let Some(card) = gated_card(r) {
                out.push(apoe(card));
            }
            Findings::Read(out)
        }
        Some((_, Some(_))) => Findings::Unreadable("results.findings is not a list".to_owned()),
    };
    let (intervals, roh_scope) = match top.get("scope") {
        Some(Value::Object(scope)) => {
            let intervals = self::text(scope.get("intervals"));
            let mark = self::text(scope.get("mark"));
            let missing_autosomes =
                matches!(scope.get("autosomes_covered"), Some(Value::Int(n)) if *n < 22);
            let is_array = mark.as_deref().is_some_and(|m| m.contains("array"));
            let is_exome = mark.as_deref().is_some_and(|m| m.contains("exome"));
            let other_partial =
                matches!(scope.get("partial"), Some(Value::Bool(true))) && !is_array;
            let roh_scope = if missing_autosomes {
                RohScope::MissingAutosomes
            } else if intervals.is_some() || is_exome || other_partial {
                RohScope::PartialRegions
            } else {
                RohScope::GenomeWide
            };
            (intervals, roh_scope)
        }
        _ => (None, RohScope::GenomeWide),
    };
    Ok(Facts {
        sex,
        findings,
        intervals,
        roh_scope,
    })
}

/// The sex in `{run}/{run}_sex_check.tsv` under `root`, when the file is
/// there and says male or female, or unknown with `assessed` yes: that genome
/// fits neither sex, and the declared one must not replace it. A missing or
/// unreadable file, or an `unknown` that was not assessed, gives `None`, and
/// the results body decides.
pub fn sex_file(root: &Path, run: &str) -> Option<Sex> {
    let path = root.join(SEX_PATH.replace("{sample}", run));
    let mut lines = og_io::open(&path).ok()?.lines();
    let head = lines.next()?.ok()?;
    let row = lines.next()?.ok()?;
    let cell = |name: &str| {
        head.split('\t')
            .position(|h| h.trim_start_matches('#') == name)
            .and_then(|col| row.split('\t').nth(col))
    };
    match Sex::from_word(cell("inferred_sex")?) {
        Sex::Unknown if cell("assessed") != Some("yes") => None,
        known => Some(known),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sex_from_reads_then_declared() {
        let p = |s: &str| parse(s.as_bytes()).map(|f| f.sex);
        assert_eq!(p(""), Ok(Sex::Unknown));
        assert_eq!(p("{}"), Ok(Sex::Unknown));
        assert_eq!(
            p(r#"{"results":{"person":{"inferred_sex":"female","declared_sex":"male"}}}"#),
            Ok(Sex::Female)
        );
        assert_eq!(
            p(r#"{"results":{"person":{"inferred_sex":"unknown","declared_sex":"Male"}}}"#),
            Ok(Sex::Male)
        );
        // Not assessed (a slice): the declared sex. Assessed and neither sex
        // (45,X): unknown stays. A null is an older summary, read as before.
        for (assessed, want) in [
            ("false", Sex::Male),
            ("true", Sex::Unknown),
            ("null", Sex::Male),
        ] {
            assert_eq!(
                p(&format!(
                    r#"{{"results":{{"person":{{"inferred_sex":"unknown","inferred_sex_assessed":{assessed},"declared_sex":"male"}}}}}}"#
                )),
                Ok(want),
                "{assessed}"
            );
        }
        assert_eq!(
            p(r#"{"results":{"person":{"inferred_sex":null,"declared_sex":null}}}"#),
            Ok(Sex::Unknown)
        );
        assert!(p("[1]").is_err());
        assert!(p("{").is_err());
    }

    #[test]
    fn the_sex_file_keeps_an_unknown_only_when_it_was_assessed() {
        let root = std::env::temp_dir().join(format!("og-map-sex-{}", std::process::id()));
        std::fs::create_dir_all(root.join("S")).unwrap();
        for (table, want) in [
            ("inferred_sex\tassessed\nmale\tyes\n", Some(Sex::Male)),
            ("inferred_sex\tassessed\nunknown\tyes\n", Some(Sex::Unknown)),
            ("inferred_sex\tassessed\nunknown\tno\n", None),
            // From before the column was there.
            ("inferred_sex\nfemale\n", Some(Sex::Female)),
            ("inferred_sex\nunknown\n", None),
        ] {
            std::fs::write(root.join("S/S_sex_check.tsv"), table).unwrap();
            assert_eq!(sex_file(&root, "S"), want, "{table}");
        }
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn findings_and_the_gated_card() {
        let p = |s: &str| parse(s.as_bytes()).unwrap().findings;
        assert_eq!(p(""), Findings::Missing);
        assert_eq!(p(r#"{"results":{}}"#), Findings::Missing);
        assert!(matches!(
            p(r#"{"results":{"findings":{}}}"#),
            Findings::Unreadable(_)
        ));
        let body = r#"{"results":{"findings":[
            {"id":"sf-x","level":"act","title":"T","gene":"BRCA2","viewer":"chr13:5",
             "steps":["24"],"evidence":[["Variant","c.1A>G"],["Genotype","het"]]},
            {"level":"act"},
            {"id":"q","title":"Q"}],
          "chapters":[{"sections":[{"id":"traits-panel","steps":["42"],
                                    "hidden":{"summary":"S","text":"secret"}}]}]}}"#;
        let Findings::Read(f) = p(body) else {
            panic!("not read")
        };
        // The finding with no id cannot be referenced and is dropped.
        assert_eq!(f.len(), 3);
        assert_eq!(f[0].hgvs.as_deref(), Some("c.1A>G"));
        assert_eq!(f[0].genotype.as_deref(), Some("het"));
        assert_eq!(f[0].steps, ["24"]);
        assert_eq!((f[1].id.as_str(), f[1].level.as_str()), ("q", "info"));
        assert_eq!(f[2].id, "apoe");
        assert_eq!(f[2].gate.as_deref(), Some("apoe"));
        assert_eq!(
            (f[2].gene.as_deref(), f[2].genotype.as_deref()),
            (Some("APOE"), None)
        );
        assert_eq!(f[2].steps, ["42"]);
        // No hidden part on the card: no APOE finding.
        let Findings::Read(f) = p(&body.replace(
            r#""hidden":{"summary":"S","text":"secret"}"#,
            r#""hidden":null"#,
        )) else {
            panic!("not read")
        };
        assert_eq!(f.len(), 2);
    }
}
