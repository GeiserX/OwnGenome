//! What the caller passes on stdin, and the summary the layers read.
//!
//! stdin is `{"results": <the results body the page gets>, "summary": <the
//! run's summary>}`; both keys may be left out, and empty input is no
//! facts. The findings and the veil come from `results` exactly as the map
//! reads them (`og_map::facts`).
//!
//! The summary is what `og summary collect` makes of the run folder. The
//! live site passes the one it serves (the accepted snapshot's), and
//! `"summary": null` when it serves none: then no summary is read at all.
//! Without the key, `{run}/summary.json` is read, when it stays inside the
//! run's folder. Either way it is used only when the run's secondary-findings
//! choice allows it: with the choice off, a summary that is not the
//! filtered one (`secondary_findings: false`) is not read at all, the way
//! the live site refuses it, and a finding of `results` on a gene reported
//! only as a secondary finding is dropped before the veil is built.

use og_map::facts::{self, Facts, Findings};
use pycompat::json::{self, Value};
use std::path::Path;

/// The report's summary under GENOME_DIR. A row of the contract.
pub const SUMMARY_PATH: &str = "{sample}/summary.json";

/// The facts of stdin and the summary to read.
#[derive(Debug, Clone)]
pub struct Input {
    pub facts: Facts,
    pub summary: Option<Value>,
    /// Why there is no summary, when there is none.
    pub summary_note: Option<String>,
    /// The person's secondary-findings choice (false when it cannot be read).
    pub secondary: bool,
}

impl Input {
    /// Parses stdin and finds the summary, for a person whose
    /// secondary-findings choice is `secondary` ([`crate::Request::secondary`]).
    /// Err is a usage error (stdin that is not a JSON object).
    pub fn read(root: &Path, run: &str, stdin: &[u8], secondary: bool) -> Result<Input, String> {
        let mut facts = facts::parse(stdin)?;
        // With the choice off, a finding on a secondary-only gene is not one
        // this person asked for: it never reaches dict.veil.
        if !secondary && let Findings::Read(list) = &mut facts.findings {
            list.retain(|f| {
                !f.gene
                    .as_deref()
                    .is_some_and(og_summary::secondary_findings::hides)
            });
        }
        let text = std::str::from_utf8(stdin).map_err(|_| "stdin is not UTF-8".to_owned())?;
        // The summary key: an object is the summary, an explicit null says
        // the caller has none (the live site serves none for the run, so the
        // folder's is not read either), and no key reads the folder's.
        let given = if text.trim().is_empty() {
            None
        } else {
            match json::loads(text).map_err(|e| format!("stdin is not JSON: {e}"))? {
                Value::Object(mut top) => match top.shift_remove("summary") {
                    Some(v @ Value::Object(_)) => Some(Some(v)),
                    Some(Value::Null) => Some(None),
                    None => None,
                    Some(_) => return Err("stdin's summary is not a JSON object".to_owned()),
                },
                _ => return Err("stdin is not a JSON object".to_owned()),
            }
        };
        let (summary, mut note) = match given {
            Some(Some(v)) => (Some(v), None),
            Some(None) => (
                None,
                Some("the site serves no summary for this run yet".to_owned()),
            ),
            None => saved(root, run),
        };
        let summary = summary.filter(|v| {
            let ok = secondary || og_runlog::files::filtered(v);
            if !ok {
                note = Some(
                    "the summary is not the filtered one this person's secondary-findings choice needs"
                        .to_owned(),
                );
            }
            ok
        });
        Ok(Input {
            facts,
            summary,
            summary_note: note,
            secondary,
        })
    }
}

/// `{run}/summary.json`, or why it is not there.
fn saved(root: &Path, run: &str) -> (Option<Value>, Option<String>) {
    let rel = SUMMARY_PATH.replace("{sample}", run);
    let path = root.join(&rel);
    if std::fs::symlink_metadata(&path).is_ok() && !crate::contained(root, run, &path) {
        return (
            None,
            Some(format!(
                "{rel} leads out of the run's folder, so it is not read"
            )),
        );
    }
    match std::fs::read_to_string(&path) {
        Ok(text) => match json::loads(&text) {
            Ok(v @ Value::Object(_)) => (Some(v), None),
            Ok(_) => (None, Some(format!("{rel}: not a JSON object"))),
            Err(e) => (None, Some(format!("{rel}: {e}"))),
        },
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            (None, Some(format!("no summary yet: {rel} is not there")))
        }
        Err(e) => (None, Some(format!("{rel}: {e}"))),
    }
}

/// `summary.sections[key]` when its state is `ok`: (its `source`, its `data`).
pub fn section<'a>(summary: Option<&'a Value>, key: &str) -> Result<(String, &'a Value), String> {
    let get = |v: &'a Value, k: &str| match v {
        Value::Object(o) => o.get(k),
        _ => None,
    };
    let Some(summary) = summary else {
        return Err(String::new());
    };
    let Some(sec) = get(summary, "sections").and_then(|s| get(s, key)) else {
        return Err(format!("the summary has no {key} section"));
    };
    let source = match get(sec, "source") {
        Some(Value::Str(s)) => s.clone(),
        _ => String::new(),
    };
    match get(sec, "state") {
        Some(Value::Str(s)) if s == "ok" => {}
        state => {
            let note = match get(sec, "note") {
                Some(Value::Str(n)) if !n.is_empty() => n.clone(),
                _ => format!(
                    "its state is {}",
                    match state {
                        Some(Value::Str(s)) => s.as_str(),
                        _ => "unknown",
                    }
                ),
            };
            return Err(note);
        }
    }
    match get(sec, "data") {
        Some(d @ Value::Object(_)) => Ok((source, d)),
        _ => Err(format!("the summary's {key} section has no data")),
    }
}

/// `v[k]` of an object.
pub fn get<'a>(v: &'a Value, k: &str) -> Option<&'a Value> {
    match v {
        Value::Object(o) => o.get(k),
        _ => None,
    }
}

/// `v[k]` as text, when it is a non-empty string.
pub fn text<'a>(v: &'a Value, k: &str) -> Option<&'a str> {
    match get(v, k) {
        Some(Value::Str(s)) if !s.trim().is_empty() => Some(s.as_str()),
        _ => None,
    }
}

/// `v[k]` as a list.
pub fn list<'a>(v: &'a Value, k: &str) -> &'a [Value] {
    match get(v, k) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

/// `v[k]` as a number: an int or a float, or a string holding one.
pub fn num(v: &Value, k: &str) -> Option<f64> {
    match get(v, k) {
        Some(Value::Int(i)) => Some(*i as f64),
        Some(Value::Float(f)) if f.is_finite() => Some(*f),
        Some(Value::Str(s)) => pycompat::num::parse_float(s.trim())
            .ok()
            .filter(|f| f.is_finite()),
        _ => None,
    }
}
