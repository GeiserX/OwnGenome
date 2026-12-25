//! The genes PharmCAT and pypgx (step 32) both called with different
//! diplotypes: the one rule for the export, the family table, the findings and
//! the reports.
//!
//! Step 27 compares the two calls. When step 32 runs again after it, the
//! comparison is older than pypgx's call and the summary leaves it out. That
//! is no agreement: the disagreement stands in step 27's own warnings, and it
//! holds for as long as the CPIC table is used.

use og_pgx::sections::disagreed_gene;
use pycompat::json::Value;
use std::borrow::Cow;

/// Said of a warning whose comparison is no longer the current one.
pub const EARLIER: &str =
    "Step 27 compared an earlier pypgx call: run step 27 again. Until then, this warning stays";

#[derive(Debug, Clone, PartialEq)]
pub struct Disagreement {
    pub gene: String,
    /// pypgx's diplotype in the current comparison. `None`: only a warning of
    /// step 27 names the gene, and its comparison is an earlier one.
    pub pypgx: Option<String>,
    /// Both phenotypes are normal without a copy-number change: PharmCAT's
    /// call and its guidance stand.
    pub both_normal: bool,
    /// Step 27's warning, as [`shown_warning`] gives it.
    pub warning: Option<String>,
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, key| match v {
        Value::Object(m) => m.get(*key),
        _ => None,
    })
}

fn text<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    match get(v, path) {
        Some(Value::Str(s)) => Some(s),
        _ => None,
    }
}

/// A list of a section that has a result, of this run or an earlier one.
fn list<'a>(summary: &'a Value, section: &str, path: &[&str]) -> &'a [Value] {
    let part = get(summary, &["sections", section])
        .filter(|s| matches!(text(s, &["state"]), Some("ok" | "stale")));
    match part
        .and_then(|s| get(s, &["data"]))
        .and_then(|d| get(d, path))
    {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

fn conflicts(summary: &Value) -> &[Value] {
    list(summary, "pypgx", &["comparison", "conflict_genes"])
}

pub fn disagreements(summary: &Value) -> Vec<Disagreement> {
    let mut out: Vec<Disagreement> = conflicts(summary)
        .iter()
        .filter_map(|c| {
            Some(Disagreement {
                gene: text(c, &["gene"])?.to_owned(),
                pypgx: Some(text(c, &["pypgx"]).unwrap_or("no call").to_owned()),
                both_normal: matches!(get(c, &["both_normal"]), Some(Value::Bool(true))),
                warning: None,
            })
        })
        .collect();
    for w in list(summary, "cpic", &["warnings"]) {
        let Value::Str(w) = w else { continue };
        let Some(gene) = disagreed_gene(w) else {
            continue;
        };
        let warning = Some(shown_warning(summary, w).into_owned());
        match out.iter_mut().find(|d| d.gene == gene) {
            // Step 27 warns of no gene whose two phenotypes are normal.
            Some(d) => (d.both_normal, d.warning) = (false, warning),
            None => out.push(Disagreement {
                gene: gene.to_owned(),
                pypgx: None,
                both_normal: false,
                warning,
            }),
        }
    }
    out
}

/// A warning of step 27 as a reader shows it: one about a disagreement that
/// the current comparison does not hold says so first, because pypgx's
/// current call may be another one than it names.
pub fn shown_warning<'a>(summary: &Value, warning: &'a str) -> Cow<'a, str> {
    match disagreed_gene(warning) {
        Some(gene)
            if !conflicts(summary)
                .iter()
                .any(|c| text(c, &["gene"]) == Some(gene)) =>
        {
            Cow::Owned(format!("{EARLIER}: {warning}"))
        }
        _ => Cow::Borrowed(warning),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const WARNING: &str = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer).";

    fn summary(cpic: &str, warning: &str, conflicts: &str) -> Value {
        pycompat::json::loads(&format!(
            r#"{{"sections":{{"cpic":{{"state":"{cpic}","data":{{"warnings":["{warning}"]}}}},
                "pypgx":{{"state":"ok","data":{{"comparison":{{"conflict_genes":[{conflicts}]}}}}}}}}}}"#
        ))
        .unwrap()
    }

    #[test]
    fn a_disagreement_outlives_the_comparison_it_was_found_in() {
        let row = r#"{"gene":"CYP2C19","pharmcat":"*1/*1","pypgx":"*1/*2"}"#;
        let current = disagreements(&summary("ok", WARNING, row));
        assert_eq!(current.len(), 1);
        assert_eq!(current[0].pypgx.as_deref(), Some("*1/*2"));
        assert_eq!(current[0].warning.as_deref(), Some(WARNING));

        let expired = disagreements(&summary("ok", WARNING, ""));
        assert_eq!(expired.len(), 1);
        assert_eq!(
            (expired[0].gene.as_str(), &expired[0].pypgx),
            ("CYP2C19", &None)
        );
        assert!(!expired[0].both_normal);
        assert_eq!(
            expired[0].warning.as_deref(),
            Some(format!("{EARLIER}: {WARNING}").as_str())
        );
        // A CPIC table that is not used, and a warning of another kind.
        assert!(disagreements(&summary("unreadable", WARNING, "")).is_empty());
        assert!(disagreements(&summary("ok", "PharmCAT has no result", "")).is_empty());
    }

    #[test]
    fn two_normal_phenotypes_are_no_doubt_unless_step_27_warns() {
        let row = r#"{"gene":"CYP2C19","pharmcat":"*1/*1","pypgx":"*1/*38","both_normal":true}"#;
        assert!(disagreements(&summary("ok", "", row))[0].both_normal);
        assert!(!disagreements(&summary("ok", WARNING, row))[0].both_normal);
    }
}
