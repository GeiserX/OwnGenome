//! `og_status`: where each configured sample's run and report stand, and
//! the next step. No finding and no count of findings: those are findings
//! data, and this tool is on at every level.

use super::{Env, ToolError, clean, is_child, opened, run_status, sample_of, sf_of, summary};
use crate::config::Share;
use crate::policy::{Ctx, Sf};
use crate::root::ReadError;
use og_facts::build::CalledScope;
use og_render::model::{State, Summary};
use og_runlog::files::RunStatus;
use pycompat::json::Value;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StatusInput {
    /// The sample's alias. Leave it out to see every configured sample.
    #[serde(default)]
    pub sample: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum RunState {
    None,
    Running,
    Done,
    Failed,
    /// `logs/run_status.tsv` changed while it was read: try again.
    Updating,
    /// `logs/run_status.tsv` is there but this server cannot read it,
    /// most often a file permission. Trying again does not help.
    Unreadable,
    /// `logs/run_status.tsv` is larger than this server reads.
    TooLarge,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ReportState {
    Missing,
    Ready,
    Stale,
    /// Either the file cannot be read or one of its sections is unreadable.
    Unreadable,
    /// The report changed while it was read: it is probably being written.
    Updating,
    /// The report is larger than this server reads.
    TooLarge,
    /// The report was read but could not be understood.
    Malformed,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SecondaryFindings {
    Shown,
    Off,
    Unknown,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, JsonSchema)]
pub struct StepCounts {
    pub done: u32,
    pub planned: u32,
    pub failed: u32,
    pub skipped: u32,
    pub not_finished: u32,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct FailedStep {
    pub step: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Run {
    pub state: RunState,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub started_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub finished_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub steps: Option<StepCounts>,
    pub failed_steps: Vec<FailedStep>,
}

/// Only validated chromosome names and whether regions were restricted.
/// Never echo interval strings (which can name a file or a closed locus).
#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Scope {
    pub partial: bool,
    pub unknown: bool,
    pub intervals: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub autosomes: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chrx: Option<bool>,
}

pub(super) fn scope(value: &Value) -> Option<Scope> {
    let called = CalledScope::parse(value);
    let marked = if let Value::Object(root) = value
        && let Some(Value::Object(sections)) = root.get("sections")
    {
        sections.values().any(|s| str_field(s, "partial").is_some())
    } else {
        false
    };
    let partial = called.partial || marked;
    (partial || called.autosomes.is_some()).then_some(Scope {
        partial,
        unknown: called.unknown,
        intervals: called.intervals,
        autosomes: called.autosomes,
        chrx: called.chrx,
    })
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Report {
    pub state: ReportState,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub generated_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stale_sections: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unreadable_sections: Option<u32>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scope: Option<Scope>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct SampleSettings {
    pub secondary_findings: SecondaryFindings,
    /// The kinds of result this server keeps closed for the sample.
    pub closed: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct SampleStatus {
    pub sample: String,
    pub run: Run,
    pub report: Report,
    /// Database releases the report names, by database.
    pub databases: BTreeMap<String, String>,
    pub settings: SampleSettings,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct StatusOutput {
    /// The sharing level of this server: status or findings.
    pub share: String,
    pub samples: Vec<SampleStatus>,
    pub next_steps: Vec<String>,
}

fn opt(v: Option<&String>) -> Option<String> {
    v.filter(|s| !s.is_empty()).map(|s| clean(s))
}

fn str_field<'a>(v: &'a Value, key: &str) -> Option<&'a str> {
    match v {
        Value::Object(o) => match o.get(key) {
            Some(Value::Str(s)) if !s.is_empty() => Some(s),
            _ => None,
        },
        _ => None,
    }
}

fn run_of(env: &Env, alias: &str, folder: &str, next: &mut Vec<String>) -> (Run, Sf) {
    let st = run_status(env, folder);
    let sf = sf_of(env, folder);
    let (state, line) = match st {
        Ok(Some(st)) => return (run_from(env, alias, &st, next), sf),
        Ok(None) | Err(ReadError::Missing) => (
            RunState::None,
            format!(
                "{alias}: no run found. A run starts from the person's own terminal (docs/getting-started.md)."
            ),
        ),
        Err(ReadError::Updating) => (
            RunState::Updating,
            format!(
                "{alias}: the run's status file changed while it was read; the run is probably writing it. Try again in a minute."
            ),
        ),
        Err(ReadError::TooLarge) => (
            RunState::TooLarge,
            format!(
                "{alias}: the run's status file is larger than this server reads. Read the run's state on the live site."
            ),
        ),
        Err(ReadError::Unreadable | ReadError::Malformed) => (
            RunState::Unreadable,
            format!(
                "{alias}: the run's files are there, but this server cannot read them. This is most often a file permission: the person who owns the genome folder makes the run's files readable by the account the MCP server runs as. Trying again will not help until then."
            ),
        ),
    };
    next.push(line);
    (
        Run {
            state,
            started_utc: None,
            finished_utc: None,
            steps: None,
            failed_steps: Vec::new(),
        },
        sf,
    )
}

fn run_from(env: &Env, alias: &str, st: &RunStatus, next: &mut Vec<String>) -> Run {
    let finished = st.meta.get("finished_utc").is_some_and(|v| !v.is_empty());
    let mut counts = StepCounts::default();
    let mut failed = Vec::new();
    for (step, row) in &st.steps {
        match row.as_str() {
            "ok" => counts.done += 1,
            "planned" if finished => counts.not_finished += 1,
            "planned" => counts.planned += 1,
            "not finished" => counts.not_finished += 1,
            r if r.starts_with("failed") => {
                counts.failed += 1;
                failed.push(FailedStep {
                    step: clean(step),
                    name: env
                        .steps
                        .iter()
                        .find(|(s, _)| s == step)
                        .map(|(_, n)| clean(n)),
                });
            }
            r if r.starts_with("skipped") => counts.skipped += 1,
            _ => {}
        }
    }
    let state = if !finished {
        RunState::Running
    } else if counts.failed + counts.not_finished > 0 {
        RunState::Failed
    } else {
        RunState::Done
    };
    if !failed.is_empty() {
        let steps: Vec<_> = failed.iter().map(|f| f.step.clone()).collect();
        next.push(format!(
            "{alias}: step {} failed. Read docs/troubleshooting.md, then resume the run from the person's own terminal: run-all.sh reuses every finished step.",
            steps.join(", ")
        ));
    }
    Run {
        state,
        started_utc: opt(st.meta.get("started_utc")),
        finished_utc: opt(st.meta.get("finished_utc")),
        steps: Some(counts),
        failed_steps: failed,
    }
}

fn malformed(alias: &str) -> String {
    format!(
        "{alias}: the report was read but could not be understood. If a run is writing it, try again in a minute; if it stays this way, read docs/troubleshooting.md."
    )
}

fn report_of(
    env: &Env,
    alias: &str,
    folder: &str,
    next: &mut Vec<String>,
) -> (Report, BTreeMap<String, String>) {
    let mut dbs = BTreeMap::new();
    let empty = |state| Report {
        state,
        generated_utc: None,
        stale_sections: None,
        unreadable_sections: None,
        scope: None,
    };
    let value = match summary(env, folder) {
        Ok(v) => v,
        Err(e) => {
            let (state, line) = match e {
                ReadError::Missing => (
                    ReportState::Missing,
                    format!("{alias}: no report yet. It is written as the run ends."),
                ),
                ReadError::Updating => (
                    ReportState::Updating,
                    format!(
                        "{alias}: the report changed while it was read; it is probably being written. Try again in a minute."
                    ),
                ),
                ReadError::TooLarge => (
                    ReportState::TooLarge,
                    format!(
                        "{alias}: the report is larger than this server reads. Read it on the live site or in the report file."
                    ),
                ),
                ReadError::Unreadable => (
                    ReportState::Unreadable,
                    format!(
                        "{alias}: the report is there, but this server cannot read it. This is most often a file permission: the person who owns the genome folder makes the report readable by the account the MCP server runs as. Trying again will not help until then."
                    ),
                ),
                ReadError::Malformed => (ReportState::Malformed, malformed(alias)),
            };
            next.push(line);
            return (empty(state), dbs);
        }
    };
    let text = pycompat::json::dumps(&value, &pycompat::json::Dump::default()).unwrap_or_default();
    let Ok(parsed) = Summary::parse(&text) else {
        next.push(malformed(alias));
        return (empty(ReportState::Malformed), dbs);
    };
    let (mut stale, mut unreadable) = (0, 0);
    for sec in parsed.sections() {
        match sec.state {
            State::Stale => stale += 1,
            State::Unreadable | State::Other => unreadable += 1,
            State::Missing | State::Failed | State::Ok => {}
        }
    }
    if unreadable > 0 {
        next.push(format!("{alias}: {unreadable} unreadable section(s). Check the report before interpreting missing results."));
    }
    if let Value::Object(root) = &value
        && let Some(db) = root.get("databases")
        && let Some(c) = str_field(db, "clinvar_release")
    {
        dbs.insert("clinvar".to_owned(), clean(c));
    }
    if stale > 0 {
        next.push(format!(
            "{alias}: {stale} section(s) of the report are older than the run that is redoing them; the report is rewritten as the run ends."
        ));
    }
    (
        Report {
            state: if unreadable > 0 {
                ReportState::Unreadable
            } else if stale > 0 {
                ReportState::Stale
            } else {
                ReportState::Ready
            },
            generated_utc: str_field(&value, "generated_utc").map(clean),
            stale_sections: (stale > 0).then_some(stale),
            unreadable_sections: (unreadable > 0).then_some(unreadable),
            scope: scope(&value),
        },
        dbs,
    )
}

pub fn run(env: &Env, input: StatusInput) -> Result<StatusOutput, ToolError> {
    let aliases: Vec<(String, String)> = match input.sample.as_deref() {
        Some(_) => vec![sample_of(env, input.sample.as_deref())?],
        None => env
            .settings
            .samples
            .iter()
            .map(|(a, f)| (a.clone(), f.clone()))
            .collect(),
    };
    let mut next = Vec::new();
    if aliases.is_empty() {
        next.push("No sample is configured. The person adds one in the server's config file (samples) or with --sample, then restarts the server.".to_owned());
    }
    let mut samples = Vec::new();
    for (alias, folder) in aliases {
        let (run, sf) = run_of(env, &alias, &folder, &mut next);
        let (report, databases) = report_of(env, &alias, &folder, &mut next);
        let child = is_child(env, &folder);
        let ctx = env
            .lists
            .as_ref()
            .map(|l| Ctx::new(l, &opened(env, &alias), child, sf, &[]));
        let closed = ctx.map_or_else(
            || vec!["act".to_owned(), "sensitive".to_owned()],
            |c| c.closed(),
        );
        samples.push(SampleStatus {
            sample: alias,
            run,
            report,
            databases,
            settings: SampleSettings {
                secondary_findings: match sf {
                    Sf::Shown => SecondaryFindings::Shown,
                    Sf::Off => SecondaryFindings::Off,
                    Sf::Unknown => SecondaryFindings::Unknown,
                },
                closed,
            },
        });
    }
    if env.settings.share == Share::Status {
        next.push("Findings are not shared at this server's level (status). Only the person can raise it, in the server's config.".to_owned());
    } else {
        next.push(format!(
            "Call og_findings for the findings of a report. {}",
            super::findings::NOT_COVERED
        ));
    }
    Ok(StatusOutput {
        share: env.settings.share.name().to_owned(),
        samples,
        next_steps: next,
    })
}
