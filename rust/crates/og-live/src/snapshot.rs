//! One coherent person page, from one run state and one publication.

use crate::auth::hex;
use crate::family::inside;
use crate::ops::{self, Ctx};
use crate::plugins;
use crate::runs::Run;
use crate::state::{Live, Obj, dumps_compact, obj, s};
use og_runlog::{host::System, state::RunState};
use og_summary::publication::Publication;
use pycompat::json::Value;
use sha2::{Digest, Sha256};
use std::fs;
use std::path::Path;

pub(crate) struct Snapshot {
    pub body: String,
    pub hash: String,
    pub projection_hash: String,
    pub active: bool,
    pub results: Value,
    /// The scope of the summary `results` was built from.
    pub scope: Value,
}

impl Snapshot {
    pub(crate) fn read(live: &Live, run: &Run) -> Result<Self, String> {
        let d = run.folder(&live.root);
        let published = live
            .publication(&d)
            .map_err(|_| "run snapshot not readable")?;
        let publication = published.as_ref();
        let run_id = publication.map(Publication::run_id);
        let (st, events) = live.published_state(run, publication);
        let summary = live.summary_for_snapshot(&run.name, &d, &st, publication);
        let scope = plugins::scope(&summary);
        let producer = if matches!(summary, Ok(Some(_))) {
            run_id.map_or(Value::Null, s)
        } else {
            Value::Null
        };
        // This is the time shown alongside the recorded progress. It does
        // not advance just because another request arrives.
        let at = st
            .steps
            .iter()
            .flat_map(|step| [&step.started_utc, &step.ended_utc])
            .chain([&st.finished_utc])
            .filter_map(|field| field.as_ref()?.parse::<jiff::Timestamp>().ok())
            .map(|time| time.as_second() as f64)
            .chain(st.started)
            .reduce(f64::max);
        let host = System;
        let ctx = Ctx {
            now: at.unwrap_or(0.0),
            steps: &live.steps,
            host: &host,
            tz: &live.tz,
        };
        let mut addons = plugins::state_hooks_with(live, &d, || {
            ops::hook(Some(&d), &st, &events, &live.cfg.ops, &ctx).to_json()
        });
        visible_addons(&mut addons, &run.name, &d, &live.root, publication);
        let mut state = live.state_json(
            run,
            publication,
            &st,
            events.len(),
            addons,
            summary.as_ref().ok().and_then(Option::as_deref),
        );
        if let Value::Object(fields) = &mut state {
            fields.shift_remove("events");
            if crate::state::secondary_findings_enabled(&d) {
                fields.shift_remove("results_stamp");
            } else {
                fields.insert("results_stamp".into(), s("filtered"));
            }
            fields.insert(
                "generated_utc".into(),
                at.and_then(og_nf::time::iso)
                    .map_or(Value::Null, Value::Str),
            );
            if st.run != RunState::Stopped
                && let Some(Value::Object(run)) = fields.get_mut("run")
            {
                run.shift_remove("last_heard_utc");
            }
        }
        let mut results =
            plugins::run_results(live, run, summary, crate::state::get(&state, "steps"))?;
        if let Value::Object(results) = &mut results {
            results.shift_remove("generated_utc");
            if let Some(p) = publication {
                results.insert(
                    "report_available".into(),
                    Value::Bool(
                        p.text("html").is_some()
                            && crate::state::get(&state, "report_pending").is_none(),
                    ),
                );
            }
        }
        let latest = live
            .publication(&d)
            .map_err(|_| "run snapshot not readable")?;
        if latest.as_ref().map(Publication::run_id) != run_id {
            return Err("run changed during snapshot".into());
        }
        let (body, projection_hash) = page(state, &results, producer);
        let hash = hex(&Sha256::digest(body.as_bytes()));
        Ok(Self {
            body,
            hash,
            projection_hash,
            active: st.run == RunState::Running,
            results,
            scope,
        })
    }
}

fn page(state: Value, results: &Value, producer: Value) -> (String, String) {
    // Keep the full telemetry in the page and its ETag. A local VCF scan
    // may outlive many disk updates, but must still match this publication,
    // its gated findings and the rest of the run state.
    let mut stable = state.clone();
    if let Value::Object(fields) = &mut stable
        && let Some(Value::Object(plugins)) = fields.get_mut("plugins")
        && let Some(Value::Object(ops)) = plugins.get_mut("ops")
    {
        ops.shift_remove("disk");
    }
    let mut doc = obj([
        ("state", stable),
        ("results", results.clone()),
        ("summary_run_id", producer),
    ]);
    let hash = hex(&Sha256::digest(dumps_compact(&doc).as_bytes()));
    if let Value::Object(fields) = &mut doc {
        fields.insert("state".into(), state);
        fields.insert("projection_hash".into(), s(&hash));
    }
    (dumps_compact(&doc), hash)
}

pub(crate) fn published_addons(addons: &mut Value, publication: &Publication) {
    let Value::Object(addons) = addons else {
        return;
    };
    for kind in ["charts", "search"] {
        let mut data = publication.value(kind).cloned().unwrap_or(Value::Null);
        canonical_sidecar(&mut data);
        addons.insert(kind.into(), obj([("data", data)]));
    }
}

fn visible_addons(
    addons: &mut Value,
    name: &str,
    d: &Path,
    root: &Path,
    publication: Option<&Publication>,
) {
    if let Some(p) = publication {
        published_addons(addons, p);
    }
    let Value::Object(addons) = addons else {
        return;
    };
    if let Some(p) = publication {
        if crate::state::published_pgx_artifacts_stale(name, d, p) {
            addons.insert("search".into(), Value::Object(Obj::new()));
        } else if let Some(Value::Object(addon)) = addons.get_mut("search")
            && let Some(data) = addon.get("data")
            && !matches!(data, Value::Null)
            && !og_summary::pgx_holds::search_index_allowed(data)
        {
            addon.clear();
        }
    }
    let show_secondary = crate::state::secondary_findings_enabled(d);
    for kind in ["charts", "search"] {
        if publication.is_none()
            && let Some(Value::Object(addon)) = addons.get_mut(kind)
        {
            addon.shift_remove("mtime");
            let data = if let Some(Value::Str(file)) = addon.get("file") {
                let p = d.join(file);
                if inside(&p, d) && inside(&p, root) {
                    fs::read_to_string(p)
                        .ok()
                        .and_then(|text| pycompat::json::loads(&text).ok())
                } else {
                    None
                }
            } else {
                None
            };
            let mut data = data.unwrap_or(Value::Null);
            let blocked_secondary =
                !show_secondary && !og_summary::secondary_findings::annotsv_spans_filtered(&data);
            let blocked_pgx = kind == "search"
                && !matches!(data, Value::Null)
                && !og_summary::pgx_holds::search_index_allowed(&data);
            if blocked_secondary || blocked_pgx {
                addon.clear();
            } else {
                canonical_sidecar(&mut data);
                addon.insert("data".into(), data);
            }
        }
    }
    if let Some(Value::Object(recheck)) = addons.get_mut("recheck") {
        recheck.shift_remove("mtime");
    }
    if let Some(Value::Object(ops)) = addons.get_mut("ops") {
        ops.shift_remove("run");
        if let Some(Value::Array(disks)) = ops.get_mut("disk") {
            for disk in disks {
                if let Value::Object(disk) = disk {
                    disk_for_display(disk);
                }
            }
        }
    }
}

// Chart fields are addressed by name. Search sorts its matches, and
// arrays carry the display order in both files.
pub(crate) fn canonical_sidecar(value: &mut Value) {
    match value {
        Value::Object(fields) => {
            fields.sort_keys();
            fields.values_mut().for_each(canonical_sidecar);
        }
        Value::Array(items) => items.iter_mut().for_each(canonical_sidecar),
        _ => {}
    }
}

// The page prints whole percentage points and tenths of the displayed size
// unit. Bytes written to the access log must not change those numbers.
fn disk_for_display(disk: &mut Obj) {
    // Shared volumes can report changing total capacity. The page never
    // displays it. Keep the raw value in state.json and metrics.
    disk.shift_remove("size_bytes");
    for key in ["used_ratio", "inodes_used_ratio"] {
        if let Some(Value::Float(ratio)) = disk.get_mut(key) {
            *ratio = (*ratio * 100.0).round() / 100.0;
        }
    }
    if let Some(Value::Int(bytes)) = disk.get_mut("free_bytes") {
        let mut unit = 1.0;
        let raw = *bytes as f64;
        while raw >= unit * 1024.0 && unit < 1024_f64.powi(4) {
            unit *= 1024.0;
        }
        if unit > 1.0 {
            *bytes = ((raw / unit * 10.0).round() * unit / 10.0) as i128;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    #[test]
    fn free_bytes_can_change_between_protein_polls() {
        let poll = |free: u64, visible: bool, run: &str| {
            let state = loads(&format!(
                r#"{{"plugins":{{"ops":{{"disk":[{{"free_bytes":{free}}}]}},"family":{{"child":false}}}}}}"#
            ))
            .unwrap();
            page(state, &obj([("visible", Value::Bool(visible))]), s(run))
        };
        let (before, key) = poll(500 << 30, true, "first");
        let (after, next) = poll(499 << 30, true, "first");
        assert_ne!(before, after);
        assert!(before.contains(&format!(r#""projection_hash":"{key}""#)));
        assert!(after.contains(&format!(r#""projection_hash":"{key}""#)));
        assert_eq!(key, next, "a disk update invalidated the next poll");
        assert_ne!(key, poll(499 << 30, false, "first").1);
        assert_ne!(key, poll(499 << 30, true, "second").1);
    }

    #[test]
    fn disk_capacity_changes_do_not_invalidate_a_report_snapshot() {
        let body = |size, warn| {
            let Value::Object(mut disk) = loads(&format!(
                r#"{{"size_bytes":{size},"free_bytes":2048,"used_ratio":0.2,"warn":{warn}}}"#
            ))
            .unwrap() else {
                unreachable!()
            };
            disk_for_display(&mut disk);
            dumps_compact(&Value::Object(disk))
        };
        assert_eq!(body(10000, false), body(10001, false));
        assert_ne!(body(10000, false), body(10000, true));
        assert!(body(10000, false).contains("free_bytes"));
    }
}
