//! One coherent person page, from one run state and one publication.

use crate::auth::hex;
use crate::family::inside;
use crate::ops::{self, Ctx};
use crate::plugins;
use crate::runs::Run;
use crate::state::{Live, Obj, dumps_compact};
use og_runlog::{host::System, state::RunState};
use pycompat::json::Value;
use sha2::{Digest, Sha256};
use std::fs;
use std::path::Path;

pub(crate) struct Snapshot {
    pub body: String,
    pub hash: String,
    pub active: bool,
    pub results: Value,
}

impl Snapshot {
    pub(crate) fn read(live: &Live, run: &Run) -> Result<Self, String> {
        let d = run.folder(&live.root);
        let (st, events) = live.base_state(run);
        let summary = live.summary_with_error(&run.name, &d, &st);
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
        visible_addons(&mut addons, &d, &live.root);
        let mut state = live.state_json(
            &st,
            events.len(),
            addons,
            summary.as_ref().ok().and_then(Option::as_deref),
        );
        if let Value::Object(fields) = &mut state {
            fields.shift_remove("events");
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
        let mut results = plugins::run_results(live, run, summary)?;
        if let Value::Object(results) = &mut results {
            results.shift_remove("generated_utc");
        }
        let body = format!(
            r#"{{"state":{},"results":{}}}"#,
            dumps_compact(&state),
            dumps_compact(&results),
        );
        let hash = hex(&Sha256::digest(body.as_bytes()));
        Ok(Self {
            body,
            hash,
            active: st.run == RunState::Running,
            results,
        })
    }
}

fn visible_addons(addons: &mut Value, d: &Path, root: &Path) {
    let Value::Object(addons) = addons else {
        return;
    };
    for kind in ["charts", "search"] {
        if let Some(Value::Object(addon)) = addons.get_mut(kind) {
            addon.shift_remove("mtime");
            let data = match addon.get("file") {
                Some(Value::Str(file)) => {
                    let p = d.join(file);
                    if inside(&p, d) && inside(&p, root) {
                        fs::read_to_string(p)
                            .ok()
                            .and_then(|text| pycompat::json::loads(&text).ok())
                    } else {
                        None
                    }
                }
                _ => None,
            };
            addon.insert("data".into(), data.unwrap_or(Value::Null));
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

// The page prints whole percentage points and tenths of the displayed size
// unit. Bytes written to the access log must not change those numbers.
fn disk_for_display(disk: &mut Obj) {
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
