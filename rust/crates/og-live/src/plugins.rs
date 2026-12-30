//! The live site's plugins, compiled into og: each adds a part of
//! `state.json` (`plugins.<name>`), routes, files of a run folder the
//! browser may fetch, or a change to the served report. Their page scripts
//! are `assets/live/plugins/<name>.js`, which call
//! `window.PGP.register({name, onState, onEvent, panel})`.
//!
//! | plugin  | state.json | routes | run files | report |
//! |---------|------------|--------|-----------|--------|
//! | charts  | [`crate::search`] | | `*_charts.json` | |
//! | family  | [`crate::family`] | `/family/<family>/<file>`, `/runs/<family>/family.json` | | |
//! | map     | | [`crate::map`] | | |
//! | ops     | [`crate::ops`] | `/metrics` | | |
//! | recheck | [`crate::recheck`] | | `recheck/state.json` | |
//! | results | | `/runs/<run>/results.json`, `/runs/<run>/finding/<id>/` | | |
//! | search  | [`crate::search`] | | `*_search_index.json` | |
//! | viewer  | | `/runs/<run>/viewer/...` ([`crate::viewer`]) | | its links point here |
//!
//! `og live serve` configures [`ResultsFns`] with the same producer as
//! `og live results`.

use crate::family::{self, inside, realpath};
use crate::ops::{self, Asker, Ctx};
use crate::runs::{self, Run};
use crate::server::{Req, quote};
use crate::state::{Live, get, has_act, now, obj, s};
use crate::static_files as sf;
use crate::viewer::{self, LIVE_CSP, unquote};
use indexmap::IndexMap;
use og_pedigree::gate::Gate;
use og_runlog::host::{Host, System};
use og_runlog::state::State;
use pycompat::json::{Dump, Value, dumps};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

/// The files of a run folder the plugins let the browser fetch, as
/// `fnmatch` patterns.
pub const RUN_GLOBS: [&str; 3] = ["*_charts.json", "recheck/state.json", "*_search_index.json"];

/// `results.json` of run `name` from its summary, given the files the
/// run's report links (`None`: any) and the run's step states now
/// (`state.json` `steps`; `None` when not known).
pub type BuildFn =
    fn(&str, &Value, Option<&BTreeSet<String>>, Option<&Value>) -> Result<Value, String>;

/// Each person's results: what `og live results` gives the site.
#[derive(Clone, Copy)]
pub struct ResultsFns {
    /// `results.json` of run `name` from its summary: the chapters, the
    /// cards and the findings (`[{id, level, ...}]`). The files the run's
    /// report links (`None`: any).
    pub build: BuildFn,
    /// The home page's overview of a summary: `attention`, `levels`, `top`,
    /// `lead`, `lead_closed`, `screened`.
    pub overview: fn(&Value) -> Result<Value, String>,
}

/// The note of `results.json` while the site has no results.
pub const NO_RESULTS_NOTE: &str =
    "The results are not on og live serve yet: the report and the Progress tab still work.";
/// The note of `results.json` while no step has finished.
pub const NO_STEP_NOTE: &str =
    "No step has finished yet: the results appear here as the steps end.";

const TEXT: &str = "text/plain; charset=utf-8";

/// A finding's id: a lower-case letter or digit, then up to 79 of them or
/// `-`.
pub fn valid_finding_id(id: &str) -> bool {
    let b = id.as_bytes();
    let ok = |c: &u8| c.is_ascii_lowercase() || c.is_ascii_digit();
    !b.is_empty() && b.len() <= 80 && ok(&b[0]) && b[1..].iter().all(|c| ok(c) || *c == b'-')
}

// --- state.json ---------------------------------------------------------------------------

/// The plugin keys written to run state, in order of plugin name.
pub const STATE_HOOK_NAMES: [&str; 5] = ["charts", "family", "ops", "recheck", "search"];

/// `plugins` of `state.json`: each plugin's part, in the order of the
/// plugins' names; `ops` makes the ops part.
pub(crate) fn state_hooks_with(live: &Live, d: &Path, ops: impl FnOnce() -> Value) -> Value {
    let show_secondary = crate::state::secondary_findings_enabled(d);
    let sidecar =
        |suffix| crate::search::cached_file_state(d, suffix, &live.sidecars, show_secondary);
    let values: [_; STATE_HOOK_NAMES.len()] = [
        sidecar("_charts.json"),
        family_hook(live, d),
        ops(),
        crate::recheck::state(d),
        sidecar("_search_index.json"),
    ];
    Value::Object(
        STATE_HOOK_NAMES
            .into_iter()
            .map(str::to_owned)
            .zip(values)
            .collect(),
    )
}

/// `plugins.ops`: the run health card, or the line it shows instead.
pub fn ops_hook(live: &Live, d: &Path, st: &State<'_>, events: &[Value]) -> Value {
    let host = System;
    let ctx = Ctx {
        now: now(),
        steps: &live.steps,
        host: &host,
        tz: &live.tz,
    };
    ops::hook(Some(d), st, events, &live.cfg.ops, &ctx).to_json()
}

pub(crate) fn folder_name(d: &Path) -> String {
    d.components()
        .next_back()
        .map(|c| c.as_os_str().to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// `plugins.family`: the family's state on a family's page; on a person's
/// page the families that list it and whether it is a child
/// ([`member_state`]).
pub fn family_hook(live: &Live, d: &Path) -> Value {
    let name = folder_name(d);
    if family::is_family(d) && inside(d, &live.root) {
        return match family::family_state(&name, d) {
            Ok(v) => v,
            Err(e) => {
                eprintln!(
                    "og live serve: the family state of {name} could not be read: {}",
                    e.0
                );
                obj([("error", s("the family's files cannot be read"))])
            }
        };
    }
    member_state(&live.root, &name)
}

/// On the page of sample `sample`: the families that list it, and whether
/// its pages treat it as a child. With no readable family listing it while
/// a family cannot be read, the answer is unknown, never "in no family". A
/// family folder that cannot be listed or entered is not named.
pub fn member_state(root: &Path, sample: &str) -> Value {
    let fams = family::known_families(root);
    let child = fams.child(sample);
    let mine: Vec<Value> = fams
        .open
        .iter()
        .filter(|f| match get(f, "members") {
            Some(Value::Array(ms)) => ms
                .iter()
                .any(|m| matches!(get(m, "sample"), Some(Value::Str(x)) if x == sample)),
            _ => false,
        })
        .map(|f| {
            let n = get(f, "name").cloned().unwrap_or(Value::Null);
            let url = Value::Str(format!(
                "/runs/{}/",
                match &n {
                    Value::Str(x) => x.clone(),
                    _ => String::new(),
                }
            ));
            obj([("name", n), ("url", url)])
        })
        .collect();
    if !mine.is_empty() {
        return obj([
            ("kind", s("member")),
            ("families", Value::Array(mine)),
            ("child", Value::Bool(child)),
        ]);
    }
    if child {
        obj([
            ("kind", s("member")),
            ("families", Value::Array(Vec::new())),
            ("unknown", Value::Bool(true)),
        ])
    } else {
        Value::Null
    }
}

// --- the report ---------------------------------------------------------------------------

/// The served report: its viewer links and note pointed at this site's
/// genome viewer of the run, when the viewer is set up.
pub fn report_filter(live: &Live, run: &str, html: String) -> String {
    if viewer_ready(live).is_some() {
        return html;
    }
    point_at_site(run, &html)
}

/// `html` with its viewer links and note pointed at this site's viewer of
/// `run`, and without the line on where the local links fail.
fn point_at_site(run: &str, html: &str) -> String {
    let here = format!("/runs/{}/viewer/", quote(run));
    html.replace(
        &format!("href=\"{}#", og_render::html::VIEWER_URL),
        &format!("href=\"{here}#"),
    )
    .replace(&format!("\n{}", og_render::html::VIEWER_OFFLINE), "")
    .replace(og_render::html::VIEWER_OFFLINE, "")
    .replace(og_render::notes::VIEWER_NOTE, LIVE_NOTE)
}

/// The note the served report carries for the site's viewer.
pub const LIVE_NOTE: &str = "    <p class=\"viewer\">The Viewer column opens the reads at each row in this site's genome viewer \
     (docs/live-site.md).</p>";

// --- the routes ---------------------------------------------------------------------------

/// `/runs/<name>/<tail>` with a name that a run or a family can have: the name.
fn run_route<'p>(path: &'p str, tail: &str) -> Option<&'p str> {
    let rest = path.strip_prefix("/runs/")?;
    let name = rest.strip_suffix(tail)?;
    family::family_name(name).then_some(name)
}

/// Answers `path` when a plugin has a route for it: `Ok(true)` once
/// answered, `Ok(false)` for a path no plugin takes (or a method its route
/// does not).
pub fn route(req: &mut Req<'_>, path: &str) -> io::Result<bool> {
    let get_ = req.method == "GET";
    // family
    if let Some(rest) = path.strip_prefix("/family/")
        && let Some((name, f)) = rest.split_once('/')
        && family::family_name(name)
        && runs::valid_run(f)
    {
        if !get_ {
            return Ok(false);
        }
        family_file(req, name, f)?;
        return Ok(true);
    }
    if let Some(name) = run_route(path, "/family.json") {
        if !get_ {
            return Ok(false);
        }
        family_json(req, name)?;
        return Ok(true);
    }
    // map
    if let Some(name) = run_route(path, "/map.json") {
        if !get_ {
            return Ok(false);
        }
        crate::map::build(req, name)?;
        return Ok(true);
    }
    if let Some(which) = path
        .strip_prefix("/map/genes/")
        .and_then(|w| w.strip_suffix(".json"))
        .filter(|w| crate::map::valid_genes(w))
    {
        if !get_ {
            return Ok(false);
        }
        crate::map::genes(req, which)?;
        return Ok(true);
    }
    // ops
    if path == "/metrics" {
        if !get_ {
            return Ok(false);
        }
        metrics(req)?;
        return Ok(true);
    }
    // results
    if let Some(name) = run_route(path, "/results.json") {
        if !get_ {
            return Ok(false);
        }
        results(req, name)?;
        return Ok(true);
    }
    if let Some(rest) = path.strip_prefix("/runs/")
        && let Some((name, tail)) = rest.split_once("/finding/")
        && runs::valid_run(name)
        && let Some(id) = tail.strip_suffix('/')
        && !id.is_empty()
        && id.chars().count() <= 200
        && !id.contains('/')
    {
        if !get_ {
            return Ok(false);
        }
        finding(req, name, id)?;
        return Ok(true);
    }
    // viewer
    if let Some(rest) = path.strip_prefix("/runs/") {
        if let Some(run) = rest
            .strip_suffix("/viewer")
            .filter(|r| !r.is_empty() && !r.contains('/'))
        {
            if !get_ {
                return Ok(false);
            }
            viewer_slash(req, run)?;
            return Ok(true);
        }
        if let Some((run, tail)) = rest.split_once('/')
            && !run.is_empty()
            && let Some(file) = tail.strip_prefix("viewer/")
        {
            if !get_ {
                return Ok(false);
            }
            viewer_route(req, run, file)?;
            return Ok(true);
        }
    }
    Ok(false)
}

// --- family -------------------------------------------------------------------------------

/// The family folder of `name`, when it is one inside the root.
fn family_dir(req: &Req<'_>, name: &str) -> Option<PathBuf> {
    req.run_dir(name)
        .filter(|d| family::is_family(d) && inside(d, &req.live.root))
}

/// `GET /family/<family>/<file>`: the pedigree drawn now, or one of the
/// family's files listed in `state.json`; any other name is 404.
fn family_file(req: &mut Req<'_>, name: &str, f: &str) -> io::Result<()> {
    let Some(d) = family_dir(req, name) else {
        req.log("family", name, f, 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    if f == "pedigree.svg" {
        let svg = family::members_of(&d).and_then(|p| og_pedigree::layout::draw(&p, name));
        return match svg {
            Ok(svg) => {
                req.log("family", name, f, 200);
                req.send_body(200, "image/svg+xml", svg)
            }
            Err(_) => {
                req.log("family", name, f, 404);
                req.send_body(404, TEXT, "not found\n")
            }
        };
    }
    let body = match &req.gate {
        Some(gate) => family::served_file(&d, f, gate),
        None => None,
    };
    let Some(body) = body else {
        req.log("family", name, f, 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    let ctype = match sf::ext(f) {
        ".svg" => "image/svg+xml",
        _ => TEXT,
    };
    req.log("family", name, f, 200);
    req.send_body(200, ctype, body)
}

/// `GET /runs/<family>/family.json`: the family page's data, with what
/// only the site knows: each member run's progress, attention count and
/// whether its pages treat it as a child.
fn family_json(req: &mut Req<'_>, name: &str) -> io::Result<()> {
    let Some(d) = family_dir(req, name) else {
        req.log("family", name, "family.json", 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    match family_page(req.live, name, &d) {
        Ok(v) => {
            req.log("family", name, "family.json", 200);
            req.send_json(&v)
        }
        Err(kind) => {
            eprintln!("og live serve: family.json of {name} not built: {kind}");
            req.log("family", name, "family.json", 500);
            req.send_body(500, TEXT, "family not readable\n")
        }
    }
}

pub(crate) fn family_page(live: &Live, name: &str, d: &Path) -> Result<Value, String> {
    family_page_with(live, name, d, &mut family::members_of)
}

/// [`family_page`] with the family's people as `read` gives them.
fn family_page_with(
    live: &Live,
    name: &str,
    d: &Path,
    read: &mut family::Reader<'_>,
) -> Result<Value, String> {
    let page = family::page_of(name, d, &Gate::around(d), read).map_err(|e| e.0)?;
    with_runs(live, name, d, page, &live.listed())
}

/// The family's page with the runs of the members that this page shows.
fn with_runs(
    live: &Live,
    name: &str,
    d: &Path,
    page: Value,
    (listed, families): &(BTreeMap<String, Run>, family::Families),
) -> Result<Value, String> {
    let members = family::page_members(&page);
    // The families say below who is a child: they have to know the same people.
    if !members.is_empty() && families.members(name) != Some(&members[..]) {
        return Err("the pedigree changed meanwhile".to_owned());
    }
    let (mut runs_o, mut candidates, mut summaries) =
        (IndexMap::new(), IndexMap::new(), IndexMap::new());
    for p in &members {
        let Some(Value::Str(sample)) = get(p, "sample") else {
            continue;
        };
        // Their results may have to stay closed, and nothing here can say so.
        let closed = || Err(format!("the folder of {sample} cannot be read"));
        if families.hides(sample) {
            return closed();
        }
        let Some(r) = listed.get(sample) else {
            // The same for a run that was not listed and is there now.
            match runs::is_run(&live.root, sample) {
                Ok(false) => continue,
                _ => return closed(),
            }
        };
        let rd = r.folder(&live.root);
        let rd_s = Value::Str(rd.to_string_lossy().into_owned());
        summaries.insert(sample.clone(), rd_s.clone());
        if r.is_family() {
            continue;
        }
        candidates.insert(sample.clone(), rd_s);
        let (bst, _) = live.base_state(r);
        let planned: Vec<_> = bst
            .steps
            .iter()
            .filter(|x| x.state.as_str() != "not planned")
            .collect();
        let done = planned
            .iter()
            .filter(|x| x.state.as_str() == "done")
            .count();
        let (mut n, mtime) = live.attention(&rd);
        if live.gated(sample, &rd, &bst, Some(families)) {
            n = None;
        }
        runs_o.insert(
            sample.clone(),
            obj([
                ("url", Value::Str(format!("/runs/{sample}/"))),
                ("state", s(bst.run.as_str())),
                ("planned", Value::Int(planned.len() as i128)),
                ("done", Value::Int(done as i128)),
                ("attention", n.unwrap_or(Value::Null)),
                ("results", Value::Bool(mtime.is_some())),
                ("child", Value::Bool(live.child(sample, Some(families)))),
            ]),
        );
    }
    let input = obj([
        ("runs", Value::Object(runs_o)),
        ("candidates", Value::Object(candidates)),
        ("summaries", Value::Object(summaries)),
    ]);
    Ok(family::site_page(page, d, &live.root, &input))
}

// --- ops ----------------------------------------------------------------------------------

/// `GET /metrics`: every run's health in Prometheus' text format. Without a
/// password the site is loopback only and `/metrics` is open, like every
/// page; with one it needs a login or `--metrics-token-file`'s bearer token.
fn metrics(req: &mut Req<'_>) -> io::Result<()> {
    let who = Asker {
        login_required: req.live.cfg.auth.hash.is_some(),
        logged_in: req.sid.is_some(),
        authorization: req.header("authorization"),
    };
    let token = req.live.cfg.metrics_token_file.clone();
    match ops::metrics_allowed(&who, || ops::read_token(token.as_deref())) {
        Err(e) => {
            eprintln!(
                "og live serve: --metrics-token-file cannot be read: {}",
                e.kind()
            );
            req.log("metrics", "-", "-", 503);
            return req.send_body(503, TEXT, "the metrics token file cannot be read\n");
        }
        Ok(false) => {
            req.log("metrics", "-", "-", 401);
            return req.send_body(401, TEXT, "login or bearer token required\n");
        }
        Ok(true) => {}
    }
    let live = req.live;
    let mut cards = Vec::new();
    let mut errors = 0;
    for (name, r) in live.runs() {
        let (st, events) = live.base_state(&r);
        match ops::hook(
            Some(&r.folder(&live.root)),
            &st,
            &events,
            &live.cfg.ops,
            &Ctx {
                now: now(),
                steps: &live.steps,
                host: &System,
                tz: &live.tz,
            },
        ) {
            ops::OpsState::Ok(o) => cards.push((name, o)),
            ops::OpsState::Error(e) => {
                errors += 1;
                eprintln!("og live serve: {name}: run health not read: {e}");
            }
        }
    }
    let refs: Vec<(&str, &ops::RunOps)> = cards
        .iter()
        .map(|(n, o)| (n.as_str(), o.as_ref()))
        .collect();
    let text = ops::metrics_text(
        &refs,
        ops::disk_warn_ratio(&live.cfg.ops),
        System.physical_memory(),
        errors,
    );
    req.log("metrics", "-", "-", 200);
    req.send_body(200, ops::CONTENT_TYPE, text)
}

// --- results ------------------------------------------------------------------------------

/// What `GET /runs/<run>/results.json` sends, built the same way for the
/// map: the run summary results, a saved cutoff error, or a note while no step is done.
/// With it, the scope of the summary it was built from (`scope`).
pub fn results_body(live: &Live, run: &Run, fns: &ResultsFns) -> Result<(Value, Value), String> {
    let d = run.folder(&live.root);
    let (st, events) = live.base_state(run);
    let v = live.base_json(&st, events.len());
    let summary = live.summary_with_error(&run.name, &d, &st);
    let scope = scope(&summary);
    Ok((results_from(run, fns, summary, get(&v, "steps"))?, scope))
}

/// The `scope` of a summary (the chromosomes and intervals its run was
/// limited to), null when it has none.
pub(crate) fn scope(summary: &crate::state::SummaryRead) -> Value {
    match summary {
        Ok(Some(sm)) => get(sm, "scope").cloned().unwrap_or(Value::Null),
        _ => Value::Null,
    }
}

/// The stdin of `og map build`: the results and the scope of the one summary
/// both were read from, so the map never pairs them with another run's.
pub(crate) fn map_input(results: Value, scope: Value) -> Value {
    obj([("results", results), ("scope", scope)])
}

fn results_from(
    run: &Run,
    fns: &ResultsFns,
    summary: crate::state::SummaryRead,
    steps: Option<&Value>,
) -> Result<Value, String> {
    match summary {
        Ok(Some(sm)) => {
            let files = if run.dir.is_some() {
                runs::run_files(&run.name, run.dir.as_deref())
            } else {
                BTreeSet::new()
            };
            (fns.build)(&run.name, &sm, Some(&files), steps)
        }
        Ok(None) => Ok(note(&run.name, NO_STEP_NOTE)),
        Err(crate::state::SummaryError::Unpublished) => {
            let mut result = note(&run.name, "No results yet for this run.");
            if let Value::Object(fields) = &mut result {
                fields.insert("awaiting_publication".into(), Value::Bool(true));
            }
            Ok(result)
        }
        Err(crate::state::SummaryError::Cutoff) => Ok(note(
            &run.name,
            &format!(
                "The saved summary could not be read. {}.",
                og_summary::callability::CUTOFF_ERROR
            ),
        )),
    }
}

fn note(name: &str, text: &str) -> Value {
    obj([
        ("schema_version", Value::Int(1)),
        ("sample", s(name)),
        ("chapters", Value::Array(Vec::new())),
        ("note", s(text)),
    ])
}

pub(crate) fn run_results(
    live: &Live,
    run: &Run,
    summary: crate::state::SummaryRead,
    steps: Option<&Value>,
) -> Result<Value, String> {
    let Some(fns) = live.cfg.results.as_ref() else {
        return Ok(note(&run.name, NO_RESULTS_NOTE));
    };
    let gated_overview = match summary.as_ref() {
        Ok(Some(sm)) if live.child(&run.name, None) => (fns.overview)(sm).ok(),
        _ => None,
    };
    let mut out = results_from(run, fns, summary, steps)?;
    if has_act(gated_overview.as_ref())
        && let Value::Object(o) = &mut out
    {
        let attention = gated_overview.as_ref().and_then(|v| get(v, "attention"));
        o.insert(
            "saved_attention".into(),
            attention.cloned().unwrap_or(Value::Null),
        );
    }
    Ok(out)
}

/// `GET /runs/<run>/results.json`: the person's results page data. A reader
/// error gives no cards and a note, never a 500.
fn results(req: &mut Req<'_>, name: &str) -> io::Result<()> {
    let live = req.live;
    let Some(run) = live.run(name).filter(|r| !r.is_family()) else {
        req.log("results", name, "-", 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    let d = run.folder(&live.root);
    let (st, events) = live.base_state(&run);
    let v = live.base_json(&st, events.len());
    let summary = live.summary_with_error(name, &d, &st);
    let out = run_results(live, &run, summary, get(&v, "steps")).unwrap_or_else(|e| {
        eprintln!("og live serve: results of {} not built: {e}", run.name);
        note(
            &run.name,
            "The results could not be read; the report and the Progress tab still work.",
        )
    });
    req.log("results", &run.name, "-", 200);
    req.send_json(&out)
}

/// `GET /runs/<run>/finding/<id>/`: one finding's page, 404 unless `id` is
/// a finding of the run's results now, or one of its `aliases`; for a child with a result to act on,
/// the page for any well-formed id (a 404 would tell a guessed id apart
/// from a result the child has).
fn finding(req: &mut Req<'_>, name: &str, id: &str) -> io::Result<()> {
    let live = req.live;
    let run = live.run(name).filter(|r| !r.is_family());
    let mut ok = false;
    if let (Some(run), Some(fns)) = (&run, live.cfg.results)
        && valid_finding_id(id)
    {
        let d = run.folder(&live.root);
        let (st, events) = live.base_state(run);
        let v = live.base_json(&st, events.len());
        let found = match live.summary(&run.name, &d, &st) {
            Some(sm) => (fns.build)(&run.name, &sm, None, get(&v, "steps")).map(|b| {
                match get(&b, "findings") {
                    Some(Value::Array(f)) => f.clone(),
                    _ => Vec::new(),
                }
            }),
            None => Ok(Vec::new()),
        };
        match found {
            Ok(found) => {
                let is = |f: &Value, k: &str, want: &str| matches!(get(f, k), Some(Value::Str(x)) if x == want);
                // An id one of its sources gave the finding before (`aliases`)
                // opens the same page, so a link holds while the run goes on.
                let alias = |f: &Value| matches!(get(f, "aliases"), Some(Value::Array(a)) if a.iter().any(|x| matches!(x, Value::Str(x) if x == id)));
                ok = found.iter().any(|f| is(f, "id", id) || alias(f))
                    || (found.iter().any(|f| is(f, "level", "act")) && live.child(&run.name, None));
            }
            Err(e) => eprintln!("og live serve: finding of {} not checked: {e}", run.name),
        }
    }
    let Some(run) = run.filter(|_| ok) else {
        req.log("finding", name, "-", 404);
        return req.send_body(404, TEXT, "not found\n");
    };
    match sf::finding_page(&live.cfg.assets, &run.name, id) {
        Ok(page) => {
            req.log("finding", &run.name, "-", 200);
            req.send_body(200, "text/html; charset=utf-8", page)
        }
        Err(_) => req.deny(500, None),
    }
}

// --- viewer -------------------------------------------------------------------------------

const LOCAL_TEXT: &str = "served from this computer only.";
const LIVE_TEXT: &str = "served by the run site, behind its login.";

/// Why the viewer cannot run, or `None` when it can.
pub fn viewer_ready(live: &Live) -> Option<&'static str> {
    let (Some(fasta), Some(igv)) = (&live.cfg.viewer_fasta, &live.cfg.viewer_igv_js) else {
        return Some(
            "the genome viewer is not set up: start the site with --viewer-fasta and --viewer-igv-js \
             (scripts/owngenome-live.sh passes both)",
        );
    };
    let mut fai = fasta.clone().into_os_string();
    fai.push(".fai");
    if !fasta.is_file() || !Path::new(&fai).is_file() {
        return Some("the genome viewer's reference or its .fai is missing");
    }
    if !igv.is_file() {
        return Some("igv.min.js is missing");
    }
    None
}

/// The viewer's headers: same-origin resources, its own policy, framing by
/// this site only.
fn viewer_head(
    req: &mut Req<'_>,
    code: u16,
    ctype: &str,
    len: u64,
    extra: &[(&str, String)],
) -> io::Result<()> {
    let mut all = vec![("Cross-Origin-Resource-Policy", "same-origin".to_owned())];
    all.extend(extra.iter().cloned());
    req.head(
        code,
        ctype,
        Some(len),
        &all,
        LIVE_CSP,
        crate::csp::SAME_ORIGIN,
    )
}

fn viewer_send(req: &mut Req<'_>, code: u16, ctype: &str, body: &[u8]) -> io::Result<()> {
    viewer_head(req, code, ctype, body.len() as u64, &[])?;
    req.body(body)
}

/// A file opened to be served, with its metadata.
type Opened = io::Result<(File, fs::Metadata)>;

/// The file `opened`, or the one byte range the request asks for (206, or
/// 416 past the end), under the viewer's headers; 404 when it was refused or
/// is not there. It takes no path: what was checked is what is sent.
fn viewer_file(req: &mut Req<'_>, ctype: &str, opened: Opened) -> io::Result<()> {
    match opened {
        Ok((mut f, m)) => viewer_part(req, ctype, &mut f, m.len()),
        Err(_) => req.deny(404, None),
    }
}

/// The plain file `p` of a run's viewer, one of the `files` of
/// [`run_config`], opened. The reference and its `.fai` come from any
/// folder; any other file must lie in the run folder `d` and the root, and
/// that is checked again as it is opened, because its path can have become
/// a link out of them since.
fn open_data(live: &Live, d: &Path, files: &[Option<viewer::Served>], p: &Path) -> Opened {
    let reference = files.iter().take(2).flatten().any(|f| f.path() == p);
    match reference {
        true => og_io::confined::open_regular(p),
        false => og_io::confined::open_within(p, &[&live.root, d]),
    }
}

/// [`viewer_file`] of the `size` bytes `f` reads.
fn viewer_part(
    req: &mut Req<'_>,
    ctype: &str,
    f: &mut (impl Read + Seek),
    size: u64,
) -> io::Result<()> {
    let rng = viewer::parse_range(req.header("range"), size);
    if rng == viewer::Range::Bad {
        return viewer_head(
            req,
            416,
            TEXT,
            0,
            &[("Content-Range", format!("bytes */{size}"))],
        );
    }
    let (start, end) = match rng {
        viewer::Range::Part(a, b) => (a, b),
        _ => (0, size.saturating_sub(1)),
    };
    let length = if size == 0 { 0 } else { end - start + 1 };
    let mut extra = vec![("Accept-Ranges", "bytes".to_owned())];
    if rng != viewer::Range::Whole {
        extra.push(("Content-Range", format!("bytes {start}-{end}/{size}")));
    }
    let code = if rng == viewer::Range::Whole {
        200
    } else {
        206
    };
    viewer_head(req, code, ctype, length, &extra)?;
    if req.head_only || length == 0 {
        return Ok(());
    }
    f.seek(SeekFrom::Start(start))?;
    let mut left = length;
    let mut buf = vec![0u8; (1usize << 20).min(length as usize)];
    while left > 0 {
        let want = buf.len().min(left as usize);
        let n = f.read(&mut buf[..want])?;
        if n == 0 {
            break;
        }
        req.out().write_all(&buf[..n])?;
        left -= n as u64;
    }
    req.out().flush()
}

/// Whether a path resolves inside both the run folder `d` and the root.
fn in_run(live: &Live, d: &Path) -> impl Fn(&Path) -> bool {
    let top = realpath(d);
    let root = live.root.clone();
    move |p: &Path| {
        let real = realpath(p);
        [&top, &root].iter().all(|t| {
            let mut pre = t.to_string_lossy().trim_end_matches('/').to_owned();
            pre.push('/');
            real.to_string_lossy().starts_with(&pre)
        })
    }
}

/// Starts building the index of each run's reads, in the background, so
/// the viewer has it ready when a page asks ([`viewer::reads`]): at
/// server start, when the viewer is set up.
pub fn prepare_reads(live: &Live) {
    if viewer_ready(live).is_some() {
        return;
    }
    for (name, run) in live.runs() {
        let Some(d) = run.dir else { continue };
        let ok = in_run(live, &d);
        if let Some(reads) = viewer::sample_files(&d, &name).reads.filter(|p| ok(p)) {
            let at = std::path::absolute(&reads).unwrap_or(reads);
            viewer::reads::prepare_within(&at, &[&live.root, &d]);
        }
    }
}

/// `(config, files)` of one run's viewer: the run folder's reads, VCF and SV
/// VCF that lie inside the run and the root, each with the index the
/// viewer builds for it ([`viewer::reads`], [`viewer::vcf_index`]). Files
/// 0 and 1 are the reference and its `.fai`, from any folder. Without
/// `index_vcfs` no VCF is read: the slots are the same, and only the
/// config's VCF tracks are not real ([`viewer::build_config_with`]).
fn run_config(
    live: &Live,
    run: &str,
    d: &Path,
    index_vcfs: bool,
) -> Result<(Value, Vec<Option<viewer::Served>>), String> {
    let ok = in_run(live, d);
    let sfiles = viewer::sample_files(d, run);
    let keep = |p: Option<PathBuf>| p.filter(|p| ok(p));
    // A VCF's index or marker that resolves out of the root drops the VCF.
    // The viewer never reads them; the refusal is kept as the stricter rule.
    let keep_vcf = |p: Option<PathBuf>| {
        keep(p).filter(|p| {
            og_io::owned_index::sidecars(p)
                .iter()
                .all(|side| fs::symlink_metadata(side).is_err() || ok(side))
        })
    };
    let fasta = live.cfg.viewer_fasta.clone().unwrap_or_default();
    let cfg = viewer::build_config_within(
        run,
        &fasta,
        keep(sfiles.reads).as_deref(),
        keep_vcf(sfiles.vcf).as_deref(),
        keep_vcf(sfiles.sv_vcf).as_deref(),
        None,
        index_vcfs,
        &[&live.root, d],
    )?;
    let mut files: Vec<Option<viewer::Served>> = cfg
        .files
        .iter()
        .enumerate()
        .map(|(n, f)| (n < 2 || ok(f.path())).then(|| f.clone()))
        .collect();
    let mut json = cfg.json;
    let nums = |t: &Value| -> Vec<usize> {
        ["url", "indexURL"]
            .iter()
            .filter_map(|k| match get(t, k) {
                Some(Value::Str(u)) => u.split('/').nth(1).and_then(|n| n.parse().ok()),
                _ => None,
            })
            .collect()
    };
    if let Value::Object(o) = &mut json
        && let Some(Value::Array(tracks)) = o.get_mut("tracks")
    {
        for t in tracks.iter() {
            let ns = nums(t);
            if !ns
                .iter()
                .all(|&n| files.get(n).is_some_and(Option::is_some))
            {
                for n in ns {
                    if let Some(f) = files.get_mut(n) {
                        *f = None;
                    }
                }
            }
        }
        tracks.retain(|t| {
            nums(t)
                .iter()
                .all(|&n| files.get(n).is_some_and(Option::is_some))
        });
    }
    Ok((json, files))
}

/// `GET /runs/<run>/viewer`: to the page.
fn viewer_slash(req: &mut Req<'_>, raw: &str) -> io::Result<()> {
    let run = unquote(raw);
    if req.run_dir(&run).is_none() {
        return req.deny(404, None);
    }
    let to = format!("/runs/{}/viewer/", quote(&run));
    req.redirect(301, &to)
}

/// Opens a non-`File` viewer slot confined to the live root and run folder.
fn open_viewer_slot(
    live: &Live,
    d: &Path,
    f: &viewer::Served,
    generation: Option<&str>,
    range: Option<&str>,
) -> Result<viewer::Body, (u16, &'static str)> {
    viewer::open_slot_within(f, generation, range, &[&live.root, d])
}

/// `GET /runs/<run>/viewer/<file>`: the page, its script, igv.js, the
/// config and the config's files by byte range.
fn viewer_route(req: &mut Req<'_>, raw: &str, rest: &str) -> io::Result<()> {
    let run = unquote(raw);
    let live = req.live;
    let page = rest.is_empty() || rest == "index.html";
    let Some(d) = req.run_dir(&run) else {
        req.log("viewer", "-", "-", 404);
        return req.deny(404, None);
    };
    if let Some(why) = viewer_ready(live) {
        req.log("viewer", &run, "-", 404);
        return viewer_send(req, 404, TEXT, why.as_bytes());
    }
    let dir = live.cfg.repo_assets.join("viewer");
    if page {
        let Ok(html) = fs::read_to_string(dir.join("index.html")) else {
            return req.deny(404, None);
        };
        req.log("viewer", &run, "-", 200);
        return viewer_send(
            req,
            200,
            "text/html; charset=utf-8",
            html.replace(LOCAL_TEXT, LIVE_TEXT).as_bytes(),
        );
    }
    if rest == "viewer.js" {
        let Ok(js) = fs::read(dir.join("viewer.js")) else {
            return req.deny(404, None);
        };
        return viewer_send(req, 200, "text/javascript; charset=utf-8", &js);
    }
    if rest == "igv.min.js" {
        let igv = live.cfg.viewer_igv_js.clone().unwrap_or_default();
        let opened = og_io::confined::open_regular(&igv);
        return viewer_file(req, "text/javascript; charset=utf-8", opened);
    }
    // A data request needs only the slots: the VCF and index slots build
    // what they serve themselves (open_slot), so a BAM or reference range
    // reads no VCF.
    let (cfg, files) = match run_config(live, &run, &d, rest == "config.json") {
        Ok(x) => x,
        Err(e) => {
            req.log("viewer", &run, "-", 409);
            return req.deny(
                409,
                Some(&format!("the genome viewer cannot open this run: {e}")),
            );
        }
    };
    if rest == "config.json" {
        let text = dumps(
            &cfg,
            &Dump {
                indent: Some(1),
                ..Dump::default()
            },
        )
        .unwrap_or_default();
        return viewer_send(req, 200, "application/json", text.as_bytes());
    }
    if let Some(dm) = rest.strip_prefix("data/")
        && let Some((f, generation)) = viewer::slot(&files, dm)
    {
        let data = "application/octet-stream";
        if let viewer::Served::File(p) = f {
            return viewer_file(req, data, open_data(live, &d, &files, p));
        }
        return match open_viewer_slot(live, &d, f, generation.as_deref(), req.header("range")) {
            Ok(mut b) => viewer_part(req, data, &mut b.reader, b.size),
            Err((code, why)) => viewer_send(req, code, TEXT, format!("{why}\n").as_bytes()),
        };
    }
    req.deny(404, None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finding_ids() {
        assert!(valid_finding_id("clinvar-brca1-1") && valid_finding_id("0"));
        assert!(!valid_finding_id("") && !valid_finding_id("-a") && !valid_finding_id("A"));
        assert!(!valid_finding_id(&"a".repeat(81)) && valid_finding_id(&"a".repeat(80)));
    }

    /// The family's page is of one reading of its people: the same ones whose
    /// folders and runs are checked. `reads` are the answers of one request.
    #[test]
    fn a_family_page_is_of_the_people_that_were_checked() {
        let base = std::env::temp_dir().join(format!("og-live-people-{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);
        let (root, d) = (base.join("gd"), base.join("gd/family_a"));
        fs::create_dir_all(&d).unwrap();
        let from = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/fixtures/families_live/family_a"
        );
        for f in fs::read_dir(from).unwrap() {
            let f = f.unwrap();
            fs::copy(f.path(), d.join(f.file_name())).unwrap();
        }
        fs::create_dir_all(root.join("child_a/nextflow")).unwrap();
        let access = crate::server::AccessLog::new(&base.join("a.log"), 0.0).unwrap();
        let live = Live::new(crate::server::Config::new(&root), Vec::new(), access);
        let people = family::members_of(&d).unwrap();
        let mut fewer = people.clone();
        fewer.shift_remove("child_a").unwrap();
        let (all, fewer, shut) = (Ok(people), Ok(fewer), Err("closed".to_owned()));
        // The last answer is that of every later reading.
        let ask = |reads: &[&Result<og_pedigree::layout::People, String>]| {
            let mut n = 0;
            family_page_with(&live, "family_a", &d, &mut |_| {
                n += 1;
                reads[(n - 1).min(reads.len() - 1)].clone()
            })
        };
        let rows = |page: &Value| match get(page, "relationships") {
            Some(Value::Array(rows)) => rows.len(),
            other => panic!("{other:?}"),
        };
        let page = ask(&[&all]).unwrap();
        let entry = get(&page, "runs").and_then(|r| get(r, "child_a")).unwrap();
        assert_eq!(get(entry, "child"), Some(&Value::Bool(true)), "control");
        assert_eq!(rows(&page), 15, "control");
        // Readable only after the first reading: the page has nobody, and so no result.
        let page = ask(&[&shut, &all]).unwrap();
        assert_eq!(rows(&page), 0);
        assert!(get(get(&page, "state").unwrap(), "error").is_some());
        assert!(!dumps(&page, &Dump::default()).unwrap().contains("child_a"));
        // Somebody new, gone or not readable at the end, and people that no other reader sees.
        for (reads, what) in [
            (vec![&fewer, &all], "new"),
            (vec![&all, &fewer], "gone"),
            (vec![&all, &shut], "closed"),
            (vec![&fewer], "others"),
        ] {
            assert!(ask(&reads).is_err(), "{what}");
        }
        // A run that is there and was not listed.
        let with = |listed| {
            let page = family::family_page("family_a", &d).unwrap();
            with_runs(&live, "family_a", &d, page, &listed)
        };
        let (mut runs, families) = live.listed();
        assert!(with((runs.clone(), known(&live))).is_ok(), "control");
        runs.remove("child_a").unwrap();
        assert!(with((runs, families)).is_err());
        // One that comes after the walk is not listed from another one.
        let (_, families) = live.listed();
        fs::create_dir_all(root.join("late/nextflow")).unwrap();
        let names =
            |f: &family::Families| runs::list(&root, &[], f).into_keys().collect::<Vec<_>>();
        assert_eq!(names(&families), ["child_a", "family_a"]);
        assert_eq!(names(&known(&live)), ["child_a", "family_a", "late"]);
        fs::remove_dir_all(&base).unwrap();
    }

    fn known(live: &Live) -> family::Families {
        family::known_families(&live.root)
    }

    /// A VCF whose index or marker resolves out of the root gets no track,
    /// and neither it nor the sidecar is a slot. A data request reads no
    /// VCF.
    #[test]
    fn a_vcf_with_a_sidecar_out_of_the_root_gets_no_track() {
        use std::io::Write;
        let base = std::env::temp_dir().join(format!("og-live-sidecar-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        let (root, out) = (base.join("gd"), base.join("out"));
        let d = root.join("S");
        std::fs::create_dir_all(d.join("vcf")).unwrap();
        std::fs::create_dir_all(&out).unwrap();
        let fasta = root.join("ref.fa");
        std::fs::write(&fasta, ">chr1\nACGT\n").unwrap();
        std::fs::write(root.join("ref.fa.fai"), "chr1\t4\t6\t4\t5\n").unwrap();
        let vcf = d.join("vcf/S.vcf.gz");
        let write = |at: &Path, records: &[u8]| {
            let mut w = og_io::bgzf::Writer::new(
                std::fs::File::create(at).unwrap(),
                std::num::NonZero::<usize>::MIN,
            )
            .unwrap();
            w.write_all(
                b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
            )
            .unwrap();
            w.write_all(records).unwrap();
            w.finish().unwrap();
        };
        write(&vcf, b"chr1\t2\t.\tC\tT\t60\tPASS\t.\tGT\t0/1\n");
        og_io::owned_index::own(&vcf).unwrap();
        let mut cfg = crate::server::Config::new(&root);
        cfg.viewer_fasta = Some(fasta);
        let access = crate::server::AccessLog::new(&base.join("a.log"), 0.0).unwrap();
        let live = Live::new(cfg, Vec::new(), access);
        let tracks = || {
            let (json, files) = run_config(&live, "S", &d, true).unwrap();
            let t = match get(&json, "tracks") {
                Some(Value::Array(t)) => t.clone(),
                other => panic!("tracks: {other:?}"),
            };
            (t, files)
        };
        let (t, _) = tracks();
        assert_eq!(t.len(), 1);
        assert!(get(&t[0], "indexURL").is_some(), "{t:?}");
        for side in og_io::owned_index::sidecars(&vcf) {
            let away = out.join(side.file_name().unwrap());
            std::fs::rename(&side, &away).unwrap();
            std::os::unix::fs::symlink(&away, &side).unwrap();
            let (t, files) = tracks();
            assert_eq!(t, Vec::<Value>::new(), "{} out of the root", side.display());
            assert!(
                files.iter().flatten().all(|f| f.path() != vcf.as_path()
                    && !f.path().starts_with(&out)
                    && f.path() != side),
                "{} out of the root: the VCF and the sidecar are never a slot",
                side.display()
            );
            std::fs::remove_file(&side).unwrap();
            std::fs::rename(&away, &side).unwrap();
        }
        // A VCF no index can be built for (unsorted) is read on every
        // config, never for a data request; the slots are the same.
        let bad = d.join("vcf/S.vcf.gz");
        write(
            &bad,
            b"chr1\t3\t.\tG\tA\t60\tPASS\t.\tGT\t0/1\nchr1\t2\t.\tC\tT\t60\tPASS\t.\tGT\t0/1\n",
        );
        let at = std::path::absolute(&bad).unwrap();
        let before = viewer::index_builds(&at);
        let (_, full) = run_config(&live, "S", &d, true).unwrap();
        let built = viewer::index_builds(&at);
        assert!(built > before, "the config reads the VCF");
        for _ in 0..3 {
            let (_, data) = run_config(&live, "S", &d, false).unwrap();
            assert_eq!(data, full, "a data request has the same slots");
        }
        assert_eq!(
            viewer::index_builds(&at),
            built,
            "a data request reads no VCF"
        );
        std::fs::remove_dir_all(&base).unwrap();
    }

    /// A run with reads, whose BAM turns into a link out of the root after
    /// the config listed it: the file that is sent is never the other one,
    /// once and while the two change places again and again. The reference
    /// may lie anywhere.
    #[test]
    fn a_file_that_turns_into_a_link_out_of_the_root_is_not_served() {
        use std::os::unix::fs::symlink;
        use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
        use std::time::{Duration, Instant};
        let base = og_io::scratch::ScratchDir::new("og-live-slot-swap");
        let (root, out) = (base.join("gd"), base.join("out"));
        let d = root.join("S");
        fs::create_dir_all(d.join("aligned")).unwrap();
        fs::create_dir_all(&out).unwrap();
        let fasta = out.join("ref.fa");
        fs::write(&fasta, ">chr1\nACGT\n").unwrap();
        fs::write(out.join("ref.fa.fai"), "chr1\t4\t6\t4\t5\n").unwrap();
        let bam = d.join("aligned/S_sorted.bam");
        let (mine, other) = (base.join("mine"), out.join("other.bam"));
        fs::write(&mine, "own reads").unwrap();
        fs::write(&other, "someone else's").unwrap();
        fs::hard_link(&mine, &bam).unwrap();
        fs::write(d.join("aligned/S_sorted.bam.bai"), "index").unwrap();
        let mut cfg = crate::server::Config::new(&root);
        cfg.viewer_fasta = Some(fasta.clone());
        let access = crate::server::AccessLog::new(&base.join("a.log"), 0.0).unwrap();
        let live = Live::new(cfg, Vec::new(), access);
        let (_, files) = run_config(&live, "S", &d, false).unwrap();
        let slot = files
            .iter()
            .flatten()
            .find(|f| f.name() == "S_sorted.bam")
            .expect("the BAM is a slot");
        let read = |p: &Path| {
            let mut s = String::new();
            let (mut f, m) = open_data(&live, &d, &files, p)?;
            f.read_to_string(&mut s)?;
            assert_eq!(m.len(), s.len() as u64);
            io::Result::Ok(s)
        };
        let mine_gen = viewer::reads::version(&mine).unwrap();
        let other_gen = viewer::reads::version(&other).unwrap();
        let read_slot = |g: &str| -> Result<String, (u16, &'static str)> {
            let mut b = open_viewer_slot(&live, &d, slot, Some(g), None)?;
            let mut s = String::new();
            b.reader.read_to_string(&mut s).map_err(|_| (500, "read"))?;
            Ok(s)
        };
        assert_eq!(read(slot.path()).unwrap(), "own reads");
        assert_eq!(read_slot(&mine_gen).unwrap(), "own reads");
        assert!(read(&fasta).unwrap().starts_with(">chr1"));
        let place = |link: bool| {
            let next = base.join("next");
            match link {
                true => symlink(&other, &next).unwrap(),
                false => fs::hard_link(&mine, &next).unwrap(),
            }
            fs::rename(&next, &bam).unwrap();
        };
        place(true);
        assert_eq!(fs::read_to_string(&bam).unwrap(), "someone else's");
        assert!(read(slot.path()).is_err(), "the link was followed");
        assert!(
            matches!(read_slot(&other_gen), Err((404, _))),
            "open_viewer_slot followed the BAM symlink swapped after slot selection"
        );
        assert!(read(&other).is_err());
        // Both answers are checked above. Which of them the race meets is up
        // to the scheduler, so it only has to show that no read leaks while
        // the file is swapped. On a busy machine the reads go on past the two
        // seconds until a swap has met them.
        let (stop, swaps) = (AtomicBool::new(false), AtomicU64::new(0));
        let mut met = 0;
        let (mut own, mut refused, mut leaked) = (0, 0, 0);
        std::thread::scope(|s| {
            s.spawn(|| {
                while !stop.load(Ordering::Relaxed) {
                    place(false);
                    place(true);
                    swaps.fetch_add(1, Ordering::Relaxed);
                }
            });
            let (start, before) = (Instant::now(), swaps.load(Ordering::Relaxed));
            while start.elapsed() < Duration::from_secs(2)
                || (met == 0 && start.elapsed() < Duration::from_secs(120))
            {
                match read_slot(&mine_gen).as_deref() {
                    Ok("own reads") => own += 1,
                    Ok(_) => leaked += 1,
                    Err(_) => refused += 1,
                }
                if let Ok(s) = read_slot(&other_gen)
                    && s != "own reads"
                {
                    leaked += 1;
                }
                met = swaps.load(Ordering::Relaxed) - before;
            }
            stop.store(true, Ordering::Relaxed);
        });
        assert_eq!(
            leaked, 0,
            "sent the other file ({own} own, {refused} refused)"
        );
        assert!(met > 0, "no swap while the file was read");
    }

    #[test]
    fn the_served_report_drops_the_line_on_local_links() {
        use og_render::html::{VIEWER_OFFLINE, VIEWER_URL};
        use og_render::notes::VIEWER_NOTE;
        let page = format!(
            "<a href=\"{VIEWER_URL}#chr1:5\">chr1:5</a>\n{VIEWER_NOTE}\n{VIEWER_OFFLINE}\n<p>next</p>"
        );
        let served = point_at_site("S1", &page);
        assert!(!served.contains(VIEWER_OFFLINE.trim()), "{served}");
        assert!(!served.contains(VIEWER_URL), "{served}");
        assert!(
            served.contains("href=\"/runs/S1/viewer/#chr1:5\""),
            "{served}"
        );
        assert_eq!(served.matches(LIVE_NOTE).count(), 1, "{served}");
        assert!(
            served.contains(&format!("{LIVE_NOTE}\n<p>next</p>")),
            "{served}"
        );
    }

    #[test]
    fn run_routes() {
        assert_eq!(run_route("/runs/S1/map.json", "/map.json"), Some("S1"));
        assert_eq!(run_route("/runs/a/b/map.json", "/map.json"), None);
        // A family folder of an earlier version can have such a name.
        assert_eq!(run_route("/runs/.x/map.json", "/map.json"), Some(".x"));
        for name in [".", "..", "-x", ""] {
            assert_eq!(
                run_route(&format!("/runs/{name}/map.json"), "/map.json"),
                None
            );
        }
    }
}
