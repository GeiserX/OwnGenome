//! The live site's run state: what `state.json`, `/runs.json` and the
//! event stream of `og live serve` say about each run.
//!
//! - [`Store`]: the stored messages of each run, `STATE_DIR/runs/<run>/
//!   events.jsonl`, read again whenever the file changes, so a message
//!   another process appends reaches every open stream.
//! - [`messages`], [`current_run`], [`run_finished`]: what a browser is sent
//!   of each message, and which messages are the newest run's.
//! - [`headline`]: one line per finished section, from og-render's own
//!   helpers, so it reads as the report does.
//! - [`Live`]: the state every request shares: the runs, each run's state
//!   ([`Live::base_state`], [`Live::state`]), the summary the headlines read
//!   and the home page's list ([`Live::runs_index`]).
//!
//! No path, task tag or parameter of a message reaches a page.

use crate::family::{Families, family_name, inside, known_families, realpath};
use crate::runs::{self, Run};
use crate::server::{AccessLog, Config};
use indexmap::IndexMap;
use jiff::tz::TimeZone;
use og_render::model::{Malformed, Summary, num};
use og_render::sections::clinvar::D;
use og_runlog::files;
use og_runlog::state::{Inputs, RunState, State, StepState, trace_files};
use og_runlog::steps::Step;
use og_runlog::tasks;
use og_summary::callability::{CUTOFF_ERROR, load_summary};
use og_summary::collect::group_c::{prune_saved_annotsv, saved_annotsv_has_withheld_spans};
use og_summary::publication::{Publication, SNAPSHOT};
use pycompat::json::{self, Dump, Value};
use pycompat::value::{py_str, truthy};
use sha2::{Digest, Sha256};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

pub type Obj = IndexMap<String, Value>;

/// The lock's data, also after another request panicked holding it.
pub(crate) fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

pub(crate) fn s(text: &str) -> Value {
    Value::Str(text.to_owned())
}

pub(crate) fn obj<'a>(pairs: impl IntoIterator<Item = (&'a str, Value)>) -> Value {
    Value::Object(pairs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

pub(crate) fn get<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    match v {
        Value::Object(o) => o.get(key),
        _ => None,
    }
}

fn get_str<'a>(v: &'a Value, key: &str) -> Option<&'a str> {
    match get(v, key) {
        Some(Value::Str(x)) => Some(x),
        _ => None,
    }
}

/// `json.dumps(value)` with Python's default separators.
pub fn dumps(value: &Value) -> String {
    json::dumps(value, &Dump::default()).unwrap_or_else(|_| "null".into())
}

/// `json.dumps(value, separators=(",", ":"))`.
pub fn dumps_compact(value: &Value) -> String {
    json::dumps(
        value,
        &Dump {
            separators: Some((",", ":")),
            ..Dump::default()
        },
    )
    .unwrap_or_else(|_| "null".into())
}

/// Seconds since the epoch.
pub fn now() -> f64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0.0, |d| d.as_secs_f64())
}

pub fn file_stamp(p: &Path) -> Option<(i128, u64)> {
    let m = fs::metadata(p).ok()?;
    Some((pycompat::mtime::mtime_ns(p).ok()?, m.len()))
}

// --- the stored messages ------------------------------------------------------------------

struct Cached {
    digest: ContentHash,
    events: Arc<Vec<Value>>,
}

/// `STATE_DIR/runs/<run>/events.jsonl` of every run, kept in memory and read
/// again from a new content snapshot.
pub struct Store {
    dir: PathBuf,
    runs: Mutex<HashMap<String, Cached>>,
}

/// How often an open stream looks at its run's file.
const POLL: Duration = Duration::from_millis(200);

impl Store {
    pub fn new(state_dir: &Path) -> Store {
        Store {
            dir: state_dir.join("runs"),
            runs: Mutex::new(HashMap::new()),
        }
    }

    /// The events file of `run`.
    pub fn path(&self, run: &str) -> PathBuf {
        self.dir.join(run).join("events.jsonl")
    }

    /// The runs with an events file, by name.
    pub fn known(&self) -> Vec<String> {
        let mut out: Vec<String> = fs::read_dir(&self.dir)
            .map(|rd| {
                rd.filter_map(|e| e.ok()?.file_name().into_string().ok())
                    .filter(|r| runs::valid_run(r) && self.path(r).is_file())
                    .collect()
            })
            .unwrap_or_default();
        out.sort();
        out
    }

    /// The stored messages of `run`: each line that is a JSON object.
    pub fn events(&self, run: &str) -> Arc<Vec<Value>> {
        let p = self.path(run);
        let raw = if p.is_file() {
            fs::read(&p).unwrap_or_default()
        } else {
            Vec::new()
        };
        let digest = content_hash(&raw);
        let mut runs = lock(&self.runs);
        if let Some(c) = runs.get(run)
            && c.digest == digest
        {
            return Arc::clone(&c.events);
        }
        let events = Arc::new(files::events_from_lines(
            String::from_utf8_lossy(&raw).split(['\n', '\r']),
        ));
        runs.insert(
            run.to_owned(),
            Cached {
                digest,
                events: Arc::clone(&events),
            },
        );
        events
    }

    /// The messages of `run` after the first `after`, once there are any or
    /// `timeout` has passed (then none), or `stop` is set.
    pub fn wait(
        &self,
        run: &str,
        after: usize,
        timeout: Duration,
        stop: &AtomicBool,
    ) -> Vec<Value> {
        let end = Instant::now() + timeout;
        let path = self.path(run);
        let mut seen = None;
        loop {
            // Weblog writers append. State requests also read the complete
            // contents, so the stream can wait for a length change.
            let length = fs::metadata(&path).ok().map(|m| m.len());
            if seen != Some(length) {
                let evs = self.events(run);
                if evs.len() > after {
                    return evs[after..].to_vec();
                }
                seen = Some(length);
            }
            let left = end.saturating_duration_since(Instant::now());
            if left.is_zero() || stop.load(Ordering::SeqCst) {
                return Vec::new();
            }
            std::thread::sleep(left.min(POLL));
        }
    }
}

// --- what a message says ------------------------------------------------------------------

fn event_is(ev: &Value, name: &str) -> bool {
    get_str(ev, "event") == Some(name)
}

/// Whether the run is over: run-all.sh posts `pgp_run_finished` as its last
/// message, so a run is over only while that is the newest message (a
/// message after it is a later run of the same sample).
pub fn run_finished(events: &[Value]) -> bool {
    events
        .last()
        .is_some_and(|e| event_is(e, "pgp_run_finished"))
}

/// The messages of the newest run of a sample: those after the last
/// `pgp_run_finished` that is not the newest message, and from the last
/// weblog `started` when that comes later (a bare nextflow run posts no
/// `pgp_run_finished`).
pub fn current_run(events: &[Value]) -> &[Value] {
    let mut start = 0;
    if events.len() > 1 {
        for (i, ev) in events[..events.len() - 1].iter().enumerate() {
            if event_is(ev, "pgp_run_finished") {
                start = i + 1;
            }
        }
    }
    if let Some(i) = (start..events.len())
        .rev()
        .find(|&i| event_is(&events[i], "started"))
    {
        start = i;
    }
    &events[start..]
}

/// `'SV:MANTA (s1)'` as `(MANTA, s1)`: the process without its workflow
/// prefix and the tag (og-nf's reading); `None` for a name of two words.
pub fn task_name(name: &str) -> (Option<String>, Option<String>) {
    match og_nf::name::task_name(name) {
        Some((p, tag)) => (Some(p.to_owned()), tag.map(str::to_owned)),
        None => (None, None),
    }
}

/// Which step runs each process.
pub fn step_of_process(steps: &[Step]) -> HashMap<&str, &str> {
    let mut out = HashMap::new();
    for s in steps {
        for p in &s.processes {
            out.insert(p.as_str(), s.step.as_str());
        }
    }
    out
}

fn text_of(v: &Value) -> String {
    match v {
        Value::Str(x) => x.clone(),
        other => py_str(other).unwrap_or_default(),
    }
}

/// What the browser is sent for each stored message, in order: `(id,
/// payload)`. The id is the message's place in the run's messages (the
/// first of `events` is `start + 1`). No path, parameter or tag leaves here.
pub fn messages(events: &[Value], steps: &[Step], start: usize) -> Vec<(usize, Value)> {
    let owner = step_of_process(steps);
    events
        .iter()
        .enumerate()
        .map(|(i, ev)| {
            let mut p = Obj::new();
            p.insert(
                "event".into(),
                get(ev, "event").cloned().unwrap_or(Value::Null),
            );
            p.insert(
                "utc".into(),
                get(ev, "utcTime").cloned().unwrap_or(Value::Null),
            );
            if let Some(tr @ Value::Object(_)) = get(ev, "trace") {
                let name = [get(tr, "name"), get(tr, "process")]
                    .into_iter()
                    .flatten()
                    .find(|v| truthy(v))
                    .map(text_of)
                    .unwrap_or_default();
                let (proc, _) = task_name(&name);
                let step = proc
                    .as_deref()
                    .and_then(|p| owner.get(p))
                    .map_or(Value::Null, |st| s(st));
                p.insert("process".into(), proc.map_or(Value::Null, Value::Str));
                p.insert("step".into(), step);
                p.insert(
                    "status".into(),
                    get(tr, "status").cloned().unwrap_or(Value::Null),
                );
                p.insert(
                    "attempt".into(),
                    get(tr, "attempt").cloned().unwrap_or(Value::Null),
                );
            }
            if event_is(ev, "pgp_step") {
                p.insert(
                    "step".into(),
                    get(ev, "step").cloned().unwrap_or(Value::Null),
                );
                p.insert(
                    "state".into(),
                    match get(ev, "state") {
                        Some(Value::Str(state)) => Value::Str(files::shown_result(state)),
                        _ => Value::Null,
                    },
                );
            }
            if event_is(ev, "pgp_run_finished") {
                p.insert(
                    "exit".into(),
                    get(ev, "exit").cloned().unwrap_or(Value::Null),
                );
            }
            p.retain(|_, v| *v != Value::Null);
            (start + i + 1, Value::Object(p))
        })
        .collect()
}

// --- headlines ----------------------------------------------------------------------------

/// The first line, and the section's caveat when the helper ends with it
/// (never re-worded), as two sentences the page can cut after the first.
fn with_note(lines: &[String], note: &str) -> Option<String> {
    let first = lines.first()?;
    if lines.last().map(String::as_str) != Some(note) {
        return Some(first.clone());
    }
    let dot = if first.trim_end().ends_with(['.', '!', '?']) {
        ""
    } else {
        "."
    };
    Some(format!("{first}{dot} {note}"))
}

fn first(lines: Vec<String>) -> Result<String, Malformed> {
    lines
        .into_iter()
        .next()
        .ok_or_else(|| Malformed("no line".into()))
}

/// A number Python compares with `> 0`; an error for any other value.
fn positive(v: &Value) -> Result<bool, Malformed> {
    match v {
        Value::Int(n) => Ok(*n > 0),
        Value::Float(f) => Ok(*f > 0.0),
        Value::Bool(b) => Ok(*b),
        _ => Err(Malformed("not a number".into())),
    }
}

fn or_zero(v: Option<&Value>) -> Value {
    v.filter(|v| truthy(v)).cloned().unwrap_or(Value::Int(0))
}

/// Review observations whose origin is unresolved. The collector marks
/// retained ClinVar P/LP rows, catalog-matching deletions and deletions near
/// a catalog one.
pub(crate) fn mito_origin_needs_review(data: &Value) -> bool {
    mito_origin_review(data, false)
}

/// [`mito_origin_needs_review`] for disease-associated observations only:
/// a deletion counts when its junction is the catalog deletion's
/// (`known`, with breakpoints that match it), never one that is only near
/// a listed deletion, which has no ClinVar ID.
fn mito_disease_origin_needs_review(data: &Value) -> bool {
    mito_origin_review(data, true)
}

fn mito_origin_review(data: &Value, disease_only: bool) -> bool {
    let unresolved = |row| get(row, "origin_unresolved").is_some_and(truthy);
    // A deletion near a listed one carries its flag apart, so a reader
    // older than `near_known` never reads it as the catalog deletion's.
    let near_unresolved = |row| get(row, "near_origin_unresolved").is_some_and(truthy);
    let annotated = get(data, "annotation").and_then(|a| get(a, "variants"));
    let deletions = get(data, "deletions").and_then(|d| get(d, "listed"));
    let named = |row: &Value| {
        !disease_only
            || get(row, "known")
                .filter(|k| truthy(k))
                .is_some_and(|k| og_render::sections::mito::same_deletion(row, k))
    };
    matches!(annotated, Some(Value::Array(rows)) if rows.iter().any(unresolved))
        || matches!(get(data, "confirmed"), Some(Value::Array(rows)) if rows.iter().any(|row| {
            unresolved(row) && get_str(row, "filter") == Some("PASS")
        }))
        || matches!(deletions, Some(Value::Array(rows)) if rows.iter().any(|row| {
            (unresolved(row) && named(row)) || (!disease_only && near_unresolved(row))
        }))
}

/// The sentence that opens the couple headline when `gaps` genes have a
/// partner not fully assessed or `unresolved` genes have unresolved
/// findings only, else nothing.
fn couple_warning(gaps: usize, unresolved: usize) -> String {
    let genes = |n: usize| format!("{n} gene{}", if n == 1 { "" } else { "s" });
    let mut parts = Vec::new();
    if gaps > 0 {
        parts.push(format!(
            "{} where the other partner was not fully assessed",
            genes(gaps)
        ));
    }
    if unresolved > 0 {
        parts.push(format!(
            "{} with unresolved findings, not counted as a change",
            genes(unresolved)
        ));
    }
    if parts.is_empty() {
        String::new()
    } else {
        format!("Review: {}. ", parts.join(" and "))
    }
}

/// `(text, attention)` of section `key` from its helper, `None` for a key
/// without one. An error is a summary the helper cannot read.
fn line_of(key: &str, sm: &Summary) -> Result<Option<(Option<String>, bool)>, Malformed> {
    use og_render::notes::{self, COUPLE_NOTE, ROH_NOTE, VIRAL_NOTE};
    use og_render::sections as sec;
    let x = sm.section(key);
    let d = D::of(&x);
    let data = x.data;
    let flag = |k: &str| get(data, k).is_some_and(truthy);
    Ok(Some(match key {
        "clinvar" => {
            let n = or_zero(get(data, "count"));
            // Held and low-confidence calls stay outside the count, but they
            // are still P/LP matches: name them and ask for attention.
            let counts = sec::clinvar::call_quality_counts(&d)?;
            let below = match counts.below {
                None | Some(Value::Null) => 0,
                Some(Value::Int(b)) => usize::try_from(b.max(0)).unwrap_or(usize::MAX),
                Some(_) => return Err(Malformed("low_confidence is not a count".into())),
            };
            let more = (counts.held + counts.doubted).saturating_add(below);
            let held_text = match more {
                0 => String::new(),
                1 => "1 more needs confirmation or falls below the call floor. ".to_owned(),
                m => format!("{m} more need confirmation or fall below the call floor. "),
            };
            (
                Some(format!(
                    "Pathogenic/Likely Pathogenic hits: {}. {held_text}{}",
                    py_str(&n).map_err(|e| Malformed(e.to_string()))?,
                    og_render::notes::CLINVAR_FREQ_NOTE
                )),
                positive(&n)? || more > 0,
            )
        }
        "carrier" => (
            Some(first(sec::carrier::summary_lines(sm, &d)?)?),
            flag("carriers")
                || flag("x_dominant_het")
                || flag("hom_or_hemizygous")
                || flag("uncertain"),
        ),
        "couple" => (
            // The wire shows a headline's first sentence only, so a gene
            // with a partner not fully assessed or an unresolved finding is
            // said first, before "Partner: ...".
            with_note(&sec::couple::lines(&d)?, COUPLE_NOTE).map(|h| {
                let rows = |k: &str| match get(data, k) {
                    Some(Value::Array(rows)) => rows.as_slice(),
                    _ => &[],
                };
                let unresolved = rows("unresolved");
                // A coverage gap and an unresolved result can occur on the same
                // row. Count both warnings without changing the one-partner total.
                let gaps = rows("one_partner_not_assessed").len()
                    + unresolved
                        .iter()
                        .filter(|row| {
                            get_str(row, "risk").is_some_and(|risk| {
                                risk.ends_with(
                                    og_summary::collect::group_c::ONE_PARTNER_NOT_ASSESSED,
                                )
                            })
                        })
                        .count();
                couple_warning(gaps, unresolved.len()) + &h
            }),
            flag("shared")
                || flag("x_linked")
                || flag("one_partner_not_assessed")
                || flag("unresolved"),
        ),
        "roh" => {
            let lines = sec::roh::lines(&x)?;
            let f = lines
                .iter()
                .find(|l| l.starts_with("**"))
                .cloned()
                .map_or_else(|| first(lines.clone()), Ok)?;
            let key = notes::roh_note_key(get(data, "af_used"));
            let note = notes::text(key).unwrap_or(ROH_NOTE);
            let text = if f == note {
                Some(f)
            } else {
                with_note(&[f, note.to_owned()], note)
            };
            (text, flag("upd_flag"))
        }
        "pypgx" => (
            sec::pgx::pypgx_lines(&x)?.into_iter().next(),
            flag("low_gq") || flag("not_callable"),
        ),
        "annotsv" => (Some(first(sec::annotsv::lines(&d)?)?), flag("count")),
        "viral" => (
            with_note(&sec::viral::lines(&x)?, VIRAL_NOTE),
            flag("found"),
        ),
        "archaic" => (Some(first(sec::archaic::lines(data)?)?), false),
        "lpa" => (Some(first(sec::lpa::lines(&x)?)?), false),
        "cpsr" => {
            let empty = Value::Object(IndexMap::new());
            let dbs = sm.get("databases").filter(|v| truthy(v)).unwrap_or(&empty);
            let hits = sec::cpsr::clinvar_hits(sm);
            let lines = sec::cpsr::lines(&d, &D::new(dbs, "databases"), hits)?;
            let Some(l0) = lines.into_iter().next() else {
                return Ok(Some((None, false)));
            };
            let plp = get(data, "plp").filter(|v| truthy(v));
            let n = match plp {
                None => 0,
                Some(Value::Array(a)) => a.len(),
                Some(Value::Object(o)) => o.len(),
                Some(Value::Str(t)) => t.chars().count(),
                Some(_) => return Err(Malformed("plp has no length".into())),
            };
            (
                Some(format!("Pathogenic/Likely Pathogenic rows: {n}. {l0}")),
                n > 0,
            )
        }
        "mito" => {
            let lines = sec::mito::mito_lines(&x)?;
            let a = get(data, "annotation").filter(|v| truthy(v));
            let plp = or_zero(a.and_then(|a| get(a, "clinvar_plp")));
            let origin_review = mito_origin_needs_review(data);
            let disease_origin_review = mito_disease_origin_needs_review(data);
            let filter_review = num(a.and_then(|a| get(a, "clinvar_plp_unresolved_filter")))
                .is_some_and(|n| n > 0.0);
            let f = if disease_origin_review {
                Some(
                    "Disease-associated mitochondrial observations need review because their origin is unresolved."
                        .into(),
                )
            } else if origin_review {
                // Only a deletion near a listed one: its junction is not the
                // listed deletion's, and the catalog gives it no ClinVar ID.
                Some(
                    "A mitochondrial deletion near a listed one needs review because its origin is unresolved; its breakpoints do not match the listed deletion, so it is not named."
                        .into(),
                )
            } else if filter_review {
                Some("ClinVar P/LP observations need review because their allele filters are unresolved.".into())
            } else {
                lines
                    .iter()
                    .find(|l| l.starts_with("ClinVar pathogenic"))
                    .or(lines.first())
                    .cloned()
            };
            (f, positive(&plp)? || origin_review || filter_review)
        }
        _ => return Ok(None),
    }))
}

/// `(text, tone)` of one summary section, tone `info` or `attention`;
/// `None` while it has no file. The text comes from og-render's helpers, so
/// it reads as the report does; no tone says a section is fine (a ClinVar
/// screen with no hit is `info`, never an all-clear).
pub fn headline(
    key: &str,
    sec: Option<&Value>,
    summary: &Summary,
) -> Option<(String, &'static str)> {
    let sec = sec?;
    let state = get(sec, "state");
    let state_s = match state {
        None | Some(Value::Null) => return None,
        Some(Value::Str(x)) if x == "missing" => return None,
        Some(v) => text_of(v),
    };
    let title = get(sec, "title")
        .filter(|v| truthy(v))
        .map_or_else(|| key.to_owned(), text_of);
    if state_s == "failed" || state_s == "unreadable" {
        let note = get(sec, "note")
            .filter(|v| truthy(v))
            .map_or_else(|| state_s.clone(), text_of);
        return Some((format!("{title}: {note}"), "attention"));
    }
    if state_s == "stale" {
        let note = og_render::notes::stale_note(&summary.section(key)).unwrap_or_default();
        return Some((format!("{title}: {note}"), "attention"));
    }
    let (text, attention) = line_of(key, summary)
        .ok()
        .flatten()
        .unwrap_or((None, false));
    let mut text = text
        .unwrap_or_else(|| format!("{title}: finished, see the report"))
        .replace("**", "");
    let older = summary.section(key).older;
    // AnnotSV's line already says it of its whole table.
    if older && !text.contains(og_summary::collect::group_c::EARLIER_RUN) {
        text.push_str(" (in part from an earlier run)");
    }
    let attention = attention || older;
    Some((text, if attention { "attention" } else { "info" }))
}

/// The report's anchor of a summary key: the id of the section that lists
/// it among its keys.
pub fn anchor_of(key: &str) -> Option<&'static str> {
    og_render::chapters::CHAPTERS
        .iter()
        .flat_map(|c| c.sections.iter())
        .find(|s| s.keys.contains(&key))
        .map(|s| s.id)
}

// --- the summary the headlines read --------------------------------------------------------

/// `YYYY-MM-DDTHH:MM:SS` (the first 19 characters) as UTC epoch seconds.
fn utc_seconds(text: &str) -> Option<f64> {
    let t: String = text.chars().take(19).collect();
    let (date, time) = t.split_once('T')?;
    let mut d = date.split('-');
    let mut h = time.split(':');
    let num = |x: Option<&str>, max: usize| -> Option<i64> {
        let x = x?;
        (!x.is_empty() && x.len() <= max && x.bytes().all(|b| b.is_ascii_digit()))
            .then(|| x.parse().ok())
            .flatten()
    };
    let (y, mo, dd) = (num(d.next(), 4)?, num(d.next(), 2)?, num(d.next(), 2)?);
    let (hh, mi, ss) = (num(h.next(), 2)?, num(h.next(), 2)?, num(h.next(), 2)?);
    if d.next().is_some() || h.next().is_some() || y < 1 {
        return None;
    }
    let dt = jiff::civil::DateTime::new(
        i16::try_from(y).ok()?,
        i8::try_from(mo).ok()?,
        i8::try_from(dd).ok()?,
        i8::try_from(hh).ok()?,
        i8::try_from(mi).ok()?,
        i8::try_from(ss).ok()?,
        0,
    )
    .ok()?;
    let z = dt.to_zoned(TimeZone::UTC).ok()?;
    Some(z.timestamp().as_second() as f64)
}

type ContentHash = [u8; 32];

fn content_hash(bytes: &[u8]) -> ContentHash {
    Sha256::digest(bytes).into()
}

fn done_steps<'s, 'a>(
    st: &'s State<'a>,
) -> impl Iterator<Item = &'s og_runlog::state::StepOut<'a>> {
    st.steps.iter().filter(|s| s.state == StepState::Done)
}

struct SavedSummary {
    bytes: Vec<u8>,
    digest: ContentHash,
    modified: Option<f64>,
}

fn visible_saved_summary(
    mut summary: Cow<'_, Value>,
    show_secondary: bool,
) -> Option<Cow<'_, Value>> {
    if !show_secondary {
        if !og_summary::secondary_findings::filtered(&summary) {
            return None;
        }
        prune_saved_annotsv(summary.to_mut());
    }
    og_summary::repeat_holds::hold_saved(summary.to_mut());
    Some(summary)
}

impl SavedSummary {
    fn read(d: &Path, root: &Path) -> Option<Self> {
        let p = d.join("summary.json");
        if !inside(&p, &realpath(d)) || !inside(&p, root) || !p.is_file() {
            return None;
        }
        let mut file = fs::File::open(p).ok()?;
        let modified = file
            .metadata()
            .ok()?
            .modified()
            .ok()
            .and_then(|m| m.duration_since(UNIX_EPOCH).ok())
            .map(|t| t.as_secs_f64());
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes).ok()?;
        Some(Self {
            digest: content_hash(&bytes),
            bytes,
            modified,
        })
    }

    fn parse(&self) -> Result<Option<Value>, &'static str> {
        match load_summary(&String::from_utf8_lossy(&self.bytes)) {
            Ok(v) => Ok(matches!(get(&v, "sections"), Some(Value::Object(_))).then_some(v)),
            Err(json::JsonError::Decode(CUTOFF_ERROR, _)) => Err(CUTOFF_ERROR),
            Err(_) => Ok(None),
        }
    }
}

/// A committed report and its sidecars share an atomic publication with
/// their source summary. A loose summary cannot attest to legacy files.
pub(crate) fn published_annotsv_artifacts_stale(publication: &Publication) -> bool {
    publication
        .value("summary")
        .is_none_or(saved_annotsv_has_withheld_spans)
}

pub(crate) fn published_pgx_artifacts_stale(
    name: &str,
    dir: &Path,
    publication: &Publication,
) -> bool {
    publication
        .value("summary")
        .is_some_and(og_summary::pgx_holds::summary_has_unheld_unverified_pgx)
        || publication
            .text("html")
            .is_some_and(|page| !runs::pgx_page_allowed(name, dir, page, Some(publication)))
}

pub(crate) enum SummaryError {
    Cutoff,
    Unpublished,
}

pub(crate) type SummaryRead = Result<Option<Arc<Value>>, SummaryError>;
type Stamped = (ContentHash, Value);

/// The overview of a summary for the home page (`levels`, `attention`,
/// `top`, `lead`, ...), and the results built from one: what
/// [`crate::plugins::ResultsFns`] gives when the site has them.
pub type Overview = Option<Value>;

// --- the shared state ---------------------------------------------------------------------

/// The state both the requests and the event streams share.
pub struct Live {
    pub cfg: Config,
    /// The root, links followed.
    pub root: PathBuf,
    pub store: Store,
    pub steps: Vec<Step>,
    pub tz: TimeZone,
    pub access: AccessLog,
    /// The Host names a request may carry.
    pub allowed: BTreeSet<String>,
    /// Event streams open now, and how many may be.
    pub streams: AtomicUsize,
    pub max_streams: AtomicUsize,
    pub stopping: AtomicBool,
    pub(crate) mane: crate::map::consequences::Cache,
    pub(crate) sidecars: crate::search::Sidecars,
    /// Cached overview of a saved summary, keyed by its bytes.
    attention_cache: Mutex<HashMap<PathBuf, Stamped>>,
}

fn headlines(st: &State<'_>, summary: Option<&Value>) -> Value {
    let mut out = Obj::new();
    if let Some(sm) = summary
        && let Ok(parsed) = Summary::parse(&dumps(sm))
    {
        let sections = get(sm, "sections");
        for step in done_steps(st) {
            for k in &step.step.sections {
                let sec = sections.and_then(|x| get(x, k));
                if let Some((text, tone)) = headline(k, sec, &parsed) {
                    out.insert(
                        k.clone(),
                        obj([
                            ("text", Value::Str(text)),
                            ("tone", s(tone)),
                            ("step", s(&step.step.step)),
                        ]),
                    );
                }
            }
        }
    }
    Value::Object(out)
}

impl Live {
    pub fn new(cfg: Config, steps: Vec<Step>, access: AccessLog) -> Live {
        let root = realpath(&cfg.root);
        let mut allowed: BTreeSet<String> = ["127.0.0.1", "localhost", "::1"]
            .iter()
            .map(|h| (*h).to_owned())
            .collect();
        if cfg.bind != "0.0.0.0" && cfg.bind != "::" {
            allowed.insert(
                cfg.bind
                    .trim_matches(|c| c == '[' || c == ']')
                    .to_lowercase(),
            );
        }
        Live {
            store: Store::new(&cfg.state_dir),
            max_streams: AtomicUsize::new(cfg.max_streams),
            root,
            steps,
            tz: TimeZone::system(),
            access,
            allowed,
            streams: AtomicUsize::new(0),
            stopping: AtomicBool::new(false),
            mane: crate::map::consequences::Cache::default(),
            sidecars: crate::search::Sidecars::default(),
            attention_cache: Mutex::new(HashMap::new()),
            cfg,
        }
    }

    /// Every run the site knows now.
    pub fn runs(&self) -> BTreeMap<String, Run> {
        self.listed().0
    }

    /// The same, with the families it was made from.
    pub fn listed(&self) -> (BTreeMap<String, Run>, Families) {
        let families = known_families(&self.root);
        let runs = runs::list(&self.root, &self.store.known(), &families);
        (runs, families)
    }

    /// Run `name`, when it is a valid name of a run the site knows.
    pub fn run(&self, name: &str) -> Option<Run> {
        if !family_name(name) {
            return None;
        }
        self.runs().remove(name)
    }

    /// The state of `run`'s newest run, without headlines or plugins (the
    /// home page's view), and its messages.
    pub fn base_state(&self, run: &Run) -> (State<'_>, Arc<Vec<Value>>) {
        let d = run.folder(&self.root);
        let publication = self.publication(&d).ok().flatten();
        self.published_state(run, publication.as_ref())
    }

    pub(crate) fn published_state(
        &self,
        run: &Run,
        publication: Option<&Publication>,
    ) -> (State<'_>, Arc<Vec<Value>>) {
        let d = run.folder(&self.root);
        let events = self.store.events(&run.name);
        let st = self.base_state_of_at(&run.name, &d, &events, None, publication);
        (st, events)
    }

    fn base_state_of_at(
        &self,
        name: &str,
        d: &Path,
        events: &[Value],
        replay: Option<f64>,
        publication: Option<&Publication>,
    ) -> State<'_> {
        let status = match publication {
            Some(p) => Some(files::RunStatus::from_text(
                p.text("progress").unwrap_or_default(),
            )),
            None => files::read_run_status(&d.join("logs/run_status.tsv"))
                .ok()
                .flatten(),
        }
        .map(files::RunStatus::shown);
        let started = status.as_ref().and_then(|s| s.started());
        let scoped;
        let events = if let Some(p) = publication {
            scoped = events
                .iter()
                .filter(|event| {
                    if get_str(event, "event").is_some_and(|kind| kind.starts_with("pgp_"))
                        && let Some(id) = get_str(event, "runId")
                    {
                        return id == p.run_id();
                    }
                    started.is_some_and(|start| {
                        get_str(event, "utcTime")
                            .and_then(utc_seconds)
                            .is_some_and(|at| at >= start.floor())
                    })
                })
                .cloned()
                .collect::<Vec<_>>();
            &scoped
        } else {
            events
        };
        let cur = current_run(events);
        let pt_path = d.join("nextflow").join("process_status.tsv");
        let mut pt = if publication.is_none() {
            files::read_process_status(&pt_path).ok().flatten()
        } else {
            None
        };
        if pt.is_some()
            && let Some(st) = started
            && pycompat::mtime::mtime(&pt_path).is_ok_and(|m| m < st)
        {
            pt = None; // an earlier run's table
        }
        if let Some(all) = pt.as_mut() {
            og_runlog::state::check_alignment_route(&pt_path, all);
        }
        let events_path = self.store.path(name);
        let inp = Inputs {
            status: status.as_ref(),
            process_status: pt.as_ref(),
            no_sample_had: files::read_no_sample_had(&pt_path),
            trace_tasks: tasks::trace_tasks(&trace_files(d, started), name, &self.tz),
            event_tasks: tasks::event_tasks(cur, name),
            events: cur,
            sources: files::summary_sources(d),
            heard: match replay {
                Some(at) => Some(
                    cur.last()
                        .and_then(|ev| get_str(ev, "utcTime"))
                        .and_then(utc_seconds)
                        .unwrap_or(at),
                ),
                None => og_runlog::state::last_heard(d, &[events_path.as_path()]),
            },
        };
        let mut st = og_runlog::state::build(
            name,
            &self.steps,
            &inp,
            replay.unwrap_or_else(now),
            &self.tz,
        );
        if run_finished(events) && matches!(st.run, RunState::Running | RunState::Stopped) {
            st.run = RunState::Finished;
        }
        st
    }

    /// [`Live::base_state`] as JSON, with `events`: the message count the
    /// page paints a message ahead of `state.json` past.
    pub fn base_json(&self, st: &State<'_>, events: usize) -> Value {
        let mut v = st.to_json();
        if let Value::Object(o) = &mut v {
            o.insert("events".into(), Value::Int(events as i128));
        }
        v
    }

    /// `state.json` of `run`: the base state, each section's report anchor,
    /// the headlines and what the plugins add.
    pub fn state(&self, run: &Run) -> Value {
        let d = run.folder(&self.root);
        let publication = self.publication(&d).ok().flatten();
        let (st, events) = self.published_state(run, publication.as_ref());
        let mut plugins = crate::plugins::state_hooks_with(self, &d, || {
            crate::plugins::ops_hook(self, &d, &st, &events)
        });
        if let Some(p) = &publication {
            crate::snapshot::published_addons(&mut plugins, p);
        }
        let summary = self.summary_for_snapshot(&run.name, &d, &st, publication.as_ref());
        self.state_json(
            run,
            publication.as_ref(),
            &st,
            events.len(),
            plugins,
            summary.as_ref().ok().and_then(Option::as_deref),
        )
    }

    /// The same page state at a replayed time, with the demo's invented host.
    pub(crate) fn replay_state(
        &self,
        run: &Run,
        at: f64,
        host: &dyn og_runlog::host::Host,
    ) -> Value {
        let d = run.folder(&self.root);
        let events = self.store.events(&run.name);
        let st = self.base_state_of_at(&run.name, &d, &events, Some(at), None);
        let ctx = crate::ops::Ctx {
            now: at,
            steps: &self.steps,
            host,
            tz: &self.tz,
        };
        let plugins = crate::plugins::state_hooks_with(self, &d, || {
            crate::ops::hook(Some(&d), &st, &events, &self.cfg.ops, &ctx).to_json()
        });
        let summary = self.summary_with_error(&run.name, &d, &st);
        self.state_json(
            run,
            None,
            &st,
            events.len(),
            plugins,
            summary.as_ref().ok().and_then(Option::as_deref),
        )
    }

    pub(crate) fn state_json(
        &self,
        run: &Run,
        publication: Option<&Publication>,
        st: &State<'_>,
        events: usize,
        mut plugins: Value,
        summary: Option<&Value>,
    ) -> Value {
        let d = run.folder(&self.root);
        let mut v = self.base_json(st, events);
        let mut anchors = Obj::new();
        for k in st.steps.iter().flat_map(|s| s.step.sections.iter()) {
            if let Some(a) = anchor_of(k) {
                anchors.insert(k.clone(), s(a));
            }
        }
        let headlines = headlines(st, summary);
        let show_secondary = secondary_findings_enabled(&d);
        let annotsv_stale =
            !show_secondary && publication.is_some_and(published_annotsv_artifacts_stale);
        let pgx_stale =
            publication.is_some_and(|p| published_pgx_artifacts_stale(&run.name, &d, p));
        if let Value::Object(addons) = &mut plugins {
            if !show_secondary {
                for name in ["charts", "search"] {
                    if annotsv_stale {
                        addons.insert(name.into(), Value::Object(Obj::new()));
                    } else if let Some(Value::Object(addon)) = addons.get_mut(name)
                        && let Some(data) = addon.get_mut("data")
                        && !og_summary::secondary_findings::filtered(data)
                    {
                        *data = Value::Null;
                    }
                }
            }
            if pgx_stale {
                addons.insert("search".into(), Value::Object(Obj::new()));
            } else if let Some(Value::Object(addon)) = addons.get_mut("search")
                && let Some(data) = addon.get("data")
                && !matches!(data, Value::Null)
                && !og_summary::pgx_holds::search_index_allowed(data)
            {
                addon.clear();
            }
        }
        if let Value::Object(addons) = &mut plugins
            && let Some(Value::Object(search)) = addons.get_mut("search")
            && let Some(data) = search.get_mut("data")
            && *data != Value::Null
        {
            self.family_of_index(&run.name, &d, publication, data, summary);
            crate::snapshot::canonical_sidecar(data);
        }
        let stamp = match (file_stamp(&d.join("summary.json")), show_secondary) {
            (Some((m, n)), true) => s(&format!("{m}-{n}")),
            (Some((m, n)), false) => s(&format!("{m}-{n}-filtered")),
            (None, true) => Value::Null,
            (None, false) => s("filtered"),
        };
        if let Value::Object(o) = &mut v {
            o.insert("anchors".into(), Value::Object(anchors));
            o.insert("headlines".into(), headlines);
            o.insert("plugins".into(), plugins);
            o.insert("results_stamp".into(), stamp);
            if let Some(why) = self.report_pending(&run.name, &d, publication) {
                o.insert("report_pending".into(), s(why));
            }
        }
        v
    }

    /// Gives a saved search index of `name` the family results of `summary`,
    /// which is without what the relationship check holds: the index can be
    /// older than the check.
    pub(crate) fn family_of_index(
        &self,
        name: &str,
        d: &Path,
        publication: Option<&Publication>,
        index: &mut Value,
        summary: Option<&Value>,
    ) {
        let gate = crate::family::refused_families(&self.root);
        let held = self.family_held(name, d, publication, &gate);
        let spans = summary.map(crate::results::closable_of).unwrap_or_default();
        og_render::index::with_family_of(index, summary, held, &spans);
    }

    /// The names of the person whose results are in `d`: the folder's, and
    /// the one in the saved summary, for a folder that was renamed.
    pub(crate) fn names_of(
        &self,
        name: &str,
        d: &Path,
        publication: Option<&Publication>,
    ) -> Vec<String> {
        let saved = self.saved_summary(d, publication);
        let old = saved.as_ref().and_then(|s| get_str(s, "sample"));
        [Some(name), old.filter(|old| *old != name)]
            .into_iter()
            .flatten()
            .map(str::to_owned)
            .collect()
    }

    /// Whether the relationship check holds a ranking or a couple of `name`,
    /// also one with a partner whom only their saved summary names.
    /// Their saved report then opens only when a line in it says that it has
    /// no family result: nothing else in a page says what it shows.
    pub(crate) fn family_held(
        &self,
        name: &str,
        d: &Path,
        publication: Option<&Publication>,
        gate: &og_pedigree::gate::Gate,
    ) -> bool {
        if !gate.holds_any() {
            return false;
        }
        gate.couple(name, None).is_some()
            || self
                .saved_summary(d, publication)
                .is_some_and(|v| og_summary::collect::family_hold::held(gate, d, &v).is_some())
    }

    /// Whether it holds the couple's own file of `name`.
    pub(crate) fn couple_held(
        &self,
        name: &str,
        d: &Path,
        publication: Option<&Publication>,
        gate: &og_pedigree::gate::Gate,
    ) -> bool {
        match self.saved_summary(d, publication) {
            Some(v) if get_str(&v, "sample").is_some() => {
                og_summary::collect::family_hold::couple_held(gate, d, &v).is_some()
            }
            _ => gate.couple(name, None).is_some(),
        }
    }

    fn saved_summary(&self, d: &Path, publication: Option<&Publication>) -> Option<Value> {
        match publication {
            Some(p) => p.value("summary").cloned(),
            None => SavedSummary::read(d, &self.root).and_then(|s| s.parse().ok().flatten()),
        }
    }

    /// Why the person's page does not offer the saved report.
    pub(crate) fn report_pending(
        &self,
        name: &str,
        d: &Path,
        publication: Option<&Publication>,
    ) -> Option<&'static str> {
        let gate = crate::family::refused_families(&self.root);
        if self.family_held(name, d, publication, &gate)
            && runs::report_page(name, d, publication)
                .is_some_and(|page| !og_summary::collect::family_hold::is_marked(&page))
        {
            return Some(og_summary::collect::family_hold::REPORT_CLOSED);
        }
        runs::report_pending_reason(name, d, publication)
    }

    /// The saved publication, or a collection from completed steps when none exists.
    pub fn summary(&self, sample: &str, d: &Path, st: &State<'_>) -> Option<Arc<Value>> {
        self.summary_with_error(sample, d, st).ok().flatten()
    }

    pub(crate) fn publication(&self, d: &Path) -> Result<Option<Publication>, SummaryError> {
        let path = d.join(SNAPSHOT);
        if !inside(&path, d) || !inside(&path, &self.root) {
            return Err(SummaryError::Unpublished);
        }
        Publication::read(d).map_err(|_| SummaryError::Unpublished)
    }

    pub(crate) fn summary_with_error(&self, sample: &str, d: &Path, st: &State<'_>) -> SummaryRead {
        let publication = self.publication(d)?;
        self.summary_for_snapshot(sample, d, st, publication.as_ref())
    }

    /// Without the results of a family that the relationship check holds.
    pub(crate) fn summary_for_snapshot(
        &self,
        sample: &str,
        d: &Path,
        st: &State<'_>,
        publication: Option<&Publication>,
    ) -> SummaryRead {
        let mut read = self.saved_or_collected(sample, d, st, publication)?;
        if let Some(summary) = &mut read {
            let gate = crate::family::refused_families(&self.root);
            crate::family::hold_refused(&gate, d, Arc::make_mut(summary));
        }
        Ok(read)
    }

    fn saved_or_collected(
        &self,
        sample: &str,
        d: &Path,
        st: &State<'_>,
        publication: Option<&Publication>,
    ) -> SummaryRead {
        let show_secondary = secondary_findings_enabled(d);
        if let Some(p) = publication {
            let Some(summary) = p.value("summary") else {
                return Err(SummaryError::Unpublished);
            };
            if let Some(summary) = visible_saved_summary(Cow::Borrowed(summary), show_secondary) {
                return Ok(Some(Arc::new(summary.into_owned())));
            }
            if done_steps(st).next().is_none() || !d.is_dir() {
                return Ok(None);
            }
            return Ok(self.collect(sample, d).map(Arc::new));
        }
        if done_steps(st).next().is_none() || !d.is_dir() {
            return Ok(None);
        }
        SavedSummary::read(d, &self.root)
            .as_ref()
            .map_or(Ok(None), SavedSummary::parse)
            .map(|saved| {
                saved
                    .and_then(|summary| visible_saved_summary(Cow::Owned(summary), show_secondary))
                    .map(Cow::into_owned)
                    .or_else(|| self.collect(sample, d))
                    .map(Arc::new)
            })
            .map_err(|_| SummaryError::Cutoff)
    }

    /// `og summary collect` of the folder, in this process; `None` (and a
    /// line on stderr) when it cannot be read.
    fn collect(&self, sample: &str, d: &Path) -> Option<Value> {
        use og_summary::collect::{Group, Input, group_c, post};
        let input = Input {
            sample: sample.to_owned(),
            sample_dir: d.to_string_lossy().into_owned(),
            declared_sex: None,
            assets: self.cfg.repo_assets.to_string_lossy().into_owned(),
            group: Group::All,
            tables: bin_tables(group_c::util::default_tables(), &self.cfg.repo_assets),
        };
        summary_or_none(sample, || post::collect_within(&input))
    }

    /// The saved summary's overview and its time. The content hash keys the
    /// cache, which is not used while the check holds a family: the saved
    /// summary does not say so.
    pub fn overview(&self, d: &Path) -> (Overview, Option<f64>) {
        let show_secondary = secondary_findings_enabled(d);
        let gate = crate::family::refused_families(&self.root);
        match self.publication(d) {
            Ok(Some(publication)) => {
                let summary = publication.value("summary").and_then(|summary| {
                    visible_saved_summary(Cow::Borrowed(summary), show_secondary)
                });
                let summary = summary.map(|mut summary| {
                    crate::family::hold_refused(&gate, d, summary.to_mut());
                    summary
                });
                let value = self
                    .cfg
                    .results
                    .as_ref()
                    .and_then(|fns| (fns.overview)(summary.as_deref()?).ok());
                let modified = summary.and_then(|_| pycompat::mtime::mtime(d.join(SNAPSHOT)).ok());
                return (value, modified);
            }
            Err(_) => return (None, None),
            Ok(None) => {}
        }
        let saved = SavedSummary::read(d, &self.root);
        self.saved_overview(d, saved.as_ref(), &gate)
    }

    fn saved_overview(
        &self,
        d: &Path,
        saved: Option<&SavedSummary>,
        gate: &og_pedigree::gate::Gate,
    ) -> (Overview, Option<f64>) {
        let Some(saved) = saved else {
            return (None, None);
        };
        let p = d.join("summary.json");
        if !inside(&p, &self.root) {
            return (None, None);
        }
        let Some(fns) = &self.cfg.results else {
            return (None, saved.modified);
        };
        let show_secondary = secondary_findings_enabled(d);
        let cached = show_secondary && !gate.holds_any();
        if cached
            && let Some((digest, value)) = lock(&self.attention_cache).get(&p)
            && *digest == saved.digest
        {
            return (Some(value.clone()), saved.modified);
        }
        if let Ok(Some(summary)) = saved.parse()
            && let Some(mut summary) = visible_saved_summary(Cow::Owned(summary), show_secondary)
            && let Ok(value) = {
                crate::family::hold_refused(gate, d, summary.to_mut());
                (fns.overview)(&summary)
            }
        {
            // The check can have started again meanwhile: what it holds is not kept.
            if cached && !gate.again().holds_any() {
                lock(&self.attention_cache).insert(p, (saved.digest, value.clone()));
            }
            return (Some(value), saved.modified);
        }
        (None, saved.modified)
    }

    /// The count of cards worth a look, from `<run>/summary.json` alone.
    pub fn attention(&self, d: &Path) -> (Option<Value>, Option<f64>) {
        let (o, mtime) = self.overview(d);
        (o.and_then(|o| get(&o, "attention").cloned()), mtime)
    }

    /// Whether `name`'s pages treat it as a child, over every family there is
    /// now (or `families`), also one that the site does not list.
    pub fn child(&self, name: &str, families: Option<&Families>) -> bool {
        match families {
            Some(f) => f.child(name),
            None => known_families(&self.root).child(name),
        }
    }

    /// The overview of the same publication used for results.json.
    fn summary_overview(&self, name: &str, d: &Path, st: &State<'_>) -> Overview {
        let fns = self.cfg.results.as_ref()?;
        let summary = self.summary(name, d, st)?;
        (fns.overview)(&summary).ok()
    }

    /// Whether `name`'s own page keeps its report closed: a child whose
    /// results hold a result to act on, counted from the summary its
    /// results.json reads (summary.json while that has none).
    pub fn gated(&self, name: &str, d: &Path, st: &State<'_>, families: Option<&Families>) -> bool {
        if !self.child(name, families) {
            return false;
        }
        let o = self
            .summary_overview(name, d, st)
            .or_else(|| self.overview(d).0);
        has_act(o.as_ref())
    }

    /// `/runs.json`: each run's progress, and the families with their
    /// members, for the home page, and who is a child, as their own pages
    /// decide it. No result beyond the attention count,
    /// the counts by level, the titles of the first findings and the lead;
    /// no path.
    pub fn runs_index(&self) -> Value {
        let (runs, families) = self.listed();
        let keep: BTreeSet<PathBuf> = runs
            .values()
            .map(|r| r.folder(&self.root).join("summary.json"))
            .collect();
        lock(&self.attention_cache).retain(|k, _| keep.contains(k));
        let mut people = Vec::new();
        let mut fams = Vec::new();
        for (name, r) in &runs {
            let url = format!("/runs/{name}/");
            if r.is_family() {
                fams.push(obj([
                    ("name", s(name)),
                    ("url", Value::Str(url)),
                    ("members", Value::Array(r.members.clone())),
                    ("unreadable", Value::Bool(r.unreadable)),
                ]));
                continue;
            }
            let d = r.folder(&self.root);
            let (st, events) = self.base_state(r);
            let v = self.base_json(&st, events.len());
            let planned: Vec<_> = st
                .steps
                .iter()
                .filter(|x| x.state.as_str() != "not planned")
                .collect();
            let count = |w: &str| planned.iter().filter(|x| x.state.as_str() == w).count() as i128;
            let run_v = get(&v, "run").cloned().unwrap_or(Value::Null);
            let field = |k: &str| get(&run_v, k).cloned().unwrap_or(Value::Null);
            let mut item = Obj::new();
            item.insert("name".into(), s(name));
            item.insert("kind".into(), s(&r.kind));
            item.insert("url".into(), Value::Str(url));
            let child = self.child(name, Some(&families));
            item.insert("child".into(), Value::Bool(child));
            item.insert("state".into(), field("state"));
            item.insert("started_utc".into(), field("started_utc"));
            item.insert("last_heard_utc".into(), field("last_heard_utc"));
            item.insert("finished_utc".into(), field("finished_utc"));
            item.insert("declared_sex".into(), field("declared_sex"));
            item.insert("planned".into(), Value::Int(planned.len() as i128));
            item.insert("done".into(), Value::Int(count("done")));
            item.insert("running".into(), Value::Int(count("running")));
            item.insert("failed".into(), Value::Int(count("failed")));
            let (mut o, mtime) = self.overview(&d);

            // A child's results to act on decide whether its own page is
            // closed: when the summary its results.json reads, or the
            // overview above, has one, that summary's overview replaces it,
            // so the home page closes the child exactly when its page does.
            if child {
                let so = self.summary_overview(name, &d, &st);
                if so.is_some() && (has_act(so.as_ref()) || has_act(o.as_ref())) {
                    o = so;
                }
            }
            item.insert(
                "attention".into(),
                o.as_ref()
                    .and_then(|x| get(x, "attention").cloned())
                    .unwrap_or(Value::Null),
            );
            item.insert("results".into(), Value::Bool(mtime.is_some()));
            if let Some(o) = &o {
                for k in ["levels", "top", "lead", "lead_closed"] {
                    item.insert(k.into(), get(o, k).cloned().unwrap_or(Value::Null));
                }
                if let Some(count) = get(o, "act_gate_count") {
                    item.insert("act_gate_count".into(), count.clone());
                }
                item.insert(
                    "screened".into(),
                    get(o, "screened").cloned().unwrap_or(Value::Bool(false)),
                );
                if let Some(count) = get(o, "follow_up") {
                    item.insert("follow_up".into(), count.clone());
                }
            }
            people.push(Value::Object(item));
        }
        obj([
            ("runs", Value::Array(people)),
            ("families", Value::Array(fams)),
        ])
    }
}

/// Whether an overview counts a result to act on.
pub fn has_act(o: Option<&Value>) -> bool {
    o.and_then(|o| get(o, "act_gate_count").or_else(|| get(get(o, "levels")?, "act")))
        .is_some_and(truthy)
}

/// The folder of the `bin/` tables the summary reads: og-summary's own
/// choice (`OG_BIN_TABLES`, else the checkout the binary sits in), else the
/// `bin/` beside the site's `assets/`. An og built outside a checkout would
/// otherwise read `bin/` under the current folder and fail the repeat
/// expansion headline.
fn bin_tables(default: String, repo_assets: &Path) -> String {
    if Path::new(&default).join("hla_alleles.tsv").is_file() {
        return default;
    }
    match repo_assets.parent().map(|r| r.join("bin")) {
        Some(b) if b.join("hla_alleles.tsv").is_file() => b.to_string_lossy().into_owned(),
        _ => default,
    }
}

/// The summary `read` gives, or `None` and a line on stderr when it fails
/// or panics on this thread, so one folder never ends og live serve. og's
/// main installs og_render::chapters::abort_outside_guarded, which aborts
/// on a panic outside og_render::chapters::guarded before a bare
/// catch_unwind could catch it, so the read runs inside `guarded`. A panic
/// on a thread the collector spawns (the sample VCF's reader) still ends og
/// by design: og_summary::collect::group_c::read_all says why.
fn summary_or_none(sample: &str, read: impl FnOnce() -> Result<Value, String>) -> Option<Value> {
    match og_render::chapters::guarded(|| read().map_err(Malformed)) {
        Ok(v) => Some(v),
        Err(_) => {
            eprintln!("og live serve: summary of {sample} not read");
            None
        }
    }
}

pub(crate) fn secondary_findings_enabled(dir: &Path) -> bool {
    og_summary::collect::secondary_findings_enabled_within(dir).unwrap_or(false)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A state in an events file of an earlier version is sent in the fixed
    /// words too; one that is not text is not sent.
    #[test]
    fn a_step_message_gives_its_state_in_fixed_words() {
        let lines = [
            r#"{"event": "pgp_step", "step": "39", "state": "skipped (waiting: Planted-Aunt has no gVCF)"}"#,
            r#"{"event": "pgp_step", "step": "06", "state": "started"}"#,
            r#"{"event": "pgp_step", "step": "06", "state": ["Planted-Aunt"]}"#,
        ];
        let sent = messages(&files::events_from_lines(lines), &[], 0);
        let states: Vec<_> = sent.iter().map(|(_, p)| get(p, "state").cloned()).collect();
        let text = |t: &str| Some(Value::Str(t.to_owned()));
        assert_eq!(
            states,
            [
                text("skipped (waiting for results from the family)"),
                text("started"),
                None
            ]
        );
    }

    /// In the child process only (see the test below): installs og's panic
    /// hook, then reads a summary whose collector panics.
    const PANIC_CHILD: &str = "OG_TEST_LIVE_COLLECT_PANIC_CHILD";

    #[test]
    fn collect_panic_child_entry() {
        if std::env::var_os(PANIC_CHILD).is_none() {
            return;
        }
        og_render::chapters::abort_outside_guarded();
        let got = summary_or_none("S1", || panic!("planted in the collector"));
        assert!(got.is_none());
        println!("the server is still up");
        std::process::exit(0);
    }

    #[test]
    fn a_collector_panic_under_og_s_panic_hook_reads_as_not_read() {
        let out = std::process::Command::new(std::env::current_exe().expect("the test binary"))
            .args([
                "state::tests::collect_panic_child_entry",
                "--exact",
                "--nocapture",
                "--test-threads=1",
            ])
            .env(PANIC_CHILD, "1")
            .output()
            .expect("the child runs");
        let so = String::from_utf8_lossy(&out.stdout);
        let se = String::from_utf8_lossy(&out.stderr);
        assert!(se.contains("planted in the collector"), "{so}\n{se}");
        assert!(
            out.status.success() && so.contains("the server is still up"),
            "a panic in the collector must not end og live serve: {:?}\n{so}\n{se}",
            out.status
        );
        assert!(
            se.contains("og live serve: summary of S1 not read"),
            "{so}\n{se}"
        );
    }

    #[test]
    fn a_collector_error_reads_as_not_read() {
        assert_eq!(summary_or_none("S1", || Err("no folder".into())), None);
        let v = Value::Str("x".into());
        assert_eq!(summary_or_none("S1", || Ok(v.clone())), Some(v));
    }

    #[test]
    fn the_bin_tables_fall_back_to_the_checkout_of_the_assets() {
        let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let got = bin_tables("bin-nowhere".into(), &repo.join("assets"));
        assert!(
            Path::new(&got)
                .join("str_intermediate_ranges.tsv")
                .is_file(),
            "{got}"
        );
        let mine = repo.join("bin").to_string_lossy().into_owned();
        assert_eq!(bin_tables(mine.clone(), Path::new("/nowhere/assets")), mine);
        assert_eq!(
            bin_tables("bin-nowhere".into(), Path::new("/nowhere/assets")),
            "bin-nowhere"
        );
    }

    fn ev(name: &str) -> Value {
        obj([("event", s(name))])
    }

    #[test]
    fn the_newest_run() {
        let done = [ev("started"), ev("pgp_run_finished")];
        assert!(run_finished(&done));
        let rerun = [ev("started"), ev("pgp_run_finished"), ev("pgp_step")];
        assert!(!run_finished(&rerun) && !run_finished(&[]));
        assert_eq!(current_run(&rerun), &rerun[2..]);
        let bare = [
            ev("started"),
            ev("completed"),
            ev("started"),
            ev("process_started"),
        ];
        assert_eq!(current_run(&bare), &bare[2..]);
        assert_eq!(current_run(&done), &done[..]);
    }

    #[test]
    fn task_names() {
        let t = |n: &str| task_name(n);
        assert_eq!(
            t("SV:MANTA (s1)"),
            (Some("MANTA".into()), Some("s1".into()))
        );
        assert_eq!(
            t("  A:B:CLINVAR_SCREEN  "),
            (Some("CLINVAR_SCREEN".into()), None)
        );
        assert_eq!(t("ROH(x y)"), (Some("ROH".into()), Some("x y".into())));
        assert_eq!(t("a b"), (None, None));
        assert_eq!(t("A:"), (Some(String::new()), None));
        assert_eq!(t(""), (None, None));
        assert_eq!(t("P (a) (b)"), (Some("P".into()), Some("a) (b".into())));
    }

    #[test]
    fn utc_times() {
        assert_eq!(utc_seconds("1970-01-01T00:01:00Z"), Some(60.0));
        assert_eq!(
            utc_seconds("2026-01-02T10:07:00.123"),
            utc_seconds("2026-01-02T10:07:00")
        );
        assert_eq!(utc_seconds("2026-01-02 10:07:00"), None);
        assert_eq!(utc_seconds(""), None);
    }

    /// The carrier headline of a summary whose carrier section is `data`.
    fn carrier_headline(data: &str) -> (String, &'static str) {
        let sec = format!(r#"{{"state": "ok", "title": "Carrier list", "data": {data}}}"#);
        let summary = og_render::model::Summary::parse(&format!(
            r#"{{"databases": {{}}, "sections": {{"carrier": {sec}}}}}"#
        ))
        .unwrap();
        let raw = pycompat::json::loads(&sec).unwrap();
        headline("carrier", Some(&raw), &summary).unwrap()
    }

    #[test]
    fn a_carrier_list_of_only_hom_or_hemizygous_rows_asks_for_attention() {
        // A man with only a hemizygous GLA row: no carrier, but no unchanged
        // copy either, so the headline asks for attention as the Python
        // server's did (bin/owngenome_live.py, _h_carrier).
        let gla = r#"{"gene": "GLA", "condition": "Fabry disease", "inheritance": "XL",
            "variant": "chrX:101398000 C>T", "genotype": "hemizygous", "zygosity": "hemizygous",
            "significance": "Pathogenic", "gq": 50, "dp": 30, "low_confidence": false}"#;
        let only = carrier_headline(&format!(
            r#"{{"genes_on_list": 3, "carriers": [], "hom_or_hemizygous": [{gla}], "set_aside": []}}"#
        ));
        assert_eq!(only.1, "attention", "{}", only.0);
        assert!(
            only.0.contains(
                "1 result(s) with no unchanged copy (not a carrier pattern), 0 carrier finding(s)"
            ),
            "{}",
            only.0
        );
        let none = carrier_headline(
            r#"{"genes_on_list": 3, "carriers": [], "hom_or_hemizygous": [], "set_aside": []}"#,
        );
        assert_eq!(none.1, "info", "{}", none.0);
        // A summary written before the list existed reads as before.
        let old = carrier_headline(r#"{"genes_on_list": 3, "carriers": [], "set_aside": []}"#);
        assert_eq!(old.1, "info", "{}", old.0);
    }

    /// The ClinVar headline of a summary whose ClinVar section is `data`.
    fn clinvar_headline(data: &str) -> (String, &'static str) {
        let sec = format!(r#"{{"state": "ok", "title": "ClinVar screen", "data": {data}}}"#);
        let summary = og_render::model::Summary::parse(&format!(
            r#"{{"databases": {{}}, "sections": {{"clinvar": {sec}}}}}"#
        ))
        .unwrap();
        let raw = pycompat::json::loads(&sec).unwrap();
        headline("clinvar", Some(&raw), &summary).unwrap()
    }

    #[test]
    fn a_clinvar_headline_names_the_calls_held_out_of_the_count() {
        // Two array calls held for confirmation and one call below the
        // GQ/DP floor: none is in the confident count, all three are P/LP.
        let hit = |extra: &str| {
            format!(
                r#"{{"gene": "GENEA", "variant": "chr1:100 C>T", "significance": "Pathogenic",
                "low_confidence": true{extra}}}"#
            )
        };
        let held = hit(r#", "call_evidence": "array call""#);
        let low = hit(r#", "gq": 12, "dp": 4"#);
        let data = format!(
            r#"{{"count": 0, "low_confidence": 3, "call_floor": {{"GQ": 30, "DP": 10}},
            "hits": [{held}, {held}, {low}]}}"#
        );
        let (text, tone) = clinvar_headline(&data);
        assert!(
            text.starts_with("Pathogenic/Likely Pathogenic hits: 0. "),
            "{text}"
        );
        assert!(
            text.contains("3 more need confirmation or fall below the call floor."),
            "{text}"
        );
        assert!(text.contains(og_render::notes::CLINVAR_FREQ_NOTE), "{text}");
        assert_eq!(tone, "attention", "{text}");
        // Only calls below the floor, none held: the saved total counts.
        let (one, tone) = clinvar_headline(&format!(
            r#"{{"count": 0, "low_confidence": 1, "hits": [{low}]}}"#
        ));
        assert!(
            one.contains("1 more needs confirmation or falls below the call floor."),
            "{one}"
        );
        assert_eq!(tone, "attention", "{one}");
        // No hit held or below the floor: neutral, as before.
        let (none, tone) = clinvar_headline(r#"{"count": 0, "low_confidence": 0, "hits": []}"#);
        assert!(!none.contains("more need"), "{none}");
        assert_eq!(tone, "info", "{none}");
        // A summary written before low_confidence existed reads as before.
        let (old, tone) = clinvar_headline(r#"{"count": 0, "hits": []}"#);
        assert_eq!(
            old,
            format!(
                "Pathogenic/Likely Pathogenic hits: 0. {}",
                og_render::notes::CLINVAR_FREQ_NOTE
            )
        );
        assert_eq!(tone, "info");
    }

    #[test]
    fn a_saved_x_linked_dominant_row_in_carriers_is_not_counted_in_the_headline() {
        // A summary written before `x_dominant_het` holds the heterozygous
        // PHEX call in `carriers`: the headline counts it apart.
        let phex = r#"{"gene": "PHEX", "condition": "Hypophosphatemic rickets", "inheritance": "XLD",
            "variant": "chrX:22100000 A>T", "genotype": "het", "significance": "Pathogenic",
            "gq": 50, "dp": 30, "low_confidence": false}"#;
        let h = carrier_headline(&format!(
            r#"{{"genes_on_list": 3, "carriers": [{phex}], "hom_or_hemizygous": [], "set_aside": []}}"#
        ));
        assert_eq!(h.1, "attention", "{}", h.0);
        assert!(
            h.0.contains("0 finding(s), 1 in an X-linked dominant gene"),
            "{}",
            h.0
        );
    }

    #[test]
    fn a_note_joined_as_two_sentences() {
        let l = |a: &[&str]| a.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();
        assert_eq!(with_note(&l(&["A", "N."]), "N.").unwrap(), "A. N.");
        assert_eq!(with_note(&l(&["A.", "N."]), "N.").unwrap(), "A. N.");
        assert_eq!(with_note(&l(&["A", "B"]), "N.").unwrap(), "A");
        assert_eq!(with_note(&[], "N."), None);
    }

    /// The live step headline for AnnotSV comes from the report's line: an
    /// absent classification reads unavailable, never "Class 4-5 SVs: 0".
    #[test]
    fn an_absent_annotsv_classification_heads_as_unavailable() {
        let sm = Summary::parse(
            r#"{"sections": {"annotsv": {"state": "ok", "data": {"count": null, "consensus": null, "rows": [], "downgraded": [],
            "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0,
            "annotsv_status": "unavailable", "input_svs": 12, "unannotated_svs": 12,
            "unavailable": "AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more"}}}}"#,
        )
        .unwrap();
        let (text, attention) = line_of("annotsv", &sm).unwrap().unwrap();
        assert_eq!(
            text.as_deref(),
            Some(
                "Class 4-5 SVs: unavailable (AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more)"
            )
        );
        assert!(!attention);
    }

    /// A summary saved before the collector kept AnnotSV's status (the
    /// AnnotSV data of origin/main's saved all-nf summary) cannot tell no
    /// class 4-5 SV from no classification: its headline reads unavailable,
    /// never "Class 4-5 SVs: 0". The same zero with AnnotSV's status that it
    /// classified every SV is a plain 0.
    #[test]
    fn a_saved_annotsv_zero_without_a_status_heads_as_unavailable() {
        let sm = Summary::parse(
            r#"{"sections": {"annotsv": {"state": "ok", "data": {"count": 0, "rows": [], "downgraded": [],
            "consensus": "sv_merged/S_sv_consensus.vcf.gz", "consensus_note": null,
            "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0}}}}"#,
        )
        .unwrap();
        let (text, attention) = line_of("annotsv", &sm).unwrap().unwrap();
        assert_eq!(
            text.unwrap(),
            format!(
                "Class 4-5 SVs: unavailable ({})",
                og_summary::collect::group_c::SAVED_WITHOUT_STATUS
            )
        );
        assert!(!attention);
        // control
        let (text, _) = annotsv_headline(0, 3, 0, 3);
        assert_eq!(text, format!("Class 4-5 SVs: 0. {ZERO_NOTE}"));
    }

    const ZERO_NOTE: &str = "This does not rule out a disease-causing deletion or duplication.";

    /// A table in doubt that also reads an old file: the headline says
    /// "from an earlier run" once.
    #[test]
    fn a_headline_says_an_earlier_run_once() {
        let head = |note: &str| {
            let sm = Summary::parse(&format!(
                r#"{{"sections": {{"annotsv": {{"state": "ok", "older_files": [{{"file": "F"}}],
                "data": {{"count": 1, "consensus": "c.vcf.gz", "rows": [], "downgraded": [], "single_caller": 0,
                "exon_edge": 0, "exon_edge_checked": true, "common": 0, "annotsv_status": "classified",
                "input_svs": 1, "unannotated_svs": 0, "classified_svs": 1{note}}}}}}}}}"#
            ))
            .unwrap();
            let sections = sm.get("sections").unwrap();
            headline("annotsv", get(sections, "annotsv"), &sm).unwrap()
        };
        for note in [
            "",
            r#", "table_note": "T, so it may be from an earlier run""#,
        ] {
            let (text, tone) = head(note);
            assert_eq!(text.matches("earlier run").count(), 1, "{text}");
            assert_eq!(tone, "attention");
        }
    }

    /// The AnnotSV headline of a summary with `count` and the status counts.
    fn annotsv_headline(count: u32, input: u32, left: u32, classified: u32) -> (String, bool) {
        let sm = Summary::parse(&format!(
            r#"{{"sections": {{"annotsv": {{"state": "ok", "data": {{"count": {count}, "consensus": "c.vcf.gz",
            "rows": [], "downgraded": [], "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true,
            "common": 0, "annotsv_status": "classified", "input_svs": {input}, "unannotated_svs": {left},
            "classified_svs": {classified}}}}}}}}}"#
        ))
        .unwrap();
        let (text, attention) = line_of("annotsv", &sm).unwrap().unwrap();
        (text.unwrap(), attention)
    }

    /// A mixed run, 2 of 5 SVs classified and none in class 4 or 5: the
    /// headline says the other 3 have no class, in its first sentence, so
    /// the wire shows it too. A fully classified zero stays a plain 0.
    #[test]
    fn a_mixed_annotsv_zero_heads_with_the_svs_without_a_class() {
        let (text, attention) = annotsv_headline(0, 5, 1, 2);
        assert_eq!(
            text,
            format!(
                "Class 4-5 SVs: 0; AnnotSV gave no class to 3 of 5 SVs (2 annotated without a \
                 class, 1 unannotated): not in this count. {ZERO_NOTE}"
            )
        );
        assert!(!attention);
        // control: every SV classified
        let (text, _) = annotsv_headline(0, 5, 0, 5);
        assert_eq!(text, format!("Class 4-5 SVs: 0. {ZERO_NOTE}"));
    }
}
