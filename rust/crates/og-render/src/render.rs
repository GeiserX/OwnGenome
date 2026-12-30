//! `og report render`: the text and HTML reports of one run, and the files
//! written beside them (summary.json, the search index, the charts).
//!
//! ```text
//! og report render (--summary IN.json (--sample-dir DIR [--json OUT.json] [--results-root ROOT] | --detached)
//!                   | --sample S --sample-dir DIR [--json OUT.json]
//!                   [--declared-sex SEX] [--assets DIR] [--run-id ID])
//!                  [-o REPORT.txt] [-o REPORT.html]
//!                  [--search-index INDEX.json] [--charts-json CHARTS.json]
//! ```
//!
//! With `--summary` it renders that summary, and the caller says what the
//! summary is: `--sample-dir DIR` for a summary of the sample in DIR, which
//! must still match DIR's secondary-findings setting (exit 3 when it does
//! not, so the caller collects again), or `--detached` for a saved export or
//! fixture, rendered as it is. og never guesses the sample from where the
//! summary sits; with neither it exits 2. A couple screen and a ranking of
//! step 48 that the relationship check (step 38) holds back for DIR's sample
//! are left out of every file written here, and `--json` writes the summary
//! without them. While one is held, both are left out, those of any family,
//! and a line in the HTML report says so: the live site opens it then. The family folders are those beside DIR, or those under
//! `--results-root` when DIR is a copy somewhere else. A `--detached` one is shown as it is. Without `--summary` it collects the
//! summary of the sample folder first (`og summary collect`) and keeps it in
//! `--json` (default `DIR/summary.json`). `-o` writes the text report for a
//! `.txt` name and the HTML report for `.html`; it repeats. The HTML report
//! closes with every gene and rsID the results name, from the search index
//! `og report index` builds; `--sample-dir` adds the gene columns of the
//! step 23 and 31 tables to it. `--search-index` also writes that index, and
//! `--charts-json` the charts the HTML report embeds (`og report charts`).
//! Each file is written under a temporary name and renamed into place.
//!
//! A section that cannot be written (its data has a shape the report does
//! not read, or its writer stops on an internal error) says so in its place
//! in both reports, and the rest of the report is still written: one
//! warning on stderr counts those parts and names them, and the exit code
//! stays 0. A search index or charts that cannot be made are written empty
//! and named in that warning. The last line on stdout counts the summary's
//! sections by state.

use std::io::Write;

use pycompat::json::{Dump, Value, dumps};

use crate::chapters::{Failed, WriterFn, guarded, writer};
use crate::model::{Summary, py};
use crate::{charts, html, index, text};

const USAGE: &str = "usage: og report render (--summary IN.json (--sample-dir SAMPLE_DIR [--json OUT.json] [--results-root ROOT] | --detached) | --sample SAMPLE --sample-dir SAMPLE_DIR \
[--json OUT.json] [--declared-sex SEX] [--assets ASSETS] [--run-id ID]) [-o REPORT.txt] [-o REPORT.html] \
[--search-index INDEX.json] [--charts-json CHARTS.json]";

const NEEDS_SAMPLE_OR_DETACHED: &str = "og report render --summary needs one of: --sample-dir DIR \
(the summary belongs to the sample in DIR; og checks it still matches that sample's secondary-findings setting) \
or --detached (a saved export or fixture, rendered as it is with no sample check)";

#[derive(Debug, Default)]
struct Args {
    summary: Option<String>,
    detached: bool,
    sample: Option<String>,
    sample_dir: Option<String>,
    json: Option<String>,
    results_root: Option<String>,
    declared_sex: Option<String>,
    run_id: Option<String>,
    assets: Option<String>,
    out: Vec<String>,
    search_index: Option<String>,
    charts_json: Option<String>,
}

/// Reads the arguments, or says why they are wrong.
fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let (name, inline) = match arg.split_once('=') {
            Some((n, v)) if n.starts_with("--") => (n, Some(v.to_owned())),
            _ if arg.starts_with("-o") && arg.len() > 2 && !arg.starts_with("--") => {
                ("-o", Some(arg[2..].to_owned()))
            }
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            inline
                .clone()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("argument {name}: expected one argument"))
        };
        match name {
            "--summary" => a.summary = Some(value()?),
            "--detached" if inline.is_none() => a.detached = true,
            "--detached" => return Err("argument --detached: takes no value".to_owned()),
            "--sample" => a.sample = Some(value()?),
            "--sample-dir" => a.sample_dir = Some(value()?),
            "--json" => a.json = Some(value()?),
            "--results-root" => a.results_root = Some(value()?),
            "--declared-sex" => a.declared_sex = Some(value()?),
            "--run-id" => a.run_id = Some(value()?),
            "--assets" => a.assets = Some(value()?),
            "-o" | "--out" => a.out.push(value()?),
            "--search-index" => a.search_index = Some(value()?),
            "--charts-json" => a.charts_json = Some(value()?),
            n => return Err(format!("unrecognized arguments: {n}")),
        }
    }
    for o in &a.out {
        if !(o.ends_with(".txt") || o.ends_with(".html")) {
            return Err(format!("-o {o}: the name must end in .txt or .html"));
        }
    }
    if a.summary.is_some() {
        match (a.sample_dir.is_some(), a.detached) {
            (true, true) => return Err("give --sample-dir or --detached, not both".to_owned()),
            (false, false) => return Err(NEEDS_SAMPLE_OR_DETACHED.to_owned()),
            _ => {}
        }
        if a.detached && (a.json.is_some() || a.results_root.is_some()) {
            return Err(
                "--json and --results-root go with --sample-dir, not with --detached".to_owned(),
            );
        }
    } else if a.detached {
        return Err("--detached goes with --summary".to_owned());
    } else if a.results_root.is_some() {
        // og summary collect asks the families beside the sample's folder.
        return Err("--results-root goes with --summary".to_owned());
    }
    if a.summary.is_none() && (a.sample.is_none() || a.sample_dir.is_none()) {
        return Err("give --summary, or --sample and --sample-dir".to_owned());
    }
    Ok(a)
}

/// `Sections: missing 28, ok 20`: the sections counted by state, by name.
/// The reports and side files are written by then and this line is a log,
/// so it never fails: a section with no state to read (not an object)
/// counts as unreadable, and sections that are not an object say so. `og
/// report charts` ends with the same line.
pub(crate) fn state_counts(s: &Summary) -> String {
    let mut counts: Vec<(String, usize)> = Vec::new();
    let Some(Value::Object(secs)) = s.get("sections") else {
        return "Sections: none readable (summary.sections is not an object)".to_owned();
    };
    for (key, sec) in secs {
        let state = crate::model::need(sec, "state", &format!("sections.{key}"))
            .and_then(py)
            .unwrap_or_else(|_| "unreadable".to_owned());
        match counts.iter_mut().find(|(k, _)| *k == state) {
            Some((_, n)) => *n += 1,
            None => counts.push((state, 1)),
        }
    }
    counts.sort();
    let parts: Vec<String> = counts.iter().map(|(k, n)| format!("{k} {n}")).collect();
    format!("Sections: {}", parts.join(", "))
}

/// A JSON value as the reports' side files hold it: one-space indent and a
/// closing newline.
fn json_text(v: &Value) -> Result<String, String> {
    let opts = Dump {
        indent: Some(1),
        ..Dump::default()
    };
    dumps(v, &opts)
        .map(|b| b + "\n")
        .map_err(|e| format!("{e:?}"))
}

/// Collects the summary of the sample folder with `og summary collect`,
/// keeps it in `dest` and returns its text.
fn collect(a: &Args, dest: &str, err: &mut dyn Write) -> Result<String, String> {
    let sample = a.sample.clone().unwrap_or_default();
    let mut argv = vec![
        "--sample".to_owned(),
        sample.clone(),
        "--sample-dir".to_owned(),
        a.sample_dir.clone().unwrap_or_default(),
        "--out".to_owned(),
        dest.to_owned(),
    ];
    if let Some(assets) = &a.assets {
        argv.extend(["--assets".to_owned(), assets.clone()]);
    }
    // An empty sex (a samplesheet row without one) is no sex.
    if let Some(sex) = a.declared_sex.as_ref().filter(|s| !s.is_empty()) {
        argv.extend(["--declared-sex".to_owned(), sex.clone()]);
    }
    if let Some(run_id) = &a.run_id {
        argv.extend(["--run-id".to_owned(), run_id.clone()]);
    }
    let rc = og_summary::collect::cli(&argv, &mut std::io::sink(), &mut &mut *err);
    if rc != 0 {
        return Err(format!(
            "ERROR: og summary collect wrote no summary of {sample} (exit {rc})"
        ));
    }
    std::fs::read_to_string(dest).map_err(|e| format!("{dest}: {e}"))
}

/// The search index with no term, for a run whose index cannot be built:
/// `og report index`'s frame, with the summary's sample and date.
fn empty_index(root: &Value) -> Value {
    let field = |k: &str| match root {
        Value::Object(o) => o.get(k).cloned().unwrap_or(Value::Null),
        _ => Value::Null,
    };
    let mut m = indexmap::IndexMap::new();
    m.insert(
        "schema_version".to_owned(),
        Value::Int(index::SCHEMA_VERSION),
    );
    m.insert("sample".to_owned(), field("sample"));
    m.insert("generated_utc".to_owned(), field("generated_utc"));
    m.insert("terms".to_owned(), Value::Object(indexmap::IndexMap::new()));
    og_summary::secondary_findings::mark_filtered_sidecar(&mut m, root);
    og_summary::pgx_holds::mark_guarded_sidecar(&mut m);
    Value::Object(m)
}

/// `og report render ARGS` without the live closable findings: the tests'
/// entry point. og itself runs [`cli_with_spans`].
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    cli_using(args, out, err, writer)
}

/// Run the report command with the live results producer's closable findings.
pub fn cli_with_spans(
    args: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
    closable: fn(&Value) -> Vec<index::Closable>,
) -> u8 {
    render(args, out, err, writer, closable)
}

/// `og report render ARGS` with the section writers of `writers` and no
/// live closable findings (a test plants a fault through them).
pub fn cli_using(
    args: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
    writers: WriterFn,
) -> u8 {
    render(args, out, err, writers, |_| Vec::new())
}

fn render(
    args: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
    writers: WriterFn,
    closable: fn(&Value) -> Vec<index::Closable>,
) -> u8 {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        let _ = writeln!(out, "{USAGE}");
        return 0;
    }
    let a = match parse(args) {
        Ok(a) => a,
        Err(why) => {
            let _ = writeln!(err, "{USAGE}\nog report render: error: {why}");
            return 2;
        }
    };
    let fail = |err: &mut dyn Write, why: String| {
        let _ = writeln!(err, "og report render: {why}");
        1
    };
    // A mistyped or empty --sample-dir would read as a sample with the
    // default setting, so a summary is never checked against it. The test is
    // og summary collect's: a folder whose entries can be listed.
    if a.summary.is_some()
        && let Some(dir) = a.sample_dir.as_deref()
        && !(std::fs::metadata(dir).is_ok_and(|m| m.is_dir()) && std::fs::read_dir(dir).is_ok())
    {
        let _ = writeln!(
            err,
            "og report render: --sample-dir '{dir}' is not a readable folder; give the sample's \
             folder, or --detached for a saved export"
        );
        return 2;
    }
    // One that is not there would have no family in it, and hold nothing.
    if let Some(root) = a.results_root.as_deref()
        && std::fs::read_dir(root).is_err()
    {
        let _ = writeln!(
            err,
            "og report render: --results-root '{root}' is not a readable folder; give the folder of \
             all results"
        );
        return 2;
    }
    let (path, body) = match &a.summary {
        Some(p) => (
            p.clone(),
            std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}")),
        ),
        None => {
            let dest = a.json.clone().unwrap_or_else(|| {
                std::path::Path::new(a.sample_dir.as_deref().unwrap_or_default())
                    .join("summary.json")
                    .display()
                    .to_string()
            });
            let body = collect(&a, &dest, err);
            (dest, body)
        }
    };
    let body = match body {
        Ok(b) => b,
        Err(why) if why.starts_with("ERROR: ") => {
            let _ = writeln!(err, "{why}");
            return 1;
        }
        Err(why) => return fail(err, why),
    };
    let mut s = match Summary::parse(&body) {
        Ok(s) => s,
        Err(why) => return fail(err, format!("{path}: {why}")),
    };
    if a.summary.is_some() {
        // A summary of the sample in --sample-dir must match its setting;
        // a detached one is rendered as its own record.
        if let Some(dir) = a.sample_dir.as_deref() {
            match setting_differs(&path, std::path::Path::new(dir), s.root()) {
                Ok(None) => {}
                Ok(Some(why)) => {
                    let _ = writeln!(err, "og report render: {why}");
                    return 3;
                }
                Err(why) => return fail(err, why),
            }
            if og_summary::secondary_findings::filtered(s.root()) {
                og_summary::collect::group_c::prune_saved_annotsv(s.root_mut());
            }
        }
    } else if let Err(why) = apply_visibility(&path, a.sample_dir.as_deref(), s.root_mut()) {
        return fail(err, why);
    }
    let mut no_family = false;
    if let Some(dir) = a.sample_dir.as_ref().filter(|_| !a.detached) {
        use og_summary::collect::family_hold::{Gate, hold_for_report};
        let gate = match &a.results_root {
            Some(root) => Gate::read(root.as_ref()),
            None => Gate::around(dir.as_ref()),
        };
        no_family = hold_for_report(gate, dir.as_ref(), s.root_mut());
        if a.summary.is_some()
            && let Some(dest) = &a.json
            && let Err(why) = json_text(s.root())
                .and_then(|b| og_io::write_atomic(dest, b.as_bytes()).map_err(|e| e.to_string()))
        {
            return fail(err, format!("{dest}: {why}"));
        }
    }
    let mut failed: Vec<Failed> = Vec::new();
    // The search index, for the HTML report's appendix and --search-index;
    // a text report alone does not read the step 23 and 31 tables.
    let need_index = a.search_index.is_some() || a.out.iter().any(|o| o.ends_with(".html"));
    let idx = if need_index {
        let built = guarded(|| {
            let spans = if a.search_index.is_some() {
                closable(s.root())
            } else {
                Vec::new()
            };
            index::build(s.root(), a.sample_dir.as_deref(), &spans, &mut &mut *err)
                .map_err(crate::model::Malformed)
        });
        match built {
            Ok(i) => Some(i),
            Err(why) => {
                failed.push(Failed {
                    part: "terms".to_owned(),
                    why: why.to_string(),
                });
                None
            }
        }
    } else {
        None
    };
    for o in &a.out {
        let made = if o.ends_with(".txt") {
            text::report_using(&s, writers)
        } else {
            // Without an index the appendix is left out, which `failed` names.
            html::report_using(&s, idx.as_ref(), writers).map(|(page, failed)| match no_family {
                true => (og_summary::collect::family_hold::mark_page(&page), failed),
                false => (page, failed),
            })
        };
        let done = made.map_err(|e| format!("{path}: {e}")).and_then(|(b, f)| {
            og_io::write_atomic(o, b.as_bytes()).map_err(|e| format!("{o}: {e}"))?;
            Ok(f)
        });
        match done {
            Ok(f) => {
                for x in f {
                    if !failed.contains(&x) {
                        failed.push(x);
                    }
                }
            }
            Err(why) => return fail(err, why),
        }
    }
    if let Some(dest) = &a.search_index {
        // An index that cannot be built is written empty, as charts that
        // cannot be made leave an empty charts file, and `failed` names it
        // ("terms"); an index that cannot be written still stops the verb.
        let empty;
        let i = match &idx {
            Some(i) => i,
            None => {
                empty = empty_index(s.root());
                &empty
            }
        };
        if let Err(why) = json_text(i)
            .and_then(|b| og_io::write_atomic(dest, b.as_bytes()).map_err(|e| e.to_string()))
        {
            return fail(err, format!("{dest}: {why}"));
        }
    }
    if let Some(dest) = &a.charts_json {
        // Charts that cannot be made leave the sidecar with an empty list,
        // as they leave the HTML report without figures, and are named in
        // `failed`; a sidecar that cannot be written still stops the verb.
        let specs = guarded(|| charts::build(&s)).unwrap_or_else(|why| {
            let x = Failed {
                part: "charts".to_owned(),
                why: why.to_string(),
            };
            if !failed.contains(&x) {
                failed.push(x);
            }
            Vec::new()
        });
        let made = charts::json_of(&s, &specs)
            .map_err(|e| format!("{path}: {e}"))
            .and_then(|v| json_text(&v))
            .and_then(|b| {
                og_io::write_atomic(dest, b.as_bytes()).map_err(|e| format!("{dest}: {e}"))
            });
        if let Err(why) = made {
            return fail(err, why);
        }
    }
    if !failed.is_empty() {
        let n = failed.len();
        let named: Vec<String> = failed
            .iter()
            .map(|f| format!("{} ({})", f.part, f.why))
            .collect();
        let _ = writeln!(
            err,
            "og report render: WARNING: {n} part{} of the report could not be written and say{} so in \
             place: {}",
            if n == 1 { "" } else { "s" },
            if n == 1 { "s" } else { "" },
            named.join("; ")
        );
    }
    let _ = writeln!(out, "{}", state_counts(&s));
    0
}

/// A saved summary rendered for its sample folder (`--sample-dir`) must have
/// been collected under the folder's secondary-findings setting, in both directions. The setting is read by
/// the reader og summary collect uses, here, so a symlink or a recorded
/// command reads as it would to a collect in this place. Exit 3 tells the
/// caller (generate-report.sh) to collect again.
fn setting_differs(
    path: &str,
    sample_dir: &std::path::Path,
    data: &Value,
) -> Result<Option<String>, String> {
    use og_summary::secondary_findings::{enabled, filtered};
    let on = enabled(sample_dir)
        .map_err(|e| format!("cannot read the secondary-findings preference: {e}"))?;
    Ok((on == filtered(data)).then(|| {
        format!(
            "{path} was collected with secondary findings {}, but the sample now {} them. \
             Collect the summary again.",
            if on { "withheld" } else { "shown" },
            if on { "shows" } else { "withholds" },
        )
    }))
}

/// Takes out what the relationship check holds of a sample's summary: the
/// sample of `sample_dir`, or the one in whose folder the file lies.
pub(crate) fn hold_family(path: &str, sample_dir: Option<&str>, data: &mut Value) {
    use og_summary::collect::family_hold::{hold_file, hold_in};
    match sample_dir {
        Some(dir) => hold_in(dir.as_ref(), data),
        None => hold_file(path.as_ref(), data),
    };
}

/// A saved summary associated with a sample must agree with its opt-out
/// before a report or one of its sidecars can be generated from it.
pub(crate) fn apply_visibility(
    path: &str,
    sample_dir: Option<&str>,
    data: &mut Value,
) -> Result<(), String> {
    use og_summary::secondary_findings::{enabled, filtered};
    use std::path::Path;

    let mut hide_secondary = false;
    for dir in [sample_dir.map(Path::new), Path::new(path).parent()]
        .into_iter()
        .flatten()
    {
        if !enabled(dir)
            .map_err(|e| format!("cannot read the secondary-findings preference: {e}"))?
        {
            if !filtered(data) {
                return Err(
                    "secondary findings are off. Generate a filtered summary first.".into(),
                );
            }
            hide_secondary = true;
        }
    }
    if hide_secondary {
        og_summary::collect::group_c::prune_saved_annotsv(data);
    }
    Ok(())
}
