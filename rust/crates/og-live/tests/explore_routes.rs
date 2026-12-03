//! The 3D explorer on `og live serve`, with a fake og that records its
//! arguments and stdin and answers as told (the mode file beside it).
//!
//! 1. Without the results the explorer is never built: 503, og not run
//!    (the results hold the veil a child's page keeps closed);
//! 2. with them, `/runs/<run>/explore.json` is og's bytes unchanged, as
//!    application/gzip with the site's headers; og gets `explore build
//!    --root ROOT --run RUN --assets <repo>/assets --cache-dir
//!    STATE/explore`, and its stdin is `{"results": the body
//!    /runs/<run>/results.json sends, "summary": the summary the site
//!    serves}`;
//! 3. `/map/seq/<chrom>/<start>-<end>.txt` is og's bytes of `og explore seq
//!    --fasta <viewer_fasta> --region chrom:start-end`, as text; a path that
//!    is not a window is 404 and og is not run; a site with no reference
//!    answers 404 with why, and og is not run;
//! 4. `/runs/<run>/explore.html` is assets/live/explore.html filled in;
//! 5. og exit 3 is 404 with og's reason, 127 or no og 503 with the setup
//!    line, any other exit 500 with none of og's bytes;
//! 6. a family's run and an unknown run are 404 and og is not run;
//! 7. one access-log row `explore` per request, naming only the run (or
//!    `-`) and `-`, `page` or `seq`: never a chromosome, a place, a gene or
//!    a finding; there is no POST route.

#[path = "port_live_server_util.rs"]
mod util;

use og_live::plugins::ResultsFns;
use pycompat::json::{Value, loads};
use std::collections::BTreeSet;
use std::fs;
use std::io::Write;
use std::os::unix::fs::PermissionsExt;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use util::*;

const FAKE_OG: &str = r#"#!/bin/sh
d=$(dirname "$0")
n=$(ls "$d/calls" | wc -l | tr -d ' ')
mkdir -p "$d/calls/$n"
for a in "$@"; do printf '%s\n' "$a"; done > "$d/calls/$n/args"
cat > "$d/calls/$n/stdin"
mode=$(cat "$d/mode" 2>/dev/null || echo ok)
case "$mode" in
none) echo "og explore build: no explorer for this run: the planted reason" >&2; exit 3;;
notbuilt) echo "ERROR: og is not built for this host; run scripts/setup.sh --og" >&2; exit 127;;
crash) printf 'half a document'; printf 'og explore build: the planted first line\nand a second line\n' >&2; exit 1;;
esac
cat "$d/payload.bin"
cat "$d/calls/$n/args" "$d/calls/$n/stdin" | cksum
"#;

const STEP06_OK: &str =
    r#"{"event": "pgp_step", "step": "06", "state": "ok", "utcTime": "2026-01-02T10:06:40Z"}"#;

const FINDING: &str = "clinvar-plantgene1-1";
const WINDOW: &str = "/map/seq/chr2/233760233-233760249.txt";

fn build(
    name: &str,
    summary: &Value,
    _: Option<&BTreeSet<String>>,
    _: Option<&Value>,
) -> Result<Value, String> {
    let text = format!(
        r#"{{"schema_version": 1, "sample": {}, "chapters": [], "note": null,
            "findings": [{{"id": "{FINDING}", "gene": "PLANTGENE1", "title": "planted finding", "level": "info"}}],
            "summary": {}}}"#,
        og_live::state::dumps(&Value::Str(name.into())),
        og_live::state::dumps(summary),
    );
    loads(&text).map_err(|e| e.to_string())
}

fn overview(_: &Value) -> Result<Value, String> {
    loads(r#"{"attention": 0, "levels": {}}"#).map_err(|e| e.to_string())
}

struct Site {
    w: Work,
    og: PathBuf,
}

impl Site {
    fn new(name: &str) -> Site {
        let w = Work::new(name);
        make_root(&w);
        let ev = fixture_events();
        store(&w, RUN, &ev.iter().map(String::as_str).collect::<Vec<_>>());
        store(&w, RUN, &[STEP06_OK]);
        write(
            &w.root().join(RUN).join("summary.json"),
            r#"{"sections": {}, "planted": true}"#,
        );
        let fam = w.root().join("FAM-A");
        fs::create_dir_all(&fam).unwrap();
        fs::copy(
            repo().join("tests/fixtures/live/demo/DEMO-FAMILY/members.tsv"),
            fam.join("members.tsv"),
        )
        .unwrap();
        let bin = w.dir.join("bin");
        fs::create_dir_all(bin.join("calls")).unwrap();
        let og = bin.join("og");
        fs::write(&og, FAKE_OG).unwrap();
        fs::set_permissions(&og, fs::Permissions::from_mode(0o755)).unwrap();
        let mut payload = b"\x1f\x8b".to_vec();
        for _ in 0..400 {
            payload.extend(0u8..=255);
        }
        fs::write(bin.join("payload.bin"), payload).unwrap();
        Site { w, og }
    }

    fn fasta() -> PathBuf {
        repo().join("tests/fixtures/explore/ugt1a1.fa")
    }

    fn config(&self, results: bool, fasta: bool) -> og_live::server::Config {
        let mut c = config(&self.w);
        c.og = self.og.clone();
        c.results = results.then_some(ResultsFns { build, overview });
        c.viewer_fasta = fasta.then(Site::fasta);
        c
    }

    fn mode(&self, m: &str) {
        fs::write(self.og.with_file_name("mode"), m).unwrap();
    }

    /// The fake og's calls since the last read: (arguments, stdin).
    fn calls(&self) -> Vec<(Vec<String>, String)> {
        let d = self.og.with_file_name("calls");
        let mut names: Vec<usize> = fs::read_dir(&d)
            .unwrap()
            .filter_map(|e| e.ok()?.file_name().to_str()?.parse().ok())
            .collect();
        names.sort();
        let out = names
            .iter()
            .map(|n| {
                let c = d.join(n.to_string());
                let args = fs::read_to_string(c.join("args"))
                    .unwrap()
                    .lines()
                    .map(str::to_owned)
                    .collect();
                (args, fs::read_to_string(c.join("stdin")).unwrap())
            })
            .collect();
        fs::remove_dir_all(&d).unwrap();
        fs::create_dir_all(&d).unwrap();
        out
    }

    /// The fake og run directly with `args` and `stdin`: its stdout.
    fn direct(&self, args: &[String], stdin: &str) -> Vec<u8> {
        let mut p = Command::new(&self.og)
            .args(args)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        p.stdin.take().unwrap().write_all(stdin.as_bytes()).unwrap();
        let out = p.wait_with_output().unwrap().stdout;
        self.calls();
        out
    }
}

fn strings(v: &[&str]) -> Vec<String> {
    v.iter().map(|x| (*x).to_owned()).collect()
}

#[test]
fn without_the_results_the_explorer_is_never_built() {
    let s = Site::new("explore-veil");
    let srv = start(s.config(false, true));
    let r = get(srv.port(), &format!("/runs/{RUN}/explore.json"));
    assert_eq!(r.status, 503, "{}", r.text());
    assert_eq!(r.text(), og_live::explore::NO_RESULTS);
    assert!(s.calls().is_empty(), "og ran without the results' veil");
    // The reference's bases hold no result.
    assert_eq!(get(srv.port(), WINDOW).status, 200);
    assert_eq!(s.calls().len(), 1);
}

#[test]
fn the_explorer_is_ogs_bytes_with_the_sites_headers() {
    let s = Site::new("explore");
    let srv = start(s.config(true, true));
    let p = srv.port();
    let root = s.w.root();
    let state = s.w.state();
    let n_rows = log_rows(&s.w).len();

    // 2. the person's document
    let r = get(p, &format!("/runs/{RUN}/explore.json"));
    let calls = s.calls();
    let results = get(p, &format!("/runs/{RUN}/results.json"));
    assert_eq!(r.status, 200, "{}", r.text());
    assert_eq!(calls.len(), 1);
    assert_eq!(r.body, s.direct(&calls[0].0, &calls[0].1));
    assert_eq!(r.header("content-type"), Some("application/gzip"));
    assert_eq!(r.header("content-security-policy"), Some(og_live::csp::CSP));
    assert!(policy_ok(&r));
    assert_eq!(
        calls[0].0,
        strings(&[
            "explore",
            "build",
            "--root",
            &root.to_string_lossy(),
            "--run",
            RUN,
            "--assets",
            &repo().join("assets").to_string_lossy(),
            "--cache-dir",
            &state.join("explore").to_string_lossy(),
        ])
    );
    let Value::Object(sent) = loads(&calls[0].1).unwrap() else {
        panic!("og's stdin is not an object");
    };
    assert_eq!(sent.keys().collect::<Vec<_>>(), ["results", "summary"]);
    assert_eq!(sent.get("results"), Some(&results.json()));
    let summary = og_live::state::dumps(sent.get("summary").unwrap());
    assert!(summary.contains("\"planted\": true"), "{summary}");

    // 3. a window of the reference
    let r = get(p, WINDOW);
    let calls = s.calls();
    assert_eq!(r.status, 200, "{}", r.text());
    assert_eq!(r.header("content-type"), Some("text/plain; charset=utf-8"));
    assert!(policy_ok(&r));
    assert_eq!(
        calls[0].0,
        strings(&[
            "explore",
            "seq",
            "--fasta",
            &Site::fasta().to_string_lossy(),
            "--region",
            "chr2:233760233-233760249",
        ])
    );
    assert_eq!(r.body, s.direct(&calls[0].0, ""));
    for bad in [
        "/map/seq/chr2/233760249-233760233.txt",
        "/map/seq/chr2/5-5.txt",
        "/map/seq/chr2/0-4097.txt",
        "/map/seq/chr23/0-10.txt",
        "/map/seq/2/0-10.txt",
        "/map/seq/chr2/0-10.json",
        "/map/seq/chr2/a-10.txt",
        "/map/seq/chr2/0-10/x.txt",
    ] {
        assert_eq!(get(p, bad).status, 404, "{bad}");
    }
    assert!(s.calls().is_empty(), "og ran for a path that is no window");

    // 4. the page
    let r = get(p, &format!("/runs/{RUN}/explore.html"));
    assert_eq!(r.status, 200);
    assert_eq!(r.header("content-type"), Some("text/html; charset=utf-8"));
    let html = r.text();
    assert!(html.contains("data-run=\"DEMO-001\"") && html.contains("data-mode=\"live\""));
    assert!(html.contains("src=\"/assets/explore-main.js\""), "{html}");
    assert!(!html.contains("{{"), "an unfilled placeholder: {html}");
    assert!(s.calls().is_empty());

    // 5. og's exit codes
    s.mode("none");
    let r = get(p, &format!("/runs/{RUN}/explore.json"));
    assert_eq!(
        (r.status, r.text().as_str()),
        (
            404,
            "og explore build: no explorer for this run: the planted reason\n"
        )
    );
    s.mode("notbuilt");
    let r = get(p, WINDOW);
    assert_eq!(
        (r.status, r.text().as_str()),
        (503, og_live::explore::NO_OG)
    );
    fs::rename(&s.og, s.og.with_extension("away")).unwrap();
    let r = get(p, &format!("/runs/{RUN}/explore.json"));
    assert_eq!(
        (r.status, r.text().as_str()),
        (503, og_live::explore::NO_OG)
    );
    fs::rename(s.og.with_extension("away"), &s.og).unwrap();
    s.mode("crash");
    let r = get(p, &format!("/runs/{RUN}/explore.json"));
    assert_eq!(
        (r.status, r.text().as_str()),
        (500, og_live::explore::FAILED)
    );
    assert!(!r.text().contains("half a document"));
    s.mode("ok");
    s.calls();

    // 6. runs with no person's explorer
    for run in ["FAM-A", "NO-SUCH-RUN"] {
        for f in ["explore.json", "explore.html"] {
            assert_eq!(get(p, &format!("/runs/{run}/{f}")).status, 404, "{run} {f}");
        }
    }
    assert!(
        s.calls().is_empty(),
        "og ran for a run with no person's explorer"
    );

    // 7. the access log, and no POST route
    for path in [format!("/runs/{RUN}/explore.json"), WINDOW.to_owned()] {
        let post = request(p, "POST", &path, &[("Content-Length", "0")]);
        assert_eq!(post.status, 404, "{path}");
    }
    let rows: Vec<Vec<String>> = log_rows(&s.w)[n_rows..]
        .iter()
        .filter(|r| r[3] == "explore")
        .cloned()
        .collect();
    assert_eq!(rows.len(), 11, "{rows:?}");
    for r in &rows {
        let pair = (r[4].as_str(), r[5].as_str());
        assert!(
            [
                (RUN, "-"),
                (RUN, "page"),
                ("-", "seq"),
                ("FAM-A", "-"),
                ("FAM-A", "page"),
                ("NO-SUCH-RUN", "-"),
                ("NO-SUCH-RUN", "page"),
            ]
            .contains(&pair),
            "{r:?}"
        );
    }
    let log = fs::read_to_string(state.join("access.log")).unwrap();
    for w in ["PLANTGENE1", FINDING, "chr2", "233760", "planted"] {
        assert!(!log.contains(w), "{w} in the access log");
    }
}

#[test]
fn a_site_with_no_reference_says_so_and_runs_no_og() {
    let s = Site::new("explore-noref");
    let srv = start(s.config(true, false));
    let r = get(srv.port(), WINDOW);
    assert_eq!(
        (r.status, r.text().as_str()),
        (404, og_live::explore::NO_REFERENCE)
    );
    assert!(s.calls().is_empty());
    let rows = log_rows(&s.w);
    assert!(
        rows.iter()
            .any(|r| r[3] == "explore" && r[4] == "-" && r[5] == "seq" && r[6] == "404")
    );
}

#[test]
fn the_explorer_only_uses_results_from_the_requested_snapshot() {
    let s = Site::new("explore-snapshot");
    let mut cfg = s.config(true, true);
    cfg.ops.disk_warn_percent = Some("invalid".into());
    let srv = start(cfg);
    let p = srv.port();
    let route = format!("/runs/{RUN}/snapshot.json");
    let hash = |r: &Resp| {
        assert_eq!(r.status, 200);
        r.header("etag").unwrap().trim_matches('"').to_owned()
    };
    let before = hash(&get(p, &route));
    write(
        &s.w.root().join(RUN).join("summary.json"),
        r#"{"sections": {}, "planted": false}"#,
    );
    let explore = |h: &str| get(p, &format!("/runs/{RUN}/explore.json?snapshot={h}"));
    let old = explore(&before);
    assert_eq!(old.status, 409, "built with newer results than its page");
    assert!(s.calls().is_empty());
    let current = get(p, &route);
    let want = current.json();
    assert_eq!(explore(&hash(&current)).status, 200);
    let calls = s.calls();
    assert_eq!(calls.len(), 1);
    let Value::Object(sent) = loads(&calls[0].1).unwrap() else {
        panic!("og's stdin is not an object");
    };
    let Value::Object(want) = want else {
        panic!("invalid snapshot");
    };
    assert_eq!(sent.get("results"), want.get("results"));
    // The summary is the one those results were built from (the fake build
    // keeps it in the results), never one read after the snapshot.
    let built_from = match want.get("results") {
        Some(Value::Object(r)) => r.get("summary").cloned(),
        _ => None,
    };
    assert!(built_from.is_some());
    assert_eq!(sent.get("summary").cloned(), built_from);
}

/// Results that round the summary away: they never change with it.
fn build_ignoring_summary(
    name: &str,
    _: &Value,
    a: Option<&BTreeSet<String>>,
    b: Option<&Value>,
) -> Result<Value, String> {
    build(name, &Value::Null, a, b)
}

#[test]
fn a_summary_change_the_results_round_away_changes_the_snapshot_hash() {
    let s = Site::new("explore-summary-hash");
    let mut cfg = s.config(true, true);
    cfg.results = Some(ResultsFns {
        build: build_ignoring_summary,
        overview,
    });
    let srv = start(cfg);
    let p = srv.port();
    let route = format!("/runs/{RUN}/snapshot.json");
    let summary = |share: &str| {
        write(
            &s.w.root().join(RUN).join("summary.json"),
            &format!(r#"{{"sections": {{}}, "share": {share}}}"#),
        );
    };
    summary("0.021");
    let first = get(p, &route);
    let before = first.header("etag").unwrap().trim_matches('"').to_owned();
    summary("0.024");
    let second = get(p, &route);
    assert_eq!(
        first.body, second.body,
        "the results moved with the summary"
    );
    let after = second.header("etag").unwrap().trim_matches('"').to_owned();
    assert_ne!(
        before, after,
        "explore.json's summary changed under one hash"
    );
    let explore = |h: &str| get(p, &format!("/runs/{RUN}/explore.json?snapshot={h}"));
    assert_eq!(explore(&before).status, 409);
    assert!(s.calls().is_empty());
    assert_eq!(explore(&after).status, 200);
    let calls = s.calls();
    let Value::Object(sent) = loads(&calls[0].1).unwrap() else {
        panic!("og's stdin is not an object");
    };
    let sent = og_live::state::dumps(sent.get("summary").unwrap());
    assert!(sent.contains("0.024"), "{sent}");
}

#[test]
fn the_summary_minute_stamp_leaves_the_snapshot_hash_alone() {
    let s = Site::new("explore-summary-stamp");
    let mut cfg = s.config(true, true);
    cfg.results = Some(ResultsFns {
        build: build_ignoring_summary,
        overview,
    });
    let srv = start(cfg);
    let p = srv.port();
    let route = format!("/runs/{RUN}/snapshot.json");
    let summary = |at: &str| {
        write(
            &s.w.root().join(RUN).join("summary.json"),
            &format!(r#"{{"sections": {{}}, "share": 0.021, "generated_utc": "{at}"}}"#),
        );
    };
    summary("2026-01-01T10:00Z");
    let before = get(p, &route).header("etag").unwrap().to_owned();
    summary("2026-01-01T10:01Z");
    let after = get(p, &route).header("etag").unwrap().to_owned();
    assert_eq!(before, after, "the summary's minute stamp moved the hash");
}
