//! The genome map on `og live serve`, with a fake og that records its
//! arguments and stdin and answers as told (the mode file beside it).
//!
//! 1. Without the results the map is never built: 503, og not run (the
//!    results hold the veil a child's page keeps closed);
//! 2. with them, `/runs/<run>/map.json` is og's bytes unchanged (equal to a
//!    direct og call with the same arguments and stdin), as
//!    application/gzip with the site's headers;
//! 3. og gets `map build --root ROOT --run RUN --assets <repo>/assets
//!    --cache-dir STATE/map`, and its stdin is `{"results": the body
//!    /runs/<run>/results.json sends, "scope": the scope of the summary it
//!    was built from}`;
//! 4. the gene files are og's bytes of `og map genes --chrom` and
//!    `--names`;
//! 5. og exit 3 is 404 with og's reason, 127 or no og 503 with the setup
//!    line, any other exit 500 with none of og's bytes;
//! 6. a family's run and an unknown run are 404 and og is not run;
//! 7. one access-log row `map` per request, naming only the run or
//!    `genes`; these GET routes do not take POST.

mod util;

use og_live::plugins::ResultsFns;
use pycompat::json::{Value, loads};
use std::collections::BTreeSet;
use std::fs;
use std::io::Write;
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
nomap) echo "og map build: no map for this run: the planted reason" >&2; exit 3;;
notbuilt) echo "ERROR: og is not built for this host; run scripts/setup.sh --og" >&2; exit 127;;
crash) printf 'half a document'; printf 'og map build: the planted first line\nand a second line\n' >&2; exit 1;;
esac
cat "$d/payload.bin"
cat "$d/calls/$n/args" "$d/calls/$n/stdin" | cksum
printf '\r\n\000end'
"#;

const STEP06_OK: &str =
    r#"{"event": "pgp_step", "step": "06", "state": "ok", "utcTime": "2026-01-02T10:06:40Z"}"#;

const FINDING: &str = "clinvar-plantgene1-1";

/// The stub results: their answer carries every argument, so a site that
/// built them unlike results.json sends og another body.
fn build(
    name: &str,
    summary: &Value,
    files: Option<&BTreeSet<String>>,
    _: Option<&Value>,
) -> Result<Value, String> {
    let files: Vec<String> = files
        .map(|f| f.iter().cloned().collect())
        .unwrap_or_default();
    let text = format!(
        r#"{{"schema_version": 1, "sample": {}, "chapters": [], "note": null,
            "findings": [{{"id": "{FINDING}", "gene": "PLANTGENE1", "title": "planted finding", "level": "info"}}],
            "summary": {}, "files": {}}}"#,
        og_live::state::dumps(&Value::Str(name.into())),
        og_live::state::dumps(summary),
        og_live::state::dumps(&Value::Array(files.into_iter().map(Value::Str).collect())),
    );
    loads(&text).map_err(|e| e.to_string())
}

fn overview(_: &Value) -> Result<Value, String> {
    loads(r#"{"attention": 0, "levels": {}}"#).map_err(|e| e.to_string())
}

struct Map {
    w: Work,
    og: PathBuf,
}

impl Map {
    fn new(name: &str) -> Map {
        let w = Work::new(name);
        make_root(&w);
        let d = w.root().join(RUN);
        write(
            &d.join(format!("{RUN}_report.html")),
            "<a href=\"tables/linked.tsv\">a linked table</a>",
        );
        let ev = fixture_events();
        store(&w, RUN, &ev.iter().map(String::as_str).collect::<Vec<_>>());
        store(&w, RUN, &[STEP06_OK]);
        write(
            &d.join("summary.json"),
            r#"{"sections": {}, "planted": true, "scope": {"intervals": "chr17:7668402-7687550"}}"#,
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
        og_io::write_executable_script(&og, FAKE_OG, 0o755).unwrap();
        let mut payload = b"\x1f\x8b".to_vec();
        for _ in 0..1200 {
            payload.extend(0u8..=255);
        }
        fs::write(bin.join("payload.bin"), payload).unwrap();
        Map { w, og }
    }

    fn config(&self, results: bool) -> og_live::server::Config {
        let mut c = config(&self.w);
        c.og = self.og.clone();
        c.results = results.then_some(ResultsFns { build, overview });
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

fn sha(b: &[u8]) -> String {
    // A content digest without a hashing crate: equal bytes, equal length.
    format!(
        "{}:{:x}",
        b.len(),
        b.iter()
            .fold(0xcbf29ce484222325u64, |h, x| (h ^ u64::from(*x))
                .wrapping_mul(0x100000001b3))
    )
}

#[test]
fn without_the_results_the_map_is_never_built() {
    let m = Map::new("map-veil");
    let srv = start(m.config(false));
    let r = get(srv.port(), &format!("/runs/{RUN}/map.json"));
    assert_eq!(r.status, 503, "{}", r.text());
    assert_eq!(r.text(), og_live::map::NO_RESULTS);
    assert!(m.calls().is_empty(), "og ran without the results' veil");
    // The gene files hold no result: they are og's as ever.
    assert_eq!(get(srv.port(), "/map/genes/chr7.json").status, 200);
    assert_eq!(m.calls().len(), 1);
}

#[test]
fn the_map_is_ogs_bytes_with_the_sites_headers() {
    let m = Map::new("map");
    let srv = start(m.config(true));
    let p = srv.port();
    let root = m.w.root();
    let state = m.w.state();
    let n_rows = log_rows(&m.w).len();

    // 2, 3. the person's document
    let r = get(p, &format!("/runs/{RUN}/map.json"));
    let calls = m.calls();
    let results = get(p, &format!("/runs/{RUN}/results.json"));
    assert_eq!(r.status, 200, "{}", r.text());
    assert_eq!(calls.len(), 1);
    let direct = m.direct(&calls[0].0, &calls[0].1);
    assert!(r.body.len() > 300_000);
    assert_eq!(
        sha(&r.body),
        sha(&direct),
        "the map is not og's bytes unchanged"
    );
    assert_eq!(r.header("content-type"), Some("application/gzip"));
    assert_eq!(r.header("content-security-policy"), Some(og_live::csp::CSP));
    assert!(policy_ok(&r));
    let want: Vec<String> = [
        "map",
        "build",
        "--root",
        &root.to_string_lossy(),
        "--run",
        RUN,
        "--assets",
        &repo().join("assets").to_string_lossy(),
        "--cache-dir",
        &state.join("map").to_string_lossy(),
    ]
    .iter()
    .map(|x| (*x).to_owned())
    .collect();
    assert_eq!(calls[0].0, want);
    let body = results.json();
    let mut o = indexmap::IndexMap::new();
    o.insert("results".to_owned(), body.clone());
    o.insert(
        "scope".to_owned(),
        loads(r#"{"intervals": "chr17:7668402-7687550"}"#).unwrap(),
    );
    assert_eq!(
        loads(&calls[0].1).unwrap(),
        Value::Object(o),
        "og's stdin is not results.json's body and its summary's scope"
    );
    let text = og_live::state::dumps(&body);
    assert!(
        text.contains(FINDING)
            && text.contains("\"planted\": true")
            && text.contains("tables/linked.tsv"),
        "{text}"
    );

    // 4. the gene files
    for (path, extra) in [
        ("/map/genes/chr7.json", vec!["--chrom", "chr7"]),
        ("/map/genes/names.json", vec!["--names"]),
    ] {
        let r = get(p, path);
        let calls = m.calls();
        assert_eq!(
            (r.status, r.header("content-type")),
            (200, Some("application/gzip")),
            "{path}"
        );
        assert!(policy_ok(&r));
        let mut want: Vec<String> = [
            "map",
            "genes",
            "--root",
            &root.to_string_lossy(),
            "--cache-dir",
            &state.join("map").to_string_lossy(),
        ]
        .iter()
        .map(|x| (*x).to_owned())
        .collect();
        want.extend(extra.iter().map(|x| (*x).to_owned()));
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].0, want, "{path}");
        assert_eq!(sha(&r.body), sha(&m.direct(&calls[0].0, "")), "{path}");
    }
    for bad in [
        "/map/genes/chr123.json",
        "/map/genes/x.json",
        "/map/genes/chr1.txt",
    ] {
        assert_eq!(get(p, bad).status, 404, "{bad}");
    }

    // 5. og's exit codes
    m.mode("nomap");
    let r = get(p, &format!("/runs/{RUN}/map.json"));
    assert_eq!(
        (r.status, r.text().as_str()),
        (
            404,
            "og map build: no map for this run: the planted reason\n"
        )
    );
    m.mode("notbuilt");
    let r = get(p, "/map/genes/chr7.json");
    assert_eq!((r.status, r.text().as_str()), (503, og_live::map::NO_OG));
    fs::rename(&m.og, m.og.with_extension("away")).unwrap();
    let r = get(p, "/map/genes/names.json");
    assert_eq!((r.status, r.text().as_str()), (503, og_live::map::NO_OG));
    fs::rename(m.og.with_extension("away"), &m.og).unwrap();
    m.mode("crash");
    let r = get(p, &format!("/runs/{RUN}/map.json"));
    assert_eq!((r.status, r.text().as_str()), (500, og_live::map::FAILED));
    assert!(!r.text().contains("half a document"));
    m.mode("ok");
    m.calls();

    // 6. runs with no person's map
    for run in ["FAM-A", "NO-SUCH-RUN"] {
        assert_eq!(
            get(p, &format!("/runs/{run}/map.json")).status,
            404,
            "{run}"
        );
    }
    assert!(
        m.calls().is_empty(),
        "og ran for a run with no person's map"
    );

    // 7. the access log, and no POST route
    let post = request(
        p,
        "POST",
        &format!("/runs/{RUN}/map.json"),
        &[("Content-Length", "0")],
    );
    assert_eq!(post.status, 404);
    let rows: Vec<Vec<String>> = log_rows(&m.w)[n_rows..]
        .iter()
        .filter(|r| r[3] == "map")
        .cloned()
        .collect();
    assert_eq!(rows.len(), 9, "{rows:?}");
    for r in &rows {
        let pair = (r[4].as_str(), r[5].as_str());
        assert!(
            [
                (RUN, "-"),
                ("-", "genes"),
                ("FAM-A", "-"),
                ("NO-SUCH-RUN", "-")
            ]
            .contains(&pair),
            "{r:?}"
        );
    }
    let log = fs::read_to_string(state.join("access.log")).unwrap();
    for w in ["PLANTGENE1", FINDING, "chr7", "planted"] {
        assert!(!log.contains(w), "{w} in the access log");
    }
}

#[test]
fn a_finding_page_is_served_only_for_a_finding_of_the_run() {
    let m = Map::new("finding");
    let srv = start(m.config(true));
    let p = srv.port();
    let r = get(p, &format!("/runs/{RUN}/finding/{FINDING}/"));
    assert_eq!(r.status, 200);
    assert!(r.text().contains(FINDING) || r.text().contains(RUN));
    for bad in [
        format!("/runs/{RUN}/finding/clinvar-other-1/"),
        format!("/runs/{RUN}/finding/NOT-WELL-FORMED/"),
        format!("/runs/FAM-A/finding/{FINDING}/"),
        format!("/runs/NO-SUCH/finding/{FINDING}/"),
    ] {
        assert_eq!(get(p, &bad).status, 404, "{bad}");
    }
    let rows = log_rows(&m.w);
    assert!(
        rows.iter()
            .any(|r| r[3] == "finding" && r[4] == RUN && r[6] == "200")
    );
    assert!(
        !fs::read_to_string(m.w.state().join("access.log"))
            .unwrap()
            .contains(FINDING)
    );
    // One row for the page served, and its section column says nothing
    // about the result: not the id, not the gene.
    let opened: Vec<_> = rows
        .iter()
        .filter(|r| r[3] == "finding" && r[6] == "200")
        .collect();
    assert_eq!(opened.len(), 1, "{rows:?}");
    assert_eq!(
        opened[0][5], "-",
        "the finding row's section names a result"
    );
    let log = fs::read_to_string(m.w.state().join("access.log"))
        .unwrap()
        .to_lowercase();
    assert!(!log.contains("plantgene1"), "the gene in the access log");
}

#[test]
fn the_map_only_uses_results_from_the_requested_snapshot() {
    let m = Map::new("snapshot-map");
    let mut cfg = m.config(true);
    cfg.ops.disk_warn_percent = Some("invalid".into());
    let server = start(cfg);
    let route = format!("/runs/{RUN}/snapshot.json");
    let hash = |response: &Resp| {
        assert_eq!(response.status, 200);
        response
            .header("etag")
            .unwrap()
            .trim_matches('"')
            .to_owned()
    };
    let before = hash(&get(server.port(), &route));
    write(
        &m.w.root().join(RUN).join("summary.json"),
        r#"{"sections": {}, "planted": false, "scope": {"intervals": "chr17"}}"#,
    );
    let request_map = |hash: &str| {
        get(
            server.port(),
            &format!("/runs/{RUN}/map.json?snapshot={hash}"),
        )
    };
    let old = request_map(&before);
    assert_eq!(
        old.status, 409,
        "a map was built with newer results than its page"
    );
    assert!(m.calls().is_empty());

    let current = get(server.port(), &route);
    let want = current.json();
    assert_eq!(request_map(&hash(&current)).status, 200);
    let calls = m.calls();
    assert_eq!(calls.len(), 1);
    let Value::Object(sent) = loads(&calls[0].1).unwrap() else {
        panic!("invalid map input");
    };
    let Value::Object(want) = want else {
        panic!("invalid snapshot");
    };
    assert_eq!(sent.get("results"), want.get("results"));
    assert_eq!(
        sent.get("scope"),
        Some(&loads(r#"{"intervals": "chr17"}"#).unwrap()),
        "the map did not get the accepted snapshot's scope"
    );
}

#[test]
fn protein_trace_uses_only_the_bulk_cache_and_keeps_the_identifier_out_of_logs() {
    let m = Map::new("protein");
    let id = "ENSP00000000001.2";
    let dir = m.w.root().join("reference/proteome");
    fs::create_dir_all(&dir).unwrap();
    let srv = start(m.config(true));
    let query = |protein: &str| {
        raw(
            srv.port(),
            &format!(
                "POST /map/protein HTTP/1.1\r\nHost: localhost\r\nContent-Length: {}\r\n\r\n",
                protein.len()
            ),
            protein.as_bytes(),
        )
    };
    assert_eq!(query(id).status, 404);
    let file = dir.join(format!("{id}.json"));
    fs::write(&file, r#"{"v":1,"protein":"ENSP00000000001.2"}"#).unwrap();
    let response = query(id);
    assert_eq!(response.status, 200);
    assert!(response.text().contains(id));
    assert_eq!(response.header("cache-control"), Some("no-store"));
    assert_eq!(query("ENSP00000000001").status, 404);
    assert_eq!(query("ENSP00000000001./").status, 404);
    assert_eq!(get(srv.port(), "/map/protein").status, 404);
    #[cfg(unix)]
    {
        fs::remove_file(&file).unwrap();
        std::os::unix::fs::symlink(m.w.root().join(RUN).join("summary.json"), &file).unwrap();
        assert_eq!(query(id).status, 404);
    }
    let log = fs::read_to_string(m.w.state().join("access.log")).unwrap();
    assert!(!log.contains(id));
    assert!(m.calls().is_empty());
}

#[test]
fn a_local_mane_projection_is_bound_to_the_report_and_current_vcf() {
    fn report(
        _: &str,
        _: &Value,
        _: Option<&BTreeSet<String>>,
        _: Option<&Value>,
    ) -> Result<Value, String> {
        loads(r#"{"schema_version":1,"chapters":[],"findings":[{"id":"variant-2-123-g-a","gene":"EXAMPLE","viewer":"chr2:123","level":"info"}]}"#).map_err(|e|e.to_string())
    }
    let m = Map::new("mane");
    store(
        &m.w,
        RUN,
        &[r#"{"event":"pgp_run_finished","exit":0,"utcTime":"2026-01-02T10:06:41Z"}"#],
    );
    let mut cfg = m.config(true);
    cfg.results = Some(ResultsFns {
        build: report,
        overview,
    });
    let dir = m.w.root().join(RUN).join("vep");
    fs::create_dir_all(&dir).unwrap();
    let file = dir.join(format!("{RUN}_vep.vcf.gz"));
    let header = "##VEP=VEP assembly=GRCh38\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|SYMBOL|Feature|MANE_SELECT|HGVSc|HGVSp|ENSP|Protein_position|Amino_acids|Codons|STRAND\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let record = "chr2\t123\t.\tG\tA\t.\tPASS\tCSQ=A|missense_variant|EXAMPLE|ENST00000000001|NM_000001.2|ENST00000000001.3:c.5G>A|ENSP00000000001.4:p.Cys2Tyr|ENSP00000000001|2|C/Y|tGt/tAt|1\n";
    let install = |row: &str| {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        write!(encoder, "{header}{row}").unwrap();
        let tmp = file.with_extension("tmp");
        fs::write(&tmp, encoder.finish().unwrap()).unwrap();
        fs::rename(tmp, &file).unwrap();
    };
    install(record);
    fs::write(file.with_extension("gz.tbi"), "untrusted").unwrap();
    let model = m.w.root().join("reference/proteome/ENSP00000000001.4.json");
    fs::create_dir_all(model.parent().unwrap()).unwrap();
    fs::write(&model,r#"{"v":1,"source":"AlphaFold DB","license":"CC BY 4.0","release":6,"protein":"ENSP00000000001.4","accession":"Q00001","transcript":"ENST00000000001.3","sequence":"AC","points":[[0,0,0,96],[0,2,0,80]]}"#).unwrap();
    let server = start(cfg);
    let snapshot = get(server.port(), &format!("/runs/{RUN}/snapshot.json"));
    let Value::Object(page) = snapshot.json() else {
        panic!("missing snapshot");
    };
    let Value::Str(hash) = &page["projection_hash"] else {
        panic!("missing projection hash");
    };
    let query = |hash: &str, id: &str| {
        let body = format!("{hash}\n{id}");
        raw(
            server.port(),
            &format!(
                "POST /runs/{RUN}/map-missense HTTP/1.1\r\nHost: localhost\r\nContent-Length: {}\r\n\r\n",
                body.len()
            ),
            body.as_bytes(),
        )
    };
    let id = "variant-2-123-g-a";
    assert_eq!(query("stale", id).status, 409);
    assert_eq!(query(hash, "variant-2-124-g-a").status, 404);
    assert_eq!(
        request(
            server.port(),
            "POST",
            &format!("/runs/{RUN}/map-missense"),
            &[("Content-Length", "0")]
        )
        .status,
        400
    );
    let rows: Vec<_> = log_rows(&m.w)
        .into_iter()
        .filter(|row| row[3] == "map" && row[4] == RUN && row[5] == "consequences")
        .map(|row| row[6].clone())
        .collect();
    assert_eq!(rows, ["409", "404", "400"]);
    let project = || {
        let first = query(hash, id);
        assert_eq!(first.status, 200);
        assert!(first.text().contains("preparing"));
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
        loop {
            std::thread::sleep(std::time::Duration::from_millis(25));
            let response = query(hash, id);
            assert_eq!(response.status, 200);
            if response.text().contains("ready") {
                return response.text();
            }
            assert!(response.text().contains("preparing"));
            assert!(std::time::Instant::now() < deadline, "scan did not finish");
        }
    };
    assert!(project().contains("Cys2Tyr"));
    let original = fs::read_to_string(&model).unwrap();
    fs::write(
        &model,
        original.replace(r#""transcript":"ENST00000000001.3","#, ""),
    )
    .unwrap();
    assert!(query(hash, id).text().contains("rebuild"));
    fs::write(&model, original).unwrap();
    install(&record.replace("Cys2Tyr", "Cys2His"));
    assert!(!project().contains("Cys2Tyr"));
    write(
        &m.w.root().join(RUN).join(".owngenome-secondary-findings"),
        "false",
    );
    assert_eq!(query(hash, id).status, 409, "visibility changed");
    let log = fs::read_to_string(m.w.state().join("access.log")).unwrap();
    assert!(!log.contains(id) && !log.contains("Cys2Tyr"));
}

#[test]
fn snapshot_omits_only_the_unseen_disk_capacity() {
    let m = Map::new("map-telemetry");
    let server = start(m.config(true));
    let r = get(server.port(), &format!("/runs/{RUN}/snapshot.json"));
    assert_eq!(r.status, 200);
    let snapshot = r.json();
    let disks = ["state", "plugins", "ops", "disk"]
        .into_iter()
        .fold(&snapshot, |v, key| {
            let Value::Object(fields) = v else {
                panic!("missing {key}")
            };
            &fields[key]
        });
    let Value::Array(disks) = disks else {
        panic!("missing disk telemetry")
    };
    assert!(!disks.is_empty());
    for disk in disks {
        let Value::Object(fields) = disk else {
            panic!("invalid disk telemetry")
        };
        assert!(!fields.contains_key("size_bytes"));
        assert!(fields.contains_key("free_bytes"));
    }
}

#[test]
fn snapshot_still_rejects_changes_to_steps_run_and_visibility() {
    let m = Map::new("map-revisions");
    let mut config = m.config(true);
    // Keep actual changes in the runner's displayed free space out of the test.
    config.ops.disk_warn_percent = Some("invalid".into());
    let server = start(config);
    let current = || {
        let r = get(server.port(), &format!("/runs/{RUN}/snapshot.json"));
        assert_eq!(r.status, 200);
        r.header("etag").unwrap().trim_matches('"').to_owned()
    };
    let map = |key: &str| {
        get(
            server.port(),
            &format!("/runs/{RUN}/map.json?snapshot={key}"),
        )
        .status
    };
    let first = current();
    assert_eq!(map(&first), 200);
    let status = m.w.root().join(RUN).join("logs/run_status.tsv");
    let planned = fs::read_to_string(&status).unwrap();
    assert!(planned.contains("step\t07\tplanned"));
    write(
        &status,
        &planned.replace("step\t07\tplanned", "step\t07\tok"),
    );
    assert_eq!(map(&first), 409);
    let step = current();
    store(
        &m.w,
        RUN,
        &[r#"{"event":"pgp_run_finished","exit":0,"utcTime":"2026-01-02T10:06:40Z"}"#],
    );
    assert_eq!(map(&step), 409);
    let finished = current();
    write(
        &m.w.root().join(RUN).join(".owngenome-secondary-findings"),
        "false",
    );
    assert_eq!(map(&finished), 409);
    assert_eq!(map(&current()), 200);
}
