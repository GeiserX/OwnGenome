//! The check on synthetic sample folders (`tests/fixtures/recheck`), with
//! no network: the answers come from the offline file, or from a server on
//! 127.0.0.1.

use super::*;
use crate::answers::{Offline, Online, PGS_API};
use crate::rerun::{Call, compare, launch_dir_command, parse_call};
use og_fresh::http::GitHub;
use og_fresh::pins::Pins;
use std::fs;
use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpListener;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

const CLINVAR_STEPS: &[&str] = &["06", "13", "20", "23", "24", "27", "30", "31", "38", "39"];

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../..")
        .canonicalize()
        .unwrap()
}

fn fix(name: &str) -> PathBuf {
    repo().join("tests/fixtures/recheck").join(name)
}

fn steps() -> Vec<Step> {
    og_runlog::steps::read_steps(&repo().join("assets/steps.tsv")).unwrap()
}

/// The pins "here" are the run's own: the version rows of the fixture
/// manifest.
fn this_pins() -> IndexMap<String, String> {
    fs::read_to_string(fix("run_manifest.tsv"))
        .unwrap()
        .lines()
        .filter_map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[0] == "version").then(|| (c[1].to_owned(), c[2].to_owned()))
        })
        .collect()
}

fn tmp(name: &str) -> PathBuf {
    static N: AtomicUsize = AtomicUsize::new(0);
    let d = std::env::temp_dir().join(format!(
        "og-recheck-{}-{name}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn gz(path: &Path, text: &str) {
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    let mut e = flate2_free_gzip(text);
    fs::write(path, &mut e).unwrap();
}

/// A gzip file without a gzip writer: one stored deflate block.
fn flate2_free_gzip(text: &str) -> Vec<u8> {
    let data = text.as_bytes();
    assert!(data.len() < 65_535);
    let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255, 1];
    let len = u16::try_from(data.len()).unwrap();
    out.extend(len.to_le_bytes());
    out.extend((!len).to_le_bytes());
    out.extend(data);
    out.extend(crc32(data).to_le_bytes());
    out.extend(u32::try_from(data.len()).unwrap().to_le_bytes());
    out
}

fn crc32(data: &[u8]) -> u32 {
    let mut c = !0u32;
    for &b in data {
        c ^= u32::from(b);
        for _ in 0..8 {
            c = if c & 1 == 1 {
                (c >> 1) ^ 0xEDB8_8320
            } else {
                c >> 1
            };
        }
    }
    !c
}

struct Genome {
    root: PathBuf,
}

impl Drop for Genome {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(self.root.parent().unwrap());
    }
}

impl Genome {
    fn sample(&self) -> PathBuf {
        self.root.join("S1")
    }
    fn manifest(&self) -> PathBuf {
        self.sample().join("run_manifest.tsv")
    }
    fn status(&self) -> PathBuf {
        self.sample().join("logs/run_status.tsv")
    }
    fn add_manifest(&self, rows: &[(&str, &str)]) {
        let mut f = fs::OpenOptions::new()
            .append(true)
            .open(self.manifest())
            .unwrap();
        for (k, v) in rows {
            writeln!(f, "version\t{k}\t{v}").unwrap();
        }
    }
    fn add_steps(&self, rows: &[(&str, &str)]) {
        let mut f = fs::OpenOptions::new()
            .append(true)
            .open(self.status())
            .unwrap();
        for (k, v) in rows {
            writeln!(f, "step\t{k}\t{v}").unwrap();
        }
    }
}

#[derive(Default)]
struct Opt<'a> {
    installed_clinvar: Option<&'a str>,
    running: bool,
    installed_pgs: Option<&'a str>,
    /// The run's ClinVar row as given (`Some("")` drops it).
    run_clinvar: Option<&'a str>,
    command: Option<String>,
}

/// A ClinVar file here newer than the run's: step 06 and its downstream
/// are rerun-ready, so `--rerun` replays the run.
fn newer_clinvar_here() -> Opt<'static> {
    Opt {
        installed_clinvar: Some("20261005"),
        ..Opt::default()
    }
}

fn genome(name: &str, o: Opt<'_>) -> Genome {
    let root = tmp(name).join("genome");
    let s = root.join("S1");
    fs::create_dir_all(s.join("logs")).unwrap();
    let mut man = fs::read_to_string(fix("run_manifest.tsv")).unwrap();
    if let Some(rc) = o.run_clinvar {
        man = man
            .lines()
            .filter(|l| !l.starts_with("data\tclinvar_file_date\t"))
            .map(|l| format!("{l}\n"))
            .collect();
        if !rc.is_empty() {
            man +=
                &format!("data\tclinvar_file_date\t{rc} (clinvar/clinvar_pathogenic_chr.vcf.gz)\n");
        }
    }
    // The run read the gene tables this checkout ships.
    for (key, hex) in shipped_tables(&repo()) {
        man += &format!("data\t{key}\t{hex}\n");
    }
    fs::write(s.join("run_manifest.tsv"), man).unwrap();
    gz(
        &root.join("clinvar/clinvar_pathogenic_chr.vcf.gz"),
        &format!(
            "##fileformat=VCFv4.1\n##fileDate={}\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            o.installed_clinvar.unwrap_or("20260901")
        ),
    );
    if let Some(p) = o.installed_pgs {
        gz(
            &root.join("prs_scores/PGS000001.txt.gz"),
            &format!("#HmPOS_date={p}\n"),
        );
    }
    let mut st = format!(
        "meta\tstarted_epoch\t1000\nmeta\tstarted_utc\t2026-09-02 10:00:00 UTC\nmeta\tcommand\t{}\nmeta\tswitches\tGENOME_DIR TOOLS\n",
        o.command.unwrap_or_else(|| "echo replayed".into())
    );
    if !o.running {
        st += "meta\tfinished_utc\t2026-09-02 12:00:00 UTC\n";
    }
    fs::write(s.join("logs/run_status.tsv"), st).unwrap();
    Genome { root }
}

/// The offline answers, with some entries replaced.
fn answers(over: &[(&str, &str)]) -> Offline {
    let mut text = fs::read_to_string(fix("offline.json")).unwrap();
    let mut v = match pycompat::json::loads(&text).unwrap() {
        Value::Object(m) => m,
        _ => unreachable!(),
    };
    for (k, j) in over {
        v.insert((*k).to_owned(), pycompat::json::loads(j).unwrap());
    }
    text = pycompat::json::dumps(&Value::Object(v), &Default::default()).unwrap();
    let d = tmp("answers");
    let p = d.join("answers.json");
    fs::write(&p, text).unwrap();
    let read = Offline::read(&p).unwrap();
    fs::remove_dir_all(d).unwrap();
    read
}

fn run_check(
    g: &Genome,
    a: &dyn Answers,
    pins: &IndexMap<String, String>,
    hla: Option<&str>,
) -> Check {
    let tables = &shipped_tables(&repo());
    check("S1", &g.root, a, &steps(), &Here { pins, hla, tables })
}

fn by_item(c: &Check) -> IndexMap<&str, &Item> {
    c.items.iter().map(|i| (i.item.as_str(), i)).collect()
}

fn cli(args: &[&str]) -> (u8, String, String) {
    let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let rc = cli::run(&args, &mut o, &mut e);
    (
        rc,
        String::from_utf8(o).unwrap(),
        String::from_utf8(e).unwrap(),
    )
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// A stand-in `scripts/run-all.sh` beside the genome folder that runs
/// `body`, recorded in `logs/run_status.tsv` the way `run-all.sh` records
/// itself: `cd` to the launch folder, then the script and `S1 male`.
fn stub_run_all(g: &Genome, body: &str) {
    let launch = g.root.parent().unwrap().join("launch");
    let script = launch.join("scripts/run-all.sh");
    og_io::write_executable_script(&script, &format!("#!/bin/sh\n{body}\n"), 0o755).unwrap();
    let cmd = format!("cd '{}' && '{}' S1 male", s(&launch), s(&script));
    let st = fs::read_to_string(g.status())
        .unwrap()
        .replace("echo replayed", &cmd);
    fs::write(g.status(), st).unwrap();
}

#[test]
fn clinvar_newer_upstream_is_refresh_available_with_06_and_its_downstream() {
    let g = genome("cv", Opt::default());
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    let cv = by_item(&c)["clinvar_file_date"];
    assert_eq!(cv.class, Class::RefreshAvailable);
    assert_eq!(cv.steps, CLINVAR_STEPS);
    assert_eq!(c.affected_steps, CLINVAR_STEPS);
}

/// Step 06's conflicting subset for one ClinVar release: it appearing
/// (setup.sh run after an upgrade), being rebuilt with other records, or
/// going makes step 06 and the report rerun-ready, nothing downstream; the
/// subset the run recorded does not.
#[test]
fn the_conflicting_subset_appearing_or_rebuilt_reruns_step_06() {
    let g = genome("conf", Opt::default());
    let a = answers(&[("clinvar_file_date", r#"{"upstream": "20260901"}"#)]);
    let sub = g.root.join("clinvar/clinvar_conflicting_plp_chr.vcf.gz");
    let tbi = g
        .root
        .join("clinvar/clinvar_conflicting_plp_chr.vcf.gz.tbi");
    let item = |c: &Check| by_item(c)["clinvar_conflicting"].clone();
    let vcf = |id: &str| {
        format!(
            "##fileformat=VCFv4.1\n##fileDate=20260901\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr22\t100\t{id}\tC\tT\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic_(2)|Uncertain_significance_(1)\n"
        )
    };
    assert_eq!(
        affected_steps(&steps(), &["clinvar_conflicting"]),
        ["06", "24"]
    );

    // A run from before the subset existed, and none here: nothing to redo.
    let c = run_check(&g, &a, &this_pins(), Some("3.66.0"));
    assert_eq!(item(&c).ran_with, None);
    assert_eq!(item(&c).installed.as_deref(), Some("not installed"));
    assert_eq!(item(&c).class, Class::NoNewerRelease);
    assert!(c.rerun_ready_steps.is_empty(), "{:?}", c.rerun_ready_steps);

    // The subset appears for the same release.
    gz(&sub, &vcf("1"));
    fs::write(&tbi, "tbi").unwrap();
    let c = run_check(&g, &a, &this_pins(), Some("3.66.0"));
    let now = item(&c).installed.unwrap();
    assert!(
        now.starts_with("20260901 (sha256 ") && now.len() == 17 + 64 + 1,
        "{now}"
    );
    assert_eq!(item(&c).class, Class::RerunReady);
    assert_eq!(item(&c).steps, ["06", "24"]);
    assert_eq!(c.rerun_ready_steps, ["06", "24"]);

    // The run recorded this subset: nothing to redo.
    fs::write(
        g.manifest(),
        fs::read_to_string(g.manifest()).unwrap() + &format!("data\tclinvar_conflicting\t{now}\n"),
    )
    .unwrap();
    let c = run_check(&g, &a, &this_pins(), Some("3.66.0"));
    assert_eq!(item(&c).class, Class::NoNewerRelease);
    assert!(c.rerun_ready_steps.is_empty(), "{:?}", c.rerun_ready_steps);

    // Rebuilt with other records, same release: redo.
    gz(&sub, &vcf("2"));
    let c = run_check(&g, &a, &this_pins(), Some("3.66.0"));
    assert_ne!(item(&c).installed.unwrap(), now);
    assert_eq!(item(&c).class, Class::RerunReady);
    assert_eq!(c.rerun_ready_steps, ["06", "24"]);

    // Gone (no .tbi, so step 06 would not check it): redo too.
    fs::remove_file(&tbi).unwrap();
    let c = run_check(&g, &a, &this_pins(), Some("3.66.0"));
    assert_eq!(item(&c).installed.as_deref(), Some("not installed"));
    assert_eq!(item(&c).class, Class::RerunReady);
}

#[test]
fn a_newer_clinvar_installed_here_is_rerun_ready() {
    let g = genome(
        "cv-here",
        Opt {
            installed_clinvar: Some("20261005"),
            ..Opt::default()
        },
    );
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    assert_eq!(by_item(&c)["clinvar_file_date"].class, Class::RerunReady);
    assert_eq!(c.rerun_ready_steps, CLINVAR_STEPS);
}

#[test]
fn vep_117_in_the_newest_release_is_in_pipeline_release_else_upstream_only() {
    let g = genome("vep", Opt::default());
    let rel = r#"{"tag": "v9.9.0", "pins": {"VEP_CACHE_RELEASE": "117"}}"#;
    let c = run_check(
        &g,
        &answers(&[("release", rel)]),
        &this_pins(),
        Some("3.66.0"),
    );
    let v = by_item(&c)["VEP_CACHE_RELEASE"];
    assert_eq!(v.class, Class::InPipelineRelease);
    assert_eq!(v.in_release, Some(("v9.9.0".into(), "117".into())));
    assert!(v.action.contains("v9.9.0"));
    let rel = r#"{"tag": "v9.9.0", "pins": {"VEP_CACHE_RELEASE": "116"}}"#;
    let c = run_check(
        &g,
        &answers(&[("release", rel)]),
        &this_pins(),
        Some("3.66.0"),
    );
    assert_eq!(by_item(&c)["VEP_CACHE_RELEASE"].class, Class::UpstreamOnly);
}

#[test]
fn pgs_files_newer_upstream_or_here() {
    let g = genome("pgs", Opt::default());
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    let p = by_item(&c)["pgs:PGS000001"];
    assert_eq!(p.class, Class::UpstreamOnly);
    assert_eq!(p.steps, ["24", "25", "26"]);
    let g = genome(
        "pgs-here",
        Opt {
            installed_pgs: Some("2026-09-01"),
            ..Opt::default()
        },
    );
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    assert_eq!(by_item(&c)["pgs:PGS000001"].class, Class::RerunReady);
    assert_eq!(c.rerun_ready_steps, ["24", "25", "26"]);
}

#[test]
fn what_cannot_be_compared_is_an_error() {
    let g = genome(
        "impossible",
        Opt {
            run_clinvar: Some("20260230"),
            ..Opt::default()
        },
    );
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    let cv = by_item(&c)["clinvar_file_date"];
    assert_eq!(cv.class, Class::Error);
    assert!(cv.error.as_deref().unwrap().contains("which ClinVar file"));
    // A run value missing from the manifest is no "nothing newer" either,
    // and is not called a failed lookup.
    let out = printed(&c);
    assert!(!out.contains("Nothing here is newer"), "{out}");
    assert!(out.contains("1 of 7 looked-up items failed"), "{out}");
    let g = genome(
        "nodate",
        Opt {
            run_clinvar: Some(""),
            ..Opt::default()
        },
    );
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    assert_eq!(by_item(&c)["clinvar_file_date"].class, Class::Error);
    let g = genome("latest", Opt::default());
    let c = run_check(
        &g,
        &answers(&[("PHARMCAT_IMAGE", r#"{"upstream": "latest"}"#)]),
        &this_pins(),
        Some("3.66.0"),
    );
    let ph = by_item(&c)["PHARMCAT_IMAGE"];
    assert_eq!(ph.class, Class::Error);
    assert!(ph.error.as_deref().unwrap().contains("names no release"));
    let c = run_check(&g, &answers(&[]), &this_pins(), None);
    let hl = by_item(&c)["hla_database"];
    assert_eq!(hl.class, Class::Error);
    assert!(hl.error.as_deref().unwrap().contains("HLA_DB_RELEASE"));
    let c = run_check(
        &g,
        &answers(&[("release", r#"{"pins": {}}"#)]),
        &this_pins(),
        Some("3.66.0"),
    );
    assert!(c.release.as_ref().is_err_and(|e| e.contains("tag")));
}

/// A server on 127.0.0.1 that answers every request with `status`, or the
/// PGS score answer and a HEAD with this `Last-Modified` when one is given.
fn serve(last_modified: Option<&'static str>) -> u16 {
    let l = TcpListener::bind("127.0.0.1:0").unwrap();
    let port = l.local_addr().unwrap().port();
    std::thread::spawn(move || {
        for mut st in l.incoming().flatten() {
            let mut r = BufReader::new(st.try_clone().unwrap());
            let mut line = String::new();
            r.read_line(&mut line).unwrap();
            loop {
                let mut h = String::new();
                if r.read_line(&mut h).unwrap_or(0) == 0 || h.trim().is_empty() {
                    break;
                }
            }
            let reply = match last_modified {
                None => "HTTP/1.1 500 Error\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
                    .to_owned(),
                Some(lm) if line.starts_with("HEAD") => {
                    format!(
                        "HTTP/1.1 200 OK\r\nLast-Modified: {lm}\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
                    )
                }
                Some(_) => {
                    let body = format!(
                        r#"{{"id": "PGS000001", "ftp_harmonized_scoring_files": {{"GRCh38": {{"positions": "http://127.0.0.1:{port}/f/PGS000001_hmPOS_GRCh38.txt.gz"}}}}}}"#
                    );
                    format!(
                        "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
                        body.len()
                    )
                }
            };
            let _ = st.write_all(reply.as_bytes());
            let mut rest = [0u8; 1];
            let _ = st.read(&mut rest);
        }
    });
    port
}

fn online(port: u16) -> Online {
    let mut o = answers::online(
        Pins::default(),
        "o/r",
        &format!("http://127.0.0.1:{port}/rest/score"),
        &format!("http://127.0.0.1:{port}"),
        &repo(),
    );
    o.client = og_fresh::http::Client::new(0);
    o.client.github = GitHub {
        api: format!("http://127.0.0.1:{port}"),
        token: None,
    };
    o
}

/// The online release and PGS lookups, the offline answers for the rest.
struct Mixed(Online, Offline);

impl Answers for Mixed {
    fn clinvar(&self) -> og_fresh::Lookup<Option<String>> {
        self.1.clinvar()
    }
    fn pinned(&self, key: &str) -> og_fresh::Lookup<Option<String>> {
        self.1.pinned(key)
    }
    fn pgs(&self, id: &str) -> og_fresh::Lookup<Option<String>> {
        self.0.pgs(id)
    }
    fn release(&self) -> og_fresh::Lookup<answers::Release> {
        self.0.release()
    }
    fn hosts(&self) -> Vec<String> {
        self.0.hosts()
    }
    fn offline(&self) -> bool {
        false
    }
}

#[test]
fn a_failed_lookup_is_an_error_and_the_command_exits_1() {
    let g = genome("fail", Opt::default());
    let c = run_check(
        &g,
        &answers(&[("PHARMCAT_IMAGE", r#"{"error": "HTTP 500"}"#)]),
        &this_pins(),
        Some("3.66.0"),
    );
    let bad = by_item(&c)["PHARMCAT_IMAGE"];
    assert_eq!(bad.class, Class::Error);
    assert!(bad.error.as_deref().unwrap().contains("500"));
    let port = serve(None);
    let m = Mixed(online(port), answers(&[]));
    let c = run_check(&g, &m, &this_pins(), Some("3.66.0"));
    let it = by_item(&c);
    assert_eq!(it["pgs:PGS000001"].class, Class::Error);
    assert!(
        it["pgs:PGS000001"]
            .error
            .as_deref()
            .unwrap()
            .contains("500")
    );
    assert_eq!(it["VEP_CACHE_RELEASE"].class, Class::Error);
    assert_eq!(c.hosts, [format!("127.0.0.1:{port}")]);
    let p = tmp("a500").join("a500.json");
    let text = fs::read_to_string(fix("offline.json")).unwrap().replace(
        r#""PHARMCAT_IMAGE": {"upstream": "3.4.0"}"#,
        r#""PHARMCAT_IMAGE": {"error": "HTTP 500"}"#,
    );
    fs::write(&p, text).unwrap();
    let (rc, _, _) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&p),
    ]);
    assert_eq!(rc, 1);
}

#[test]
fn a_malformed_last_modified_of_a_pgs_file_is_an_error_not_a_crash() {
    let g = genome("lastmod", Opt::default());
    let m = Mixed(online(serve(Some("not a date"))), answers(&[]));
    let c = run_check(&g, &m, &this_pins(), Some("3.66.0"));
    let p = by_item(&c)["pgs:PGS000001"];
    assert_eq!(p.class, Class::Error);
    assert!(
        p.error.as_deref().unwrap().contains("Last-Modified"),
        "{p:?}"
    );
    let ok = Mixed(
        online(serve(Some("Mon, 05 Oct 2026 10:00:00 GMT"))),
        answers(&[]),
    );
    assert_eq!(ok.pgs("PGS000001").unwrap().as_deref(), Some("20261005"));
}

#[test]
fn state_json_is_replaced_whole_and_log_tsv_only_grows() {
    let g = genome("files", Opt::default());
    let off = fix("offline.json");
    let args = [
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
    ];
    cli(&args);
    let d = g.sample().join("recheck");
    let first = fs::read_to_string(d.join("log.tsv")).unwrap();
    cli(&args);
    let log = fs::read_to_string(d.join("log.tsv")).unwrap();
    let mut names: Vec<String> = fs::read_dir(&d)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert!(log.starts_with(&first) && log.lines().count() > first.lines().count());
    assert!(log.starts_with("utc\tevent\t"));
    assert_eq!(names, ["log.tsv", "state.json"]);
    let state = fs::read_to_string(d.join("state.json")).unwrap();
    assert!(state.contains("\"sample\": \"S1\"") && state.ends_with("}\n"));
}

/// The run lock of `sample_dir`, taken by process `pid` on `host`: "" is a
/// lock of an older version, which names no computer.
fn run_lock(sample_dir: &Path, pid: u32, host: &str) {
    let lock = sample_dir.join(".run-all.lock");
    fs::create_dir_all(&lock).unwrap();
    fs::write(lock.join("pid"), format!("{pid}\n")).unwrap();
    if !host.is_empty() {
        fs::write(lock.join("host"), format!("{host}\n")).unwrap();
    }
}

/// The ID of a process that has ended.
fn ended_process() -> u32 {
    let mut c = std::process::Command::new("true").spawn().unwrap();
    c.wait().unwrap();
    c.id()
}

/// A status without an end record is a run that goes on only when its lock
/// says so. A run that was killed, or cut off by a power loss, is replayed: it
/// must not block its sample for ever. One that nothing here can judge stays
/// safe, and the message gives the way out.
#[test]
fn rerun_refuses_a_live_or_unknown_run_and_replays_one_that_was_cut_off() {
    let open = |name: &str| {
        let g = genome(
            &format!("open-{name}"),
            Opt {
                running: true,
                ..Opt::default()
            },
        );
        let ran = g.root.parent().unwrap().join("ran");
        stub_run_all(&g, &format!("touch '{}'", s(&ran)));
        (g, ran)
    };
    let rerun = |g: &Genome, name: &str| {
        let off = answers_file(&format!("open-{name}-a"), &[]);
        cli(&[
            "--sample",
            "S1",
            "--genome-dir",
            s(&g.root),
            "--offline",
            s(&off),
            "--rerun",
        ])
    };
    let elsewhere = "b0 none 0123456789ab box-b";
    let me = std::process::id();
    for (name, lock, want) in [
        ("live", Some((me, "")), "a run of S1 is going on"),
        ("elsewhere", Some((me, elsewhere)), "(box-b)"),
        ("no-lock", None, "no run lock says whether it still goes on"),
    ] {
        let (g, ran) = open(name);
        if let Some((pid, host)) = lock {
            run_lock(&g.sample(), pid, host);
        }
        let (rc, out, err) = rerun(&g, name);
        assert_eq!(rc, 3, "{name}: {out}{err}");
        assert!(err.contains(want), "{name}: {err}");
        assert_eq!(
            err.contains("start run-all.sh for S1 again"),
            name != "live",
            "{name}: {err}"
        );
        assert_eq!(err.contains("is going on"), name == "live", "{name}: {err}");
        assert!(!ran.exists(), "{name}: run-all.sh ran");
    }
    let (g, ran) = open("cut-off");
    run_lock(&g.sample(), ended_process(), "");
    let (rc, out, err) = rerun(&g, "cut-off");
    assert_eq!(rc, 0, "{out}{err}");
    assert!(ran.exists(), "run-all.sh did not run: {out}");
}

/// One sample's run that was cut off long ago must not block a ClinVar
/// refresh for every other sample. A live one, and one that nothing here can
/// judge, do.
///
/// Each case refreshes a genome folder of its own, once. So no case meets the
/// lock of a refresh before it: a child that another test starts at that
/// moment inherits the lock, and holds it until its exec.
#[test]
fn a_run_that_was_cut_off_does_not_block_a_clinvar_refresh() {
    let refresh = |name: &str, pid: Option<u32>| {
        let g = genome(name, Opt::default());
        let other = g.root.join("S2");
        fs::create_dir_all(other.join("logs")).unwrap();
        fs::write(
            other.join("logs/run_status.tsv"),
            "meta\tstarted_epoch\t1000\n",
        )
        .unwrap();
        if let Some(pid) = pid {
            run_lock(&other, pid, "");
        }
        let setup = g.root.parent().unwrap().join("setup.sh");
        og_io::write_executable_script(&setup, "#!/bin/sh\nexit 0\n", 0o755).unwrap();
        crate::rerun::refresh_clinvar(&g.root, &setup, &steps()).unwrap()
    };
    for (name, pid, want) in [
        (
            "refresh-unknown",
            None,
            "the last run of S2 has no end record",
        ),
        (
            "refresh-live",
            Some(std::process::id()),
            "a run of S2 is going on",
        ),
    ] {
        let (rc, why) = refresh(name, pid);
        let why = why.unwrap_or_default();
        assert_eq!(rc, 3, "{name}: {why}");
        assert!(why.contains(want), "{name}: {why}");
    }
    assert_eq!(refresh("refresh-cut-off", Some(ended_process())), (0, None));
}

#[test]
fn rerun_refuses_while_another_rerun_holds_the_lock() {
    let g = genome("lock", Opt::default());
    fs::create_dir_all(g.sample().join("recheck")).unwrap();
    let held = fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(g.sample().join("recheck/rerun.lock"))
        .unwrap();
    held.try_lock().unwrap();
    let off = fix("offline.json");
    let (rc, _, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    assert_eq!(rc, 3);
    assert!(err.contains("another --rerun"), "{err}");
}

#[test]
fn after_rerun_the_check_is_taken_again_on_the_manifest_the_rerun_wrote() {
    let base = tmp("after");
    let newman = base.join("new_manifest.tsv");
    let text: String = fs::read_to_string(fix("run_manifest.tsv"))
        .unwrap()
        .lines()
        .map(|l| {
            if l.starts_with("data\tclinvar_file_date\t") {
                "data\tclinvar_file_date\t20261005 (clinvar/clinvar_pathogenic_chr.vcf.gz)\n"
                    .to_owned()
            } else {
                format!("{l}\n")
            }
        })
        .collect();
    fs::write(&newman, text).unwrap();
    let g = genome("after-g", Opt::default());
    stub_run_all(&g, &format!("cp '{}' '{}'", s(&newman), s(&g.manifest())));
    gz(
        &g.root.join("clinvar/clinvar_pathogenic_chr.vcf.gz"),
        "##fileformat=VCFv4.1\n##fileDate=20261005\n#CHROM\n",
    );
    let off = fix("offline.json");
    let (rc, out, _) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    assert_eq!(rc, 0, "{out}");
    let st = fs::read_to_string(g.sample().join("recheck/state.json")).unwrap();
    let v = pycompat::json::loads(&st).unwrap();
    let items = match pycompat::value::get(&v, "items").unwrap().unwrap() {
        Value::Array(a) => a.clone(),
        _ => unreachable!(),
    };
    let cv = &items[0];
    assert_eq!(
        pycompat::value::get(cv, "class").unwrap(),
        Some(&Value::Str("no-newer-release".into()))
    );
    assert_eq!(
        pycompat::value::get(cv, "ran_with").unwrap(),
        Some(&Value::Str("20261005".into()))
    );
    let rerun = pycompat::value::get(&v, "rerun").unwrap().unwrap();
    assert_eq!(
        pycompat::value::get(rerun, "rc").unwrap(),
        Some(&Value::Int(0))
    );
    let log = fs::read_to_string(g.sample().join("recheck/log.tsv")).unwrap();
    assert!(log.contains("\trerun-start\t") && log.contains("\trerun-end\t"));
}

/// `run-all.sh` stops before the replay when another run has started since. The
/// files are that run's then, and none of its results is one of the replay. A
/// replay that did start and failed is recorded with its exit code.
#[test]
fn a_replay_that_run_all_refused_gets_no_result_of_the_newer_run() {
    let newer = "meta\\tstarted_epoch\\t2000\\nmeta\\tfinished_utc\\t2026-09-03 12:00:00 UTC\\n";
    let replay = |name: &str, status: &str, rc: u8| {
        let g = genome(&format!("refused-{name}"), Opt::default());
        // The status file, and a manifest that names the ClinVar file installed here.
        stub_run_all(
            &g,
            &format!(
                "# writes rerun_of\nprintf '{status}' > '{}'\nsed 's/^data\tclinvar_file_date\t.*/data\tclinvar_file_date\t20261005 (x)/' '{1}' > '{1}.new'\nmv '{1}.new' '{1}'\nexit {rc}",
                s(&g.status()),
                s(&g.manifest())
            ),
        );
        gz(
            &g.root.join("clinvar/clinvar_pathogenic_chr.vcf.gz"),
            "##fileformat=VCFv4.1\n##fileDate=20261005\n#CHROM\n",
        );
        let (got, out, err) = cli(&[
            "--sample",
            "S1",
            "--genome-dir",
            s(&g.root),
            "--offline",
            s(&fix("offline.json")),
            "--rerun",
        ]);
        let state = fs::read_to_string(g.sample().join("recheck/state.json")).unwrap();
        let state = pycompat::json::loads(&state).unwrap();
        let ran = pycompat::value::get(&state, "rerun")
            .unwrap()
            .and_then(|r| pycompat::value::get(r, "rc").ok().flatten().cloned());
        let log = fs::read_to_string(g.sample().join("recheck/log.tsv")).unwrap();
        (got, format!("{out}{err}"), ran, log)
    };
    // The newer run, and one that is itself the replay of another run.
    for (name, row) in [("newer", ""), ("other", "meta\\trerun_of\\t900\\n")] {
        let (rc, said, ran, log) = replay(name, &format!("{newer}{row}"), 1);
        assert_eq!(rc, 1, "{name}: {said}");
        assert!(said.contains("did not start the replay"), "{name}: {said}");
        assert!(!said.contains("Predicted steps"), "{name}: {said}");
        assert_eq!(ran, None, "{name}: a rerun is recorded");
        assert!(!log.contains("\trerun-end\t"), "{name}: {log}");
        assert!(log.contains("\trerun-not-run\t\trc 1\t"), "{name}: {log}");
    }
    let own = format!("{newer}meta\\trerun_of\\t1000\\n");
    let (rc, said, ran, log) = replay("own", &own, 4);
    assert_eq!(rc, 4, "{said}");
    assert_eq!(ran, Some(Value::Int(4)), "{said}");
    assert!(log.contains("\trerun-end\t\trc 4\t"), "{log}");
}

#[test]
fn refresh_clinvar_refuses_while_another_sample_runs_or_a_run_holds_the_lock() {
    let base = tmp("refresh");
    let ran = base.join("ran");
    let setup = base.join("setup.sh");
    og_io::write_executable_script(
        &setup,
        &format!("#!/bin/sh\necho \"$@\" >> '{}'\n", s(&ran)),
        0o755,
    )
    .unwrap();
    let g = genome("refresh-g", Opt::default());
    fs::create_dir_all(g.root.join("S2/logs")).unwrap();
    fs::write(
        g.root.join("S2/logs/run_status.tsv"),
        "meta\tstarted_epoch\t1000\nmeta\tstarted_utc\t2026-09-02 10:00:00 UTC\n",
    )
    .unwrap();
    let off = fix("offline.json");
    let args = [
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
        "--refresh-clinvar",
        "--setup-script",
        s(&setup),
    ];
    let (rc, _, err) = cli(&args);
    assert_eq!(rc, 3);
    assert!(err.contains("S2"), "{err}");
    assert!(!ran.exists());
    fs::remove_dir_all(g.root.join("S2")).unwrap();
    let held = fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(g.root.join(CLINVAR_LOCK))
        .unwrap();
    // Blocking: a child of another test thread may hold a copy of this
    // file's lock from the call above until it execs.
    held.lock_shared().unwrap();
    let (rc, _, err) = cli(&args);
    assert_eq!(rc, 3);
    assert!(err.contains(".refresh.lock"), "{err}");
    assert!(!ran.exists());
}

/// A shell line that appends `held` or `free` to `out`: whether another
/// process can take a shared `flock(2)` on `lock`, as `flock(1)` in
/// `run-all.sh` takes it, asking `tries` times: a lock copied into a child
/// of another test thread between its fork and its exec must not read as
/// held.
fn probe(lock: &str, out: &Path, tries: u32) -> String {
    format!(
        "perl -e 'use Fcntl qw(:flock); for (1..{tries}) {{ open(F, \">>\", $ARGV[0]) or die; if (flock(F, LOCK_SH | LOCK_NB)) {{ print \"free\\n\"; exit }} close F; select(undef, undef, undef, 0.02) }} print \"held\\n\"' \"{lock}\" >> '{}'",
        s(out)
    )
}

#[test]
fn refresh_clinvar_holds_the_lock_while_setup_refreshes_and_lets_it_go_before_the_replay() {
    let base = tmp("refresh-held");
    let seen = base.join("seen");
    let setup = base.join("setup.sh");
    og_io::write_executable_script(
        &setup,
        &format!(
            "#!/bin/sh\n{}\n",
            probe("$3/clinvar/.refresh.lock", &seen, 1)
        ),
        0o755,
    )
    .unwrap();
    let g = genome("refresh-held-g", newer_clinvar_here());
    stub_run_all(&g, &probe(s(&g.root.join(CLINVAR_LOCK)), &seen, 20));
    let off = fix("offline.json");
    let (rc, out, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
        "--refresh-clinvar",
        "--setup-script",
        s(&setup),
    ]);
    assert_eq!(rc, 0, "{out}{err}");
    assert_eq!(fs::read_to_string(&seen).unwrap(), "held\nfree\n");
}

#[test]
fn the_rerun_comparison_names_each_difference() {
    let st = steps();
    let cmp = compare(
        &["06".into(), "13".into(), "14".into()],
        vec!["06".into(), "07".into()],
        &st,
    );
    assert_eq!(cmp.redone, ["06", "07"]);
    assert_eq!(cmp.predicted_not_redone, ["13"]);
    assert_eq!(cmp.redone_not_predicted, ["07"]);
    assert_eq!(cmp.not_redone_script_steps, ["14"]);
}

#[test]
fn launch_dir_gives_the_last_command_with_resume() {
    let d = tmp("launch");
    fs::create_dir_all(d.join(".nextflow")).unwrap();
    fs::write(
        d.join(".nextflow/history"),
        "2026-09-01 10:00:00\t1h\tfirst_run\tOK\tabc\tsess1\tnextflow run main.nf --input a.csv\n\
         2026-09-02 10:00:00\t2h\tlast_run\tOK\tabc\tsess2\tnextflow run main.nf --input b.csv\n",
    )
    .unwrap();
    assert_eq!(
        launch_dir_command(&d).as_deref(),
        Some("nextflow run main.nf --input b.csv -resume")
    );
    fs::write(
        d.join(".nextflow/history"),
        "2026-09-02 10:00:00\t2h\tlast_run\tOK\tabc\tsess2\tnextflow run main.nf --input 'data -resume old.csv'\n",
    )
    .unwrap();
    assert_eq!(
        launch_dir_command(&d).as_deref(),
        Some("nextflow run main.nf --input 'data -resume old.csv' -resume")
    );
    let (rc, _, err) = cli(&["--launch-dir", s(&tmp("empty"))]);
    assert_eq!(rc, 2);
    assert!(err.contains("no .nextflow/history"));
}

fn with(k: &str, v: &str) -> IndexMap<String, String> {
    let mut p = this_pins();
    p.insert(k.into(), v.into());
    p
}

#[test]
fn a_new_digest_at_the_same_tag_is_rerun_ready() {
    let reference = this_pins()["PHARMCAT_IMAGE"].clone();
    let (d1, d2) = (
        format!("{reference}@sha256:{}", "a".repeat(64)),
        format!("{reference}@sha256:{}", "b".repeat(64)),
    );
    let g = genome("digest", Opt::default());
    g.add_manifest(&[("MEGANE_IMAGE", &d1)]);
    let new = run_check(
        &g,
        &answers(&[]),
        &with("MEGANE_IMAGE", &d2),
        Some("3.66.0"),
    );
    let same = run_check(
        &g,
        &answers(&[]),
        &with("MEGANE_IMAGE", &d1),
        Some("3.66.0"),
    );
    let mg = by_item(&new)["MEGANE_IMAGE"];
    assert_eq!(mg.class, Class::RerunReady);
    assert!(mg.steps.iter().any(|x| x == "50"));
    assert_eq!(mg.refs.as_ref().unwrap().1.as_deref(), Some(d2.as_str()));
    assert_eq!(by_item(&same)["MEGANE_IMAGE"].class, Class::NoNewerRelease);

    let gp = genome("digest-pharmcat", Opt::default());
    let man: String = fs::read_to_string(gp.manifest())
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("version\tPHARMCAT_IMAGE\t"))
        .map(|l| format!("{l}\n"))
        .collect();
    fs::write(
        gp.manifest(),
        man + &format!("version\tPHARMCAT_IMAGE\t{d1}\n"),
    )
    .unwrap();
    let ph = run_check(
        &gp,
        &answers(&[]),
        &with("PHARMCAT_IMAGE", &d2),
        Some("3.66.0"),
    );
    let ph1 = run_check(
        &gp,
        &answers(&[]),
        &with("PHARMCAT_IMAGE", &d1),
        Some("3.66.0"),
    );
    let item = by_item(&ph)["PHARMCAT_IMAGE"].clone();
    assert_eq!(item.class, Class::RerunReady);
    assert_eq!(by_item(&ph1)["PHARMCAT_IMAGE"].class, Class::NoNewerRelease);
    let mut one = ph.clone();
    one.items = vec![item];
    one.affected_steps = vec![];
    let mut text = Vec::new();
    print_check(&one, &mut text).unwrap();
    assert!(
        String::from_utf8(text)
            .unwrap()
            .contains("same tag, new image")
    );
}

#[test]
fn a_pin_with_no_lookup_the_manifest_lacks_is_unknown_and_exits_0() {
    let d1 = format!(
        "{}@sha256:{}",
        this_pins()["PHARMCAT_IMAGE"],
        "a".repeat(64)
    );
    let g = genome("unknown", Opt::default());
    let c = run_check(
        &g,
        &answers(&[]),
        &with("MEGANE_IMAGE", &d1),
        Some("3.66.0"),
    );
    let mu = by_item(&c)["MEGANE_IMAGE"];
    assert_eq!(mu.class, Class::Unknown);
    assert!(!c.affected_steps.iter().any(|x| x == "50"));
    assert!(!c.rerun_ready_steps.iter().any(|x| x == "50"));
    assert!(mu.action.contains("older version"));
    assert_eq!(c.errors(), 0);
}

#[test]
fn a_pin_read_only_by_a_step_the_run_did_not_run_is_left_out() {
    let d1 = format!(
        "{}@sha256:{}",
        this_pins()["PHARMCAT_IMAGE"],
        "a".repeat(64)
    );
    let d2 = format!(
        "{}@sha256:{}",
        this_pins()["PHARMCAT_IMAGE"],
        "b".repeat(64)
    );
    // A default run (no TOOLS): run-all.sh writes rows for the steps it ran
    // and none for step 50.
    let gd = genome("not-in-tools", Opt::default());
    gd.add_manifest(&[("MEGANE_IMAGE", &d1)]);
    gd.add_steps(&[("06", "planned"), ("06", "ok")]);
    let nd = run_check(
        &gd,
        &answers(&[]),
        &with("MEGANE_IMAGE", &d2),
        Some("3.66.0"),
    );
    assert!(!by_item(&nd).contains_key("MEGANE_IMAGE"));
    assert!(!nd.rerun_ready_steps.iter().any(|x| x == "50"));
    let gs = genome("skipped", Opt::default());
    gs.add_manifest(&[("MEGANE_IMAGE", &d1)]);
    gs.add_steps(&[("06", "ok"), ("50", "skipped (no BAM)")]);
    let sk = run_check(
        &gs,
        &answers(&[]),
        &with("MEGANE_IMAGE", &d2),
        Some("3.66.0"),
    );
    assert!(!by_item(&sk).contains_key("MEGANE_IMAGE"));
    let gr = genome("ran", Opt::default());
    gr.add_manifest(&[("MEGANE_IMAGE", &d1)]);
    gr.add_steps(&[("06", "ok"), ("50", "planned"), ("50", "ok")]);
    let rn = run_check(
        &gr,
        &answers(&[]),
        &with("MEGANE_IMAGE", &d2),
        Some("3.66.0"),
    );
    assert_eq!(by_item(&rn)["MEGANE_IMAGE"].class, Class::RerunReady);
}

/// A catalog step 09 leaves beside its calls, as og str catalog writes it.
fn step_09_ran_on(g: &Genome, catalog: Option<&str>) {
    let d = g.sample().join("expansion_hunter");
    fs::create_dir_all(&d).unwrap();
    if let Some(c) = catalog {
        fs::write(d.join("S1_eh_catalog.json"), c).unwrap();
    }
}

/// STRchive's release decides which repeats steps 09 and 09b size and how
/// they grade them. A run on ExpansionHunter's own 31 loci read none of it,
/// though its manifest holds every pin of versions.env.
#[test]
fn a_newer_strchive_catalog_redoes_the_repeat_steps_of_a_run_that_read_it() {
    let pins = [
        ("STRCHIVE_VERSION", "v1.0.0", "v2.0.0"),
        ("STRCHIVE_EH_SHA256", "aaaa", "bbbb"),
        ("STRCHIVE_LOCI_SHA256", "cccc", "dddd"),
    ];
    let ran: Vec<(&str, &str)> = pins.iter().map(|(k, old, _)| (*k, *old)).collect();
    let mut newer = this_pins();
    newer.extend(
        pins.iter()
            .map(|(k, _, new)| ((*k).to_owned(), (*new).to_owned())),
    );
    let strchive = "[\n {\n  \"LocusId\": \"HTT\",\n  \"Source\": \"STRchive\"\n }\n]\n";
    let g = genome("strchive", Opt::default());
    g.add_manifest(&ran);
    step_09_ran_on(&g, Some(strchive));
    let c = run_check(&g, &answers(&[]), &newer, Some("3.66.0"));
    for (k, old, new) in pins {
        let item = by_item(&c)[k].clone();
        assert_eq!(item.class, Class::RerunReady, "{k}");
        assert_eq!(item.ran_with.as_deref(), Some(old));
        assert_eq!(item.installed.as_deref(), Some(new));
        assert!(
            item.action.contains("./scripts/setup.sh"),
            "{}",
            item.action
        );
    }
    assert_eq!(c.rerun_ready_steps, ["09", "09b", "24", "39"]);
    // The table of the loci alone, at the same release, counts too.
    let mut loci = this_pins();
    loci.extend(ran.iter().map(|(k, v)| ((*k).to_owned(), (*v).to_owned())));
    loci.insert("STRCHIVE_LOCI_SHA256".into(), "dddd".into());
    let c = run_check(&g, &answers(&[]), &loci, Some("3.66.0"));
    assert_eq!(by_item(&c)["STRCHIVE_VERSION"].class, Class::NoNewerRelease);
    assert_eq!(c.rerun_ready_steps, ["09", "09b", "24", "39"]);

    // The image's own loci: step 09 leaves no catalog, run-all.sh the copy it
    // took out of the image. EH_CATALOG can name a catalog of the user's.
    for (name, catalog) in [
        ("bundled", None),
        (
            "bundled-run-all",
            Some("[\n {\n  \"LocusId\": \"HTT\"\n }\n]\n"),
        ),
        (
            "own",
            Some("[{\"LocusId\": \"X\", \"Source\": \"mine\"}]\n"),
        ),
    ] {
        let g = genome(name, Opt::default());
        g.add_manifest(&ran);
        step_09_ran_on(&g, catalog);
        let c = run_check(&g, &answers(&[]), &newer, Some("3.66.0"));
        assert!(
            !c.items.iter().any(|i| i.item.starts_with(STRCHIVE_PINS)),
            "{name}: a STRchive pin counts as used"
        );
        assert_eq!(c.rerun_ready_steps, Vec::<String>::new(), "{name}");
    }
}

/// The ACMG list and the carrier list ship with the checkout: a release that
/// changes one changes the reports, and the carrier list the couple screen.
#[test]
fn a_gene_table_another_release_ships_makes_its_steps_rerun_ready() {
    for (key, want) in [
        ("acmg_sf_table", vec!["24"]),
        ("carrier_genes_table", vec!["24", "39"]),
    ] {
        let g = genome(key, Opt::default());
        let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
        assert_eq!(by_item(&c)[key].class, Class::NoNewerRelease);
        let man = fs::read_to_string(g.manifest()).unwrap();
        let now = by_item(&c)[key].installed.clone().unwrap();
        fs::write(g.manifest(), man.replace(&now, &"0".repeat(64))).unwrap();
        let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
        let item = by_item(&c)[key];
        assert_eq!(item.class, Class::RerunReady);
        assert!(item.action.starts_with("rerun: "), "{}", item.action);
        assert_eq!(c.rerun_ready_steps, want, "{key}");
        // A run of an older version recorded no digest: unknown, not "no newer".
        let man: String = man
            .lines()
            .filter(|l| !l.contains(key))
            .map(|l| format!("{l}\n"))
            .collect();
        fs::write(g.manifest(), man).unwrap();
        let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
        assert_eq!(by_item(&c)[key].class, Class::Unknown);
        assert_eq!(c.rerun_ready_steps, Vec::<String>::new());
        assert_eq!(c.errors(), 0);
    }
    // A checkout without its table cannot be compared, and says so.
    let g = genome("no-table", Opt::default());
    let c = check(
        "S1",
        &g.root,
        &answers(&[]),
        &steps(),
        &Here {
            pins: &this_pins(),
            hla: Some("3.66.0"),
            tables: &shipped_tables(Path::new("/nonexistent-checkout")),
        },
    );
    assert_eq!(by_item(&c)["acmg_sf_table"].class, Class::Error);
    assert_eq!(c.errors(), 2);
}

/// Every run writes the digest of the carrier list, also one whose couple
/// screen waited for the partner's files. A couple table from before that run
/// can be of an older list, so the check must not call the list current.
#[test]
fn a_couple_table_older_than_a_run_without_the_screen_is_not_called_current() {
    let waiting = "skipped (waiting: S2 has no ClinVar hits)";
    for (name, step, after_run, want) in [
        ("old", waiting, Some(false), Class::Unknown),
        ("made-after", waiting, Some(true), Class::NoNewerRelease),
        ("no-couple", waiting, None, Class::NoNewerRelease),
        ("screened", "ok", Some(false), Class::NoNewerRelease),
    ] {
        let g = genome(&format!("couple-{name}"), Opt::default());
        g.add_steps(&[("06", "ok"), ("24", "ok"), ("39", step)]);
        if let Some(after) = after_run {
            let run = fs::metadata(g.status()).unwrap().modified().unwrap();
            let by = std::time::Duration::from_secs(60);
            fs::create_dir_all(g.sample().join("couple")).unwrap();
            fs::File::create(g.sample().join("couple/S1_couple_carrier.tsv"))
                .unwrap()
                .set_modified(if after { run + by } else { run - by })
                .unwrap();
        }
        let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
        let item = by_item(&c)["carrier_genes_table"];
        assert_eq!(item.class, want, "{name}");
        assert_eq!(
            item.action.contains("39-couple.sh"),
            want == Class::Unknown,
            "{name}: {}",
            item.action
        );
        assert_eq!(c.rerun_ready_steps, Vec::<String>::new(), "{name}");
    }
}

/// Step 24 alone writes the manifest again, with the digest of today's carrier
/// list. The status still says that step 39 ran, but its table is of the run
/// before, so the list of the manifest says nothing of it.
#[test]
fn a_manifest_that_step_24_alone_wrote_does_not_make_an_older_couple_table_current() {
    let g = genome("couple-report-alone", Opt::default());
    g.add_steps(&[("06", "ok"), ("24", "ok"), ("39", "ok")]);
    let run = fs::metadata(g.status()).unwrap().modified().unwrap();
    let minute = std::time::Duration::from_secs(60);
    fs::create_dir_all(g.sample().join("couple")).unwrap();
    let table = g.sample().join("couple/S1_couple_carrier.tsv");
    fs::File::create(table)
        .unwrap()
        .set_modified(run - minute)
        .unwrap();
    fs::OpenOptions::new()
        .append(true)
        .open(g.manifest())
        .unwrap()
        .set_modified(run + minute)
        .unwrap();
    let c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    let item = by_item(&c)["carrier_genes_table"];
    assert_ne!(item.class, Class::NoNewerRelease, "{item:?}");
}

/// Steps 50 to 53 read pins of versions.env that change what they find: a
/// bump of each must mark its step and the report, and nothing else.
const OPT_IN_PINS: &[(&str, &str)] = &[
    ("MEGANE_IMAGE", "50"),
    ("MOCHA_PANEL_VERSION", "51"),
    ("MOCHA_IMAGE", "51"),
    ("VNTYPER_IMAGE", "52"),
    ("LOCITYPER_PANEL_VERSION", "53"),
    ("LOCITYPER_IMAGE", "53"),
];

fn pins_ok(steps: &[Step]) -> bool {
    OPT_IN_PINS.iter().all(|(k, n)| {
        let mut got = affected_steps(steps, &[k]);
        got.sort();
        let mut want = vec![(*n).to_owned(), REPORT_STEP.to_owned()];
        want.sort();
        got == want
    })
}

#[test]
fn a_bumped_pin_of_steps_50_to_53_marks_its_step() {
    let st = steps();
    assert!(pins_ok(&st));
    let blank: Vec<Step> = st
        .iter()
        .cloned()
        .map(|mut x| {
            if x.step == "53" {
                x.reads.clear();
            }
            x
        })
        .collect();
    assert!(!pins_ok(&blank), "passed with row 53 without reads");
    let no_report: Vec<Step> = st
        .iter()
        .filter(|x| x.step != REPORT_STEP)
        .cloned()
        .collect();
    assert!(!pins_ok(&no_report), "passed without the report step");
}

#[test]
fn a_run_on_an_older_locityper_panel_names_step_53_rerun_ready() {
    let g = genome("53", Opt::default());
    g.add_manifest(&[("LOCITYPER_PANEL_VERSION", "panel-1.0")]);
    let c = run_check(
        &g,
        &answers(&[]),
        &with("LOCITYPER_PANEL_VERSION", "panel-2.0"),
        Some("3.66.0"),
    );
    let same = run_check(
        &g,
        &answers(&[]),
        &with("LOCITYPER_PANEL_VERSION", "panel-1.0"),
        Some("3.66.0"),
    );
    assert!(c.rerun_ready_steps.iter().any(|x| x == "53"));
    assert!(!same.rerun_ready_steps.iter().any(|x| x == "53"));
    assert!(
        by_item(&c)["LOCITYPER_PANEL_VERSION"]
            .action
            .contains("./scripts/setup.sh --locityper-data $GENOME_DIR")
    );
}

#[test]
fn a_run_on_an_older_cyrius_names_step_21_and_its_own_setup_option() {
    let g = genome("21", Opt::default());
    g.add_manifest(&[("CYRIUS_VERSION", "1.0")]);
    let check = |v| {
        run_check(
            &g,
            &answers(&[]),
            &with("CYRIUS_VERSION", v),
            Some("3.66.0"),
        )
    };
    let c = check("2.0");
    assert!(c.rerun_ready_steps.iter().any(|x| x == "21"));
    assert!(!check("1.0").rerun_ready_steps.iter().any(|x| x == "21"));
    let action = &by_item(&c)["CYRIUS_VERSION"].action;
    assert!(
        action.contains("./scripts/setup.sh --cyrius $GENOME_DIR"),
        "{action}"
    );
}

/// Step 05's AnnotSV bundle grades every SV class, and the class 4 and 5
/// SVs reach the secondary findings: a new bundle pin (or AnnotSV image)
/// marks step 05, what reads its output, and the report.
#[test]
fn a_run_on_an_older_annotsv_bundle_names_step_05_rerun_ready() {
    for (key, old, new) in [
        (ANNOTSV_BUNDLE_KEY, "3.4", "3.5"),
        (
            "ANNOTSV_IMAGE",
            "quay.io/biocontainers/annotsv:3.5.9--h0_0",
            "quay.io/biocontainers/annotsv:3.5.10--h0_0",
        ),
    ] {
        let g = genome(&format!("05-{key}"), Opt::default());
        g.add_manifest(&[(key, old)]);
        let c = run_check(&g, &answers(&[]), &with(key, new), Some("3.66.0"));
        let same = run_check(&g, &answers(&[]), &with(key, old), Some("3.66.0"));
        assert_eq!(by_item(&c)[key].class, Class::RerunReady, "{key}");
        for s in ["05", REPORT_STEP] {
            assert!(c.rerun_ready_steps.iter().any(|x| x == s), "{key}: {s}");
        }
        assert!(!same.rerun_ready_steps.iter().any(|x| x == "05"), "{key}");
    }
    let g = genome("05-action", Opt::default());
    g.add_manifest(&[(ANNOTSV_BUNDLE_KEY, "3.4")]);
    let c = run_check(
        &g,
        &answers(&[]),
        &with(ANNOTSV_BUNDLE_KEY, "3.5"),
        Some("3.66.0"),
    );
    let action = &by_item(&c)[ANNOTSV_BUNDLE_KEY].action;
    assert!(
        action.contains("move $GENOME_DIR/annotsv_annotations aside"),
        "{action}"
    );
    assert!(
        action.contains("./scripts/setup.sh --annotsv-data $GENOME_DIR"),
        "{action}"
    );
}

#[test]
fn usage_errors_exit_2() {
    assert_eq!(
        cli(&["--sample", "S1", "--genome-dir", "/nonexistent"]).0,
        2
    );
    assert_eq!(
        cli(&["--sample", "S1", "--genome-dir", "/x", "--refresh-clinvar"]).0,
        2
    );
    assert_eq!(cli(&["--bogus"]).0, 2);
    assert_eq!(
        cli(&["--affected", "clinvar_file_date"]).1,
        format!("{}\n", CLINVAR_STEPS.join(" "))
    );
    assert_eq!(PGS_API, "https://www.pgscatalog.org/rest/score");
}

#[test]
fn small_readers() {
    assert_eq!(date8("2026-10-05").as_deref(), Some("20261005"));
    assert_eq!(date8("20260230"), None);
    assert_eq!(date8("x"), None);
    assert_eq!(
        pgs_field("pgs_id=P;HmPOS_date=2022-07-29", "HmPOS_date").as_deref(),
        Some("2022-07-29")
    );
    assert!(key_matches("pgs:PGS1", "pgs:*@self") && !key_matches("pgsx", "pgs:*"));
    assert_eq!(
        pin_value("A_IMAGE", Some("r/x:1.2@sha256:a")).as_deref(),
        Some("1.2")
    );
    assert_eq!(
        pin_value("hla_database", Some("IPD-IMGT/HLA 3.66.0")).as_deref(),
        Some("3.66.0")
    );
}

#[test]
fn state_json_written_item_by_item_is_byte_for_byte_the_whole_document() {
    use crate::files::{write_check, write_json};
    let g = genome("stream", Opt::default());
    let mut c = run_check(&g, &answers(&[]), &this_pins(), Some("3.66.0"));
    let d = tmp("stream-out");
    let same = |c: &Check, name: &str| {
        let (a, b) = (
            d.join(format!("{name}-whole.json")),
            d.join(format!("{name}-items.json")),
        );
        write_json(&a, &c.to_json()).unwrap();
        write_check(&b, c).unwrap();
        let (a, b) = (
            fs::read_to_string(a).unwrap(),
            fs::read_to_string(b).unwrap(),
        );
        assert_eq!(a, b, "{name}");
        a
    };
    let text = same(&c, "items");
    assert!(
        text.contains("\n  {\n   \"item\": \"clinvar_file_date\""),
        "{text}"
    );
    c.rerun = Some(pycompat::json::loads(r#"{"rc": 0, "command": "x \"y\"\n"}"#).unwrap());
    same(&c, "rerun");
    c.items.clear();
    assert!(same(&c, "empty").contains("\"items\": [],"));
}

#[test]
fn a_lookup_that_fails_after_the_replay_makes_the_command_exit_1() {
    let base = tmp("after-fail");
    let newman = base.join("new_manifest.tsv");
    let mut text = fs::read_to_string(fix("run_manifest.tsv")).unwrap();
    text += "data\tpgs:PGS000099\tpgs_id=PGS000099;HmPOS_date=2022-07-29\n";
    fs::write(&newman, text).unwrap();
    let g = genome("after-fail-g", newer_clinvar_here());
    stub_run_all(&g, &format!("cp '{}' '{}'", s(&newman), s(&g.manifest())));
    let off = fix("offline.json");
    let (rc, out, _) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    let state = fs::read_to_string(g.sample().join("recheck/state.json")).unwrap();
    assert!(state.contains("pgs:PGS000099") && state.contains("\"class\": \"error\""));
    assert_eq!(rc, 1, "{out}");
}

/// A port of 127.0.0.1 where nothing listens, and the two ends of the connection that hold it:
/// the port is the local end of a connection to a listener of our own. A connection to it is
/// refused at once, and while it is held the system gives it to no socket that asks for port 0.
/// On macOS a socket that binds it by number with SO_REUSEADDR can still take it.
fn closed_port() -> ([std::net::TcpStream; 2], u16) {
    let l = TcpListener::bind("127.0.0.1:0").unwrap();
    let c = std::net::TcpStream::connect(l.local_addr().unwrap()).unwrap();
    let port = c.local_addr().unwrap().port();
    ([c, l.accept().unwrap().0], port)
}

/// Every lookup through the online client at a port where nothing listens:
/// a refused connection, not an HTTP error.
struct Refused(Online, u16);

impl Answers for Refused {
    fn clinvar(&self) -> og_fresh::Lookup<Option<String>> {
        let url = format!("http://127.0.0.1:{}/clinvar", self.1);
        og_fresh::http::Fetch::text(&self.0.client, &url).map(Some)
    }
    fn pinned(&self, key: &str) -> og_fresh::Lookup<Option<String>> {
        let url = format!("http://127.0.0.1:{}/{key}", self.1);
        og_fresh::http::Fetch::text(&self.0.client, &url).map(Some)
    }
    fn pgs(&self, id: &str) -> og_fresh::Lookup<Option<String>> {
        self.0.pgs(id)
    }
    fn release(&self) -> og_fresh::Lookup<answers::Release> {
        self.0.release()
    }
    fn hosts(&self) -> Vec<String> {
        self.0.hosts()
    }
    fn offline(&self) -> bool {
        false
    }
}

fn printed(c: &Check) -> String {
    let mut o = Vec::new();
    print_check(c, &mut o).unwrap();
    String::from_utf8(o).unwrap()
}

#[test]
fn a_failed_lookup_never_prints_nothing_newer_and_keeps_a_newer_file_here_rerun_ready() {
    let g = genome(
        "cv-down",
        Opt {
            installed_clinvar: Some("20261101"),
            ..Opt::default()
        },
    );
    let c = run_check(
        &g,
        &answers(&[(
            "clinvar_file_date",
            r#"{"error": "no answer (Could not resolve host)"}"#,
        )]),
        &this_pins(),
        Some("3.66.0"),
    );
    let cv = by_item(&c)["clinvar_file_date"];
    assert_eq!(cv.class, Class::RerunReady, "{cv:?}");
    assert!(cv.error.as_deref().unwrap().contains("resolve host"));
    assert_eq!(c.rerun_ready_steps, CLINVAR_STEPS);
    assert_eq!(c.errors(), 1);
    let out = printed(&c);
    assert!(!out.contains("Nothing here is newer"), "{out}");
    assert!(out.contains("the lookup failed: no answer"), "{out}");
    assert!(out.contains("A rerun would redo steps 06,"), "{out}");
    assert!(out.contains("1 of 7 looked-up items failed"), "{out}");
}

#[test]
fn when_every_lookup_is_refused_the_check_says_it_could_not_check() {
    // The port stays held while the check runs, so every connection is refused and no other
    // test is given it.
    let (_down, port) = closed_port();
    let g = genome("all-refused", Opt::default());
    let r = Refused(online(port), port);
    let c = run_check(&g, &r, &this_pins(), Some("3.66.0"));
    for i in c
        .items
        .iter()
        .filter(|i| i.error.is_some() || i.upstream.is_some())
    {
        assert_eq!(i.class, Class::Error, "{i:?}");
        // Refused, not answered: an answer from anything else on the port is an error too.
        assert!(
            i.error.as_deref().is_some_and(|e| e.contains("no answer")),
            "{i:?}"
        );
    }
    assert!(c.release.is_err());
    assert_eq!(c.errors(), 7);
    assert!(c.affected_steps.is_empty());
    let out = printed(&c);
    assert!(!out.contains("Nothing here is newer"), "{out}");
    assert!(
        out.contains("Could not check: all 7 looked-up items failed"),
        "{out}"
    );
    // The command: every answer an error, exit 1, the same closing line.
    let p = tmp("all-err").join("all-err.json");
    fs::write(
        &p,
        r#"{"clinvar_file_date": {"error": "no answer"}, "VEP_CACHE_RELEASE": {"error": "no answer"},
 "PCGR_DATA_BUNDLE": {"error": "no answer"}, "PYPGX_BUNDLE_VERSION": {"error": "no answer"},
 "PHARMCAT_IMAGE": {"error": "no answer"}, "hla_database": {"error": "no answer"},
 "pgs:PGS000001": {"error": "no answer"}, "release": {"error": "no answer"}}"#,
    )
    .unwrap();
    let (rc, out, _) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&p),
    ]);
    assert_eq!(rc, 1, "{out}");
    assert!(!out.contains("Nothing here is newer"), "{out}");
    assert!(
        out.contains("Could not check: all 7 looked-up items failed"),
        "{out}"
    );
    // Control: with every answer given, nothing newer is said.
    let g = genome("all-answered", Opt::default());
    let c = run_check(
        &g,
        &answers(&[
            ("clinvar_file_date", r#"{"upstream": "20260901"}"#),
            ("VEP_CACHE_RELEASE", r#"{"upstream": "116"}"#),
            ("pgs:PGS000001", r#"{"upstream": "20220729"}"#),
        ]),
        &this_pins(),
        Some("3.66.0"),
    );
    assert_eq!(c.errors(), 0);
    let out = printed(&c);
    assert!(out.contains("Nothing here is newer"), "{out}");
}

#[test]
fn a_recorded_command_is_read_as_a_typed_call() {
    // As bash 5's printf %q writes them: a space, a comma, a tab, a quote,
    // an empty word, a non-ASCII letter in a C locale.
    let cmd = "cd /data/my\\ run && TOOLS=deepvariant\\,pharmcat NXF_VER=25.04.6 \
               /opt/og/scripts/run-all.sh S1 male --publish_dir out\\ dir/x\\;y it\\'s $'a\\tb' '' \
               $'\\303\\251' a~b a#b";
    let call = parse_call(cmd, "GENOME_DIR TOOLS NXF_VER").unwrap();
    assert_eq!(
        call,
        Call {
            dir: "/data/my run".into(),
            env: vec![
                ("TOOLS".into(), "deepvariant,pharmcat".into()),
                ("NXF_VER".into(), "25.04.6".into()),
            ],
            script: "/opt/og/scripts/run-all.sh".into(),
            args: [
                "S1",
                "male",
                "--publish_dir",
                "out dir/x;y",
                "it's",
                "a\tb",
                "",
                "\u{e9}",
                "a~b",
                "a#b"
            ]
            .map(String::from)
            .to_vec(),
        }
    );
    // Anything else a shell would act on is no call.
    let base = "cd /d && /o/scripts/run-all.sh S1 male";
    for bad in [
        "touch /tmp/X && echo hi".to_owned(),
        format!("{base}; rm -rf /tmp/X"),
        format!("{base} ; rm -rf /tmp/X"),
        format!("{base} && rm -rf /tmp/X"),
        format!("{base} | tee x"),
        format!("{base} > x"),
        format!("{base} $(id)"),
        format!("{base} `id`"),
        format!("{base} \"quoted\""),
        format!("{base} *"),
        format!("{base} $HOME"),
        format!("{base} #comment"),
        format!("{base} ~/x"),
        format!("{base} 'open"),
        format!("{base} $'\\u00e9'"),
        "cd /d && OTHER=1 /o/scripts/run-all.sh S1 male".to_owned(),
        "cd /d && /o/scripts/evil.sh S1 male".to_owned(),
        "cd /d /o/scripts/run-all.sh S1 male".to_owned(),
        "\\cd /d && /o/scripts/run-all.sh S1 male".to_owned(),
        "cd /d && 'TOOLS=x' /o/scripts/run-all.sh S1".to_owned(),
        // bash expands a ~ after an unquoted = or :, printf %q writes \~.
        format!("{base} a=~b"),
        format!("{base} a:~b"),
        format!("{base} --x=a:~/y"),
        "cd /d && TOOLS=~/x /o/scripts/run-all.sh S1 male".to_owned(),
    ] {
        assert_eq!(parse_call(&bad, "TOOLS"), None, "{bad}");
    }
    // printf %q's own escape of such a ~ reads back as the ~ itself.
    let call = parse_call(&format!("{base} a=\\~b a:\\~b"), "TOOLS").unwrap();
    assert_eq!(call.args[2..], ["a=~b", "a:~b"]);
    // A name only an edited 'meta switches' line names is not a switch:
    // the replay never hands it to bash.
    for name in [
        "BASH_ENV",
        "PATH",
        "LD_PRELOAD",
        "DYLD_INSERT_LIBRARIES",
        "ENV",
    ] {
        let cmd = format!("cd /d && {name}=/tmp/x TOOLS=a /o/scripts/run-all.sh S1 male");
        assert_eq!(parse_call(&cmd, &format!("TOOLS {name}")), None, "{cmd}");
    }
}

#[test]
fn the_switches_a_replay_may_set_are_the_ones_run_all_records() {
    let text = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/run-all.sh"),
    )
    .unwrap();
    let start = text.find("\nSWITCHES=(").expect("SWITCHES in run-all.sh") + 11;
    let end = start + text[start..].find(')').unwrap();
    let listed: Vec<&str> = text[start..end].split_whitespace().collect();
    assert!(listed.len() > 10, "{listed:?}");
    assert_eq!(listed, crate::rerun::SWITCHES);
}

#[test]
fn a_replay_of_an_older_run_drops_the_switches_it_could_not_name() {
    // A log written before DV_GPU and INPUT existed names neither: an
    // exported DV_GPU=1 or INPUT in the replaying shell must not reach
    // run-all.sh, or a CPU run would replay on the GPU.
    let old = crate::rerun::dropped_env("GENOME_DIR TOOLS NXF_VER");
    for name in [
        "GENOME_DIR",
        "TOOLS",
        "NXF_VER",
        "INPUT",
        "DV_GPU",
        "CRAM_REF",
        "CRAM_REFGET",
        "REALIGN_TRIM",
        "REALIGN_ALIGNER",
    ] {
        assert!(old.contains(&name), "{name} not dropped: {old:?}");
    }
    // A newer log names them; each is dropped once, and names outside
    // SWITCHES never are.
    let new = crate::rerun::dropped_env("TOOLS DV_GPU INPUT PATH");
    assert_eq!(
        new,
        [
            "TOOLS",
            "DV_GPU",
            "INPUT",
            "CRAM_REF",
            "CRAM_REFGET",
            "REALIGN_TRIM",
            "REALIGN_ALIGNER"
        ]
    );
}

#[test]
fn a_replay_of_an_academic_prs_run_keeps_the_opt_in() {
    // run-all.sh records PRS_ACADEMIC=true like any other switch. A replay
    // that refused or dropped it would leave out the four academic scores.
    let g = genome("academic-replay", newer_clinvar_here());
    let launch = g.root.parent().unwrap().join("launch");
    let script = launch.join("scripts/run-all.sh");
    let seen = g.root.parent().unwrap().join("seen.txt");
    og_io::write_executable_script(
        &script,
        &format!(
            "printf '%s\\n' \"${{PRS_ACADEMIC-unset}}\" > '{}'\n",
            s(&seen)
        ),
        0o755,
    )
    .unwrap();
    let q = |p: &Path| s(p).replace(' ', "\\ ");
    let cmd = format!(
        "cd {} && PRS_ACADEMIC=true {} S1 male",
        q(&launch),
        q(&script)
    );
    let st = fs::read_to_string(g.status())
        .unwrap()
        .replace("echo replayed", &cmd)
        .replace(
            "switches\tGENOME_DIR TOOLS",
            "switches\tGENOME_DIR TOOLS PRS_ACADEMIC",
        );
    fs::write(g.status(), st).unwrap();
    let off = fix("offline.json");
    let (rc, out, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    assert_eq!(rc, 0, "{out}{err}");
    assert_eq!(fs::read_to_string(&seen).unwrap(), "true\n");
}

#[test]
fn rerun_refuses_a_command_that_is_not_a_run_all_call_and_runs_nothing() {
    let off = fix("offline.json");
    let base = tmp("inject");
    let victim = base.join("victim");
    let made = base.join("made");
    for (name, cmd) in [
        ("touch", format!("touch '{}' && echo not-run-all", s(&made))),
        (
            "suffix",
            format!(
                "cd '{}' && '{}/scripts/run-all.sh' S1 male; rm -f '{}'",
                s(&base),
                s(&base),
                s(&victim)
            ),
        ),
    ] {
        fs::write(&victim, "").unwrap();
        let g = genome(&format!("inject-{name}"), Opt::default());
        let st = fs::read_to_string(g.status())
            .unwrap()
            .replace("echo replayed", &cmd);
        fs::write(g.status(), st).unwrap();
        let (rc, out, err) = cli(&[
            "--sample",
            "S1",
            "--genome-dir",
            s(&g.root),
            "--offline",
            s(&off),
            "--rerun",
        ]);
        assert_eq!(rc, 2, "{name}: {out}{err}");
        assert!(err.contains("not a run-all.sh call"), "{err}");
        assert!(!out.contains("Rerunning"), "{out}");
        assert!(!made.exists(), "{name}: the command ran");
        assert!(victim.exists(), "{name}: the suffix ran");
        let log = fs::read_to_string(g.sample().join("recheck/log.tsv")).unwrap();
        assert!(!log.contains("\trerun-start\t"), "{log}");
    }
    // A call whose launch folder is gone is refused too.
    let g = genome("inject-gone", Opt::default());
    let st = fs::read_to_string(g.status()).unwrap().replace(
        "echo replayed",
        &format!(
            "cd '{}/gone' && '{}/scripts/run-all.sh' S1 male",
            s(&base),
            s(&base)
        ),
    );
    fs::write(g.status(), st).unwrap();
    let (rc, _, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    assert_eq!(rc, 2, "{err}");
    assert!(err.contains("is gone"), "{err}");
}

#[test]
fn rerun_starts_run_all_with_the_recorded_arguments_one_by_one() {
    let g = genome("typed", newer_clinvar_here());
    let launch = g.root.parent().unwrap().join("launch dir");
    let script = launch.join("scripts/run-all.sh");
    let seen = g.root.parent().unwrap().join("seen.txt");
    og_io::write_executable_script(
        &script,
        &format!(
            "{{ printf '%s\\n' \"$PWD\" \"${{TOOLS-unset}}\" \"${{GENOME_DIR-unset}}\" \"$#\"; \
             for a in \"$@\"; do printf '[%s]\\n' \"$a\"; done; }} > '{}'\n",
            s(&seen)
        ),
        0o755,
    )
    .unwrap();
    let q = |p: &Path| s(p).replace(' ', "\\ ");
    let cmd = format!(
        "cd {} && TOOLS=deepvariant\\,pharmcat {} S1 male --publish_dir out\\ dir it\\'s $'a\\tb' '' x\\;\\ touch\\ y",
        q(&launch),
        q(&script)
    );
    let st = fs::read_to_string(g.status())
        .unwrap()
        .replace("echo replayed", &cmd);
    fs::write(g.status(), st).unwrap();
    let off = fix("offline.json");
    let (rc, out, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    assert_eq!(rc, 0, "{out}{err}");
    let got = fs::read_to_string(&seen).unwrap();
    let pwd = launch.canonicalize().unwrap();
    let first = got.lines().next().unwrap();
    assert!(Path::new(first).canonicalize().unwrap() == pwd, "{got}");
    let rest: Vec<&str> = got.lines().skip(1).collect();
    assert_eq!(
        rest,
        [
            "deepvariant,pharmcat",
            // GENOME_DIR is a recorded switch the command does not set: dropped.
            "unset",
            "8",
            "[S1]",
            "[male]",
            "[--publish_dir]",
            "[out dir]",
            "[it's]",
            "[a\tb]",
            "[]",
            "[x; touch y]",
        ],
        "{got}"
    );
    assert!(!launch.join("y").exists());
}

#[test]
fn rerun_keeps_the_current_secondary_findings_preference() {
    let g = genome("saved-sf-preference", newer_clinvar_here());
    stub_run_all(
        &g,
        "test \"$CPSR_SECONDARY_FINDINGS\" = false && test \"$4\" = false",
    );
    let status = fs::read_to_string(g.status())
        .unwrap()
        .replace(" S1 male\n", " S1 male --cpsr_secondary_findings true\n")
        .replace("&& ", "&& CPSR_SECONDARY_FINDINGS=true ")
        .replace(
            "GENOME_DIR TOOLS\n",
            "GENOME_DIR TOOLS CPSR_SECONDARY_FINDINGS\n",
        );
    fs::write(g.status(), status).unwrap();
    fs::write(g.sample().join(".owngenome-secondary-findings"), "false\n").unwrap();
    let (rc, out, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&fix("offline.json")),
        "--rerun",
    ]);
    assert_eq!(rc, 0, "{out}{err}");
}

/// Answers where nothing upstream is newer than the fixture run, except
/// what `over` changes: written to a file for the command.
fn answers_file(name: &str, over: &[(&str, &str)]) -> PathBuf {
    let mut v =
        match pycompat::json::loads(&fs::read_to_string(fix("offline.json")).unwrap()).unwrap() {
            Value::Object(m) => m,
            _ => unreachable!(),
        };
    for (k, j) in [
        ("clinvar_file_date", r#"{"upstream": "20260901"}"#),
        ("VEP_CACHE_RELEASE", r#"{"upstream": "116"}"#),
        ("pgs:PGS000001", r#"{"upstream": "20220729"}"#),
    ]
    .iter()
    .chain(over)
    {
        v.insert((*k).to_owned(), pycompat::json::loads(j).unwrap());
    }
    let p = tmp(name).join("answers.json");
    fs::write(
        &p,
        pycompat::json::dumps(&Value::Object(v), &Default::default()).unwrap(),
    )
    .unwrap();
    p
}

/// `--rerun` when the check names no step to redo: run-all.sh would only
/// repeat the whole run (hours on a real sample), so it says so, starts
/// nothing and exits 0. A newer ClinVar upstream that is not installed yet
/// names steps, but a rerun now would still redo none of them.
#[test]
fn rerun_with_nothing_to_redo_says_so_and_starts_nothing() {
    for (name, over, want, code) in [
        (
            "nothing",
            vec![],
            "Not rerunning: nothing installed here is newer",
            0,
        ),
        (
            "upstream",
            vec![
                ("clinvar_file_date", r#"{"upstream": "20261005"}"#),
                ("pgs:PGS000001", r#"{"upstream": "20260413"}"#),
            ],
            "Not rerunning: the newer files the check names are not installed here yet",
            0,
        ),
        // A lookup that failed still makes the command exit 1.
        (
            "lookup-failed",
            vec![("VEP_CACHE_RELEASE", r#"{"error": "boom"}"#)],
            "Not rerunning",
            1,
        ),
    ] {
        let g = genome(&format!("noop-{name}"), Opt::default());
        let ran = g.root.parent().unwrap().join("ran");
        stub_run_all(&g, &format!("touch '{}'", s(&ran)));
        let off = answers_file(&format!("noop-{name}-a"), &over);
        let (rc, out, err) = cli(&[
            "--sample",
            "S1",
            "--genome-dir",
            s(&g.root),
            "--offline",
            s(&off),
            "--rerun",
        ]);
        assert_eq!(rc, code, "{name}: {out}{err}");
        assert!(out.contains(want), "{name}: {out}");
        assert!(!ran.exists(), "{name}: run-all.sh ran");
        let log = fs::read_to_string(g.sample().join("recheck/log.tsv")).unwrap();
        assert!(!log.contains("\trerun-start\t"), "{name}: {log}");
        let st = fs::read_to_string(g.sample().join("recheck/state.json")).unwrap();
        assert!(!st.contains("\"rerun\""), "{name}: {st}");
    }
    // Control: with a newer ClinVar file installed here, the same command
    // replays the run.
    let g = genome("noop-control", newer_clinvar_here());
    let ran = g.root.parent().unwrap().join("ran");
    stub_run_all(&g, &format!("touch '{}'", s(&ran)));
    let off = answers_file("noop-control-a", &[]);
    let (rc, out, err) = cli(&[
        "--sample",
        "S1",
        "--genome-dir",
        s(&g.root),
        "--offline",
        s(&off),
        "--rerun",
    ]);
    assert_eq!(rc, 0, "{out}{err}");
    assert!(!out.contains("Not rerunning"), "{out}");
    assert!(ran.exists(), "run-all.sh did not run");
    let log = fs::read_to_string(g.sample().join("recheck/log.tsv")).unwrap();
    assert!(log.contains("\trerun-start\t"), "{log}");
    // A run that left a step failed or not finished is replayed with nothing
    // newer: a failed replay can already have recorded the new date.
    for (name, row) in [
        ("failed", "failed (exit 1)"),
        ("unfinished", "not finished"),
    ] {
        let g = genome(&format!("noop-{name}"), Opt::default());
        g.add_steps(&[("06", row)]);
        let ran = g.root.parent().unwrap().join("ran");
        stub_run_all(&g, &format!("touch '{}'", s(&ran)));
        let off = answers_file(&format!("noop-{name}-a"), &[]);
        let (rc, out, err) = cli(&[
            "--sample",
            "S1",
            "--genome-dir",
            s(&g.root),
            "--offline",
            s(&off),
            "--rerun",
        ]);
        assert_eq!(rc, 0, "{name}: {out}{err}");
        assert!(!out.contains("Not rerunning"), "{name}: {out}");
        assert!(ran.exists(), "{name}: run-all.sh did not run");
    }
}

/// A newer release upstream that is not downloaded here is not "nothing
/// newer": the last line counts it, and a ClinVar date a day after the
/// file's own is explained, not left beside "no-newer-release".
#[test]
fn the_last_line_counts_newer_upstream_releases_not_downloaded_yet() {
    let g = genome("upstream-line", Opt::default());
    let c = run_check(
        &g,
        &answers(&[
            ("clinvar_file_date", r#"{"upstream": "20260902"}"#),
            ("VEP_CACHE_RELEASE", r#"{"upstream": "116"}"#),
            ("pgs:PGS000001", r#"{"upstream": "20260413"}"#),
        ]),
        &this_pins(),
        Some("3.66.0"),
    );
    let items = by_item(&c);
    assert_eq!(items["clinvar_file_date"].class, Class::NoNewerRelease);
    assert_eq!(items["pgs:PGS000001"].class, Class::UpstreamOnly);
    assert_eq!(c.errors(), 0);
    assert!(c.affected_steps.is_empty());
    let out = printed(&c);
    assert!(!out.contains("Nothing here is newer"), "{out}");
    assert!(
        out.contains(
            "Nothing downloaded here is newer than what the run used; 1 newer upstream release \
             is not downloaded yet"
        ),
        "{out}"
    );
    assert!(
        out.contains("NCBI's date is when it put the file up, 1 day after the file's release date"),
        "{out}"
    );
    // Two of them.
    let c = run_check(
        &g,
        &answers(&[
            ("clinvar_file_date", r#"{"upstream": "20260901"}"#),
            ("pgs:PGS000001", r#"{"upstream": "20260413"}"#),
        ]),
        &this_pins(),
        Some("3.66.0"),
    );
    let out = printed(&c);
    assert!(
        out.contains("; 2 newer upstream releases are not downloaded yet"),
        "{out}"
    );
    assert!(!out.contains("NCBI's date"), "{out}");
}
