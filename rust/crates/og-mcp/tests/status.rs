//! What `og_status` says when a run's files are there but the server
//! cannot read them, against when there is no run at all. A run whose
//! files exist must never be reported as "no run found" or "being
//! written": retrying does not help, and the person would start a run that
//! already finished.

use og_mcp::config::{Settings, Share};
use og_mcp::server::Server;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

const HASH: &str = "0123456789abcdef0123456789abcdef01234567";
const RUN_STATUS: &str = "meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tfinished_utc\t2020-01-02 00:00 UTC\nstep\t06\tok\n";

struct Genome {
    dir: PathBuf,
}

impl Genome {
    fn new(name: &str, with_run: bool) -> Genome {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-mcp-status-{name}"));
        let _ = std::fs::remove_dir_all(&dir);
        let s1 = dir.join("genomes/S1");
        std::fs::create_dir_all(s1.join("logs")).unwrap();
        if with_run {
            std::fs::write(s1.join("summary.json"), "{}").unwrap();
            std::fs::write(s1.join("logs/run_status.tsv"), RUN_STATUS).unwrap();
        }
        std::fs::create_dir_all(dir.join("state")).unwrap();
        Genome { dir }
    }

    fn lock(&self, rel: &str) {
        let p = self.dir.join("genomes/S1").join(rel);
        std::fs::set_permissions(p, std::fs::Permissions::from_mode(0o000)).unwrap();
    }

    fn status(&self) -> Value {
        let settings = Settings {
            genome_dir: std::fs::canonicalize(self.dir.join("genomes")).unwrap(),
            state_dir: std::fs::canonicalize(self.dir.join("state")).unwrap(),
            assets: Some(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets")),
            share: Share::Status,
            samples: BTreeMap::from([("me".to_owned(), "S1".to_owned())]),
            open: BTreeMap::new(),
        };
        let s = Server::new(og_mcp::env(settings, HASH).map_err(|e| e.0).unwrap());
        let Value::Object(a) = json!({}) else {
            unreachable!()
        };
        let (r, _, _) = s.call("og_status", Some(a)).expect("a listed tool");
        assert_ne!(r.is_error, Some(true), "{r:?}");
        r.structured_content.unwrap()
    }
}

impl Drop for Genome {
    fn drop(&mut self) {
        for rel in ["summary.json", "logs/run_status.tsv"] {
            let p = self.dir.join("genomes/S1").join(rel);
            let _ = std::fs::set_permissions(p, std::fs::Permissions::from_mode(0o600));
        }
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn next_steps(v: &Value) -> String {
    v["next_steps"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap())
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn files_the_server_cannot_read_are_unreadable_not_missing_or_updating() {
    // root reads a mode 000 file, so this only means something as another user.
    if rustix::process::geteuid().is_root() {
        eprintln!("skipped: running as root, which reads any file");
        return;
    }
    let g = Genome::new("locked", true);
    g.lock("summary.json");
    g.lock("logs/run_status.tsv");
    let v = g.status();
    let sample = &v["samples"][0];
    assert_eq!(sample["run"]["state"], "unreadable", "{v}");
    assert_eq!(sample["report"]["state"], "unreadable", "{v}");
    let next = next_steps(&v);
    assert!(!next.contains("no run found"), "{next}");
    assert!(!next.contains("being written"), "{next}");
    assert!(
        next.contains("me: the run's files are there, but this server cannot read them"),
        "{next}"
    );
    assert!(
        next.contains("me: the report is there, but this server cannot read it"),
        "{next}"
    );
    assert!(next.contains("file permission"), "{next}");
    // No host path in the answer.
    assert!(!v.to_string().contains(&*g.dir.to_string_lossy()), "{v}");
}

#[test]
fn no_run_at_all_is_still_none() {
    let g = Genome::new("empty", false);
    let v = g.status();
    let sample = &v["samples"][0];
    assert_eq!(sample["run"]["state"], "none", "{v}");
    assert_eq!(sample["report"]["state"], "missing", "{v}");
    let next = next_steps(&v);
    assert!(next.contains("me: no run found."), "{next}");
    assert!(next.contains("me: no report yet."), "{next}");
}

#[test]
fn a_report_that_cannot_be_parsed_is_malformed() {
    let g = Genome::new("malformed", true);
    std::fs::write(g.dir.join("genomes/S1/summary.json"), "{\"sections\": ").unwrap();
    let v = g.status();
    assert_eq!(v["samples"][0]["run"]["state"], "done", "{v}");
    assert_eq!(v["samples"][0]["report"]["state"], "malformed", "{v}");
    assert!(next_steps(&v).contains("me: the report was read but could not be understood"));
}
