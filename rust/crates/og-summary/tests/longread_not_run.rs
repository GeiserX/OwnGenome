//! ExpansionHunter (step 09) and TelomereHunter (step 10) measure short
//! reads. On a BAM whose read groups say PL:PACBIO or PL:ONT the steps skip
//! the tool and write why (`expansion_hunter/<s>_eh_not_run.txt`,
//! `telomere/<s>/<s>_telomere_not_run.txt`). The summary must give that
//! reason: the section stays `missing`, its note is the line, its `not_run`
//! line names it, and a run that selected the step does not read
//! "selected, no result".

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

const EH: &str = "not run: long reads (PL:PACBIO); ExpansionHunter sizes repeats from short reads";
const TEL: &str =
    "not run: long reads (PL:PACBIO); TelomereHunter measures telomere content on short reads";

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d =
            std::env::temp_dir().join(format!("og-longread-not-run-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn put(&self, rel: &str, body: &str) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn collect(d: &Dir) -> Value {
    post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.0.to_str().unwrap().to_owned(),
        declared_sex: None,
        assets: format!("{REPO}/assets"),
        group: Group::All,
        tables: format!("{REPO}/bin"),
    })
    .unwrap()
}

fn get<'a>(v: &'a Value, key: &str) -> &'a Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or_else(|| panic!("no {key} in {v:?}")),
        _ => panic!("not an object: {v:?}"),
    }
}

fn texts(v: &Value) -> Vec<String> {
    match v {
        Value::Array(a) => a
            .iter()
            .map(|x| match x {
                Value::Str(s) => s.clone(),
                _ => panic!("not a string: {x:?}"),
            })
            .collect(),
        _ => panic!("not a list: {v:?}"),
    }
}

fn st(v: &Value) -> Option<&str> {
    match v {
        Value::Str(s) => Some(s),
        Value::Null => None,
        _ => panic!("not a string or null: {v:?}"),
    }
}

fn section<'a>(v: &'a Value, key: &str) -> &'a Value {
    get(get(v, "sections"), key)
}

/// A Nextflow run that selected ExpansionHunter, Stranger and
/// TelomereHunter; with `long`, both steps skipped a long-read BAM.
fn folder(tag: &str, long: bool) -> Dir {
    let d = Dir::new(tag);
    d.put(
        "run_manifest.tsv",
        "run\tpipeline_version\t1.0.0\nrun\ttools\texpansion_hunter stranger telomere_hunter html_report\n",
    );
    if long {
        d.put("expansion_hunter/S_eh_not_run.txt", &format!("{EH}\n"));
        d.put("telomere/S/S_telomere_not_run.txt", &format!("{TEL}\n"));
    }
    d
}

#[test]
fn a_long_read_skip_gives_its_reason_not_a_result() {
    let v = collect(&folder("long", true));
    let not_run = texts(get(&v, "not_run"));
    for (key, title, why) in [
        ("expansions", "Repeat expansions (ExpansionHunter)", EH),
        ("telomere", "Telomere content (TelomereHunter)", TEL),
    ] {
        let s = section(&v, key);
        assert_eq!(st(get(s, "state")), Some("missing"), "{key}");
        assert_eq!(st(get(s, "note")), Some(why), "{key}");
        let line = format!("{title} ({why})");
        assert!(not_run.contains(&line), "{line:?} not in {not_run:?}");
    }
    let selected = texts(get(&v, "selected_no_result"));
    assert!(!selected.contains(&"expansions".to_owned()), "{selected:?}");
    assert!(!selected.contains(&"telomere".to_owned()), "{selected:?}");
}

#[test]
fn without_the_line_a_selected_step_still_reads_selected_no_result() {
    // Control: the same run with no long-read line reads as before.
    let v = collect(&folder("short", false));
    let selected = texts(get(&v, "selected_no_result"));
    assert!(selected.contains(&"expansions".to_owned()), "{selected:?}");
    assert!(selected.contains(&"telomere".to_owned()), "{selected:?}");
    let not_run = texts(get(&v, "not_run"));
    assert!(
        not_run.contains(&"Repeat expansions (ExpansionHunter) (selected, no result)".to_owned()),
        "{not_run:?}"
    );
}

#[test]
fn a_bash_run_gives_the_reason_too() {
    // The bash runner records no tool list.
    let d = Dir::new("bash");
    d.put("expansion_hunter/S_eh_not_run.txt", &format!("{EH}\n"));
    let v = collect(&d);
    let not_run = texts(get(&v, "not_run"));
    let line = format!("Repeat expansions (ExpansionHunter) ({EH})");
    assert!(not_run.contains(&line), "{line:?} not in {not_run:?}");
    assert!(
        not_run.contains(&"Telomere content (TelomereHunter)".to_owned()),
        "{not_run:?}"
    );
}

/// A folder whose last run (`logs/run_status.tsv`, started at `epoch`)
/// failed steps 09 and 10, and that holds both not-run lines, written now.
fn failed_then_skipped(tag: &str, epoch: &str) -> Dir {
    let d = Dir::new(tag);
    d.put(
        "logs/run_status.tsv",
        &format!(
            "meta\tstarted_epoch\t{epoch}\nstep\t09\tfailed (exit 1)\nstep\t10\tfailed (exit 1)\n"
        ),
    );
    d.put("expansion_hunter/S_eh_not_run.txt", &format!("{EH}\n"));
    d.put("telomere/S/S_telomere_not_run.txt", &format!("{TEL}\n"));
    d
}

#[test]
fn a_skip_written_after_a_failed_run_wins_over_the_failure() {
    // The run of 2020 failed steps 09 and 10; each step ran again since and
    // skipped the long-read BAM. The skip is the current result.
    let v = collect(&failed_then_skipped("failed-then-skipped", "1577836800"));
    let not_run = texts(get(&v, "not_run"));
    for (key, title, why) in [
        ("expansions", "Repeat expansions (ExpansionHunter)", EH),
        ("telomere", "Telomere content (TelomereHunter)", TEL),
    ] {
        let s = section(&v, key);
        assert_eq!(st(get(s, "state")), Some("missing"), "{key}");
        assert_eq!(st(get(s, "note")), Some(why), "{key}");
        let line = format!("{title} ({why})");
        assert!(not_run.contains(&line), "{line:?} not in {not_run:?}");
    }
}

#[test]
fn a_skip_older_than_the_failed_run_leaves_the_failure() {
    // Control: the run started after the lines were written (2100), so they
    // are left from before it, and the failure of that run stands.
    let v = collect(&failed_then_skipped("skipped-then-failed", "4102444800"));
    let not_run = texts(get(&v, "not_run"));
    for (key, line) in [
        (
            "expansions",
            "Repeat expansions (ExpansionHunter) (step 09 failed)",
        ),
        (
            "telomere",
            "Telomere content (TelomereHunter) (step 10 failed)",
        ),
    ] {
        assert_eq!(st(get(section(&v, key), "state")), Some("failed"), "{key}");
        assert!(
            not_run.contains(&line.to_owned()),
            "{line:?} not in {not_run:?}"
        );
    }
}
