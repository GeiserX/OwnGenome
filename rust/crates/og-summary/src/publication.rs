//! The atomic report and progress publication for the current run.

use crate::collect::family_hold::{self, Gate, Why};
use indexmap::IndexMap;
use pycompat::json::{Dump, Value, dumps, loads};
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::path::Path;
use std::time::{Duration, Instant};

pub const SNAPSHOT: &str = "logs/run_snapshot.json";
/// There while a publication replaces the reports. One that was cut short
/// leaves it, and the next report step then writes both reports again.
const UNFINISHED: &str = "logs/.report-unfinished";

type Fields = IndexMap<String, Value>;

pub struct Publication(Fields);

impl Publication {
    pub fn read(dir: &Path) -> io::Result<Option<Self>> {
        let text = match fs::read_to_string(dir.join(SNAPSHOT)) {
            Ok(text) => text,
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e),
        };
        match loads(&text) {
            Ok(Value::Object(fields)) if matches!(fields.get("run_id"), Some(Value::Str(id)) if !id.is_empty()) => {
                Ok(Some(Self(fields)))
            }
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid run snapshot",
            )),
        }
    }

    pub fn run_id(&self) -> &str {
        self.text("run_id").unwrap_or_default()
    }

    pub fn text(&self, key: &str) -> Option<&str> {
        match self.value(key) {
            Some(Value::Str(text)) => Some(text),
            _ => None,
        }
    }

    pub fn value(&self, key: &str) -> Option<&Value> {
        self.0.get(key)
    }

    fn stage(self, dir: &Path) -> io::Result<og_io::AtomicFile> {
        let mut file = og_io::AtomicFile::create(dir.join(SNAPSHOT))?;
        let bytes = dumps(&Value::Object(self.0), &Dump::default()).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "cannot encode run snapshot")
        })?;
        file.write_all(bytes.as_bytes())?;
        Ok(file)
    }
}

fn lock(dir: &Path) -> io::Result<File> {
    fs::create_dir_all(dir.join("logs"))?;
    let file = OpenOptions::new()
        .create(true)
        .truncate(false)
        .read(true)
        .write(true)
        .open(dir.join("logs/.publication.lock"))?;
    file.lock()?;
    Ok(file)
}

/// Start a new run before any of its progress can become visible.
pub fn start(dir: &Path, id: &str) -> io::Result<()> {
    let _lock = lock(dir)?;
    let epoch = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();
    Publication(Fields::from([
        ("run_id".into(), Value::Str(id.into())),
        (
            "progress".into(),
            Value::Str(format!("meta\tstarted_epoch\t{epoch}\n")),
        ),
    ]))
    .stage(dir)?
    .commit()
}

enum Change {
    Progress(String),
    Finish { at: String, export_status: bool },
}

fn change(dir: &Path, id: &str, change: Change) -> io::Result<bool> {
    let _lock = lock(dir)?;
    let Some(mut saved) = Publication::read(dir)?.filter(|p| p.run_id() == id) else {
        return Ok(false);
    };
    let exports = match change {
        Change::Progress(text) => {
            saved.0.insert("progress".into(), Value::Str(text.clone()));
            vec![("logs/run_status.tsv".to_owned(), text)]
        }
        Change::Finish { at, export_status } => {
            let progress = format!(
                "{}meta\tfinished_utc\t{at}\n",
                saved.text("progress").unwrap_or_default()
            );
            saved
                .0
                .insert("progress".into(), Value::Str(progress.clone()));
            if export_status {
                vec![("logs/run_status.tsv".to_owned(), progress)]
            } else {
                Vec::new()
            }
        }
    };
    let staged = saved.stage(dir)?;
    for (name, text) in exports {
        og_io::write_atomic(dir.join(name), text.as_bytes())?;
    }
    staged.commit()?;
    Ok(true)
}

pub fn progress(dir: &Path, id: &str, text: String) -> io::Result<bool> {
    change(dir, id, Change::Progress(text))
}

/// The renderer's work directory is private to this attempt. Once all
/// outputs exist, commit their content together and refresh the report
/// exports used by command-line consumers.
pub fn report(dir: &Path, id: &str, stage: &Path) -> io::Result<bool> {
    publish(dir, id, stage, false, None).map(|end| end == End::Saved)
}

/// The same for a report step that no run started. `id` is the run it read,
/// empty when the sample has none. Another run since then is an error here.
pub fn standalone(dir: &Path, id: &str, stage: &Path) -> io::Result<bool> {
    publish(dir, id, stage, true, None).map(|end| end == End::Saved)
}

/// How a publication ended without an error.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    Saved,
    /// Another run has the folder now: nothing is saved.
    EarlierRun,
    /// It shows a result that a relationship check holds: nothing is saved.
    Held,
}

fn publish(
    dir: &Path,
    id: &str,
    stage: &Path,
    standalone: bool,
    check: Option<&FamilyCheck<'_>>,
) -> io::Result<End> {
    let sample = dir.file_name().and_then(|s| s.to_str()).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "missing sample directory name")
    })?;
    let mut fields = Fields::new();
    let mut exports = Vec::new();
    for (key, name) in [
        ("summary", "summary.json".to_owned()),
        ("search", format!("{sample}_search_index.json")),
        ("charts", format!("{sample}_charts.json")),
        ("html", format!("{sample}_report.html")),
        ("", format!("{sample}_report.txt")),
    ] {
        let path = stage.join(&name);
        let text = match fs::read_to_string(&path) {
            Ok(text) => text,
            Err(e) if e.kind() == io::ErrorKind::NotFound && key != "summary" => continue,
            Err(e) => return Err(e),
        };
        if !key.is_empty() {
            let v = match key {
                "html" => Value::Str(text.clone()),
                "summary" => crate::callability::load_summary(&text)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?,
                _ => loads(&text)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?,
            };
            if key == "summary"
                && !matches!(&v, Value::Object(o) if o.contains_key("sections")
                    && (id.is_empty() || o.get("run_id") == Some(&Value::Str(id.into()))))
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "summary belongs to a different run",
                ));
            }
            fields.insert(key.into(), v);
        }
        exports.push((name, text));
    }

    // The check is asked about what was just read, which is what is saved. It
    // can change while another publisher has the lock.
    let held = |gate: &Gate| shows_held(gate, dir, &fields);
    let mut locked = None;
    for _ in 0..3 {
        if let Some(check) = check
            && check.settled(held)?.is_some()
        {
            return Ok(End::Held);
        }
        let lock = lock(dir)?;
        if check.is_none_or(|check| held(&Gate::read(check.root)).is_none()) {
            locked = Some(lock);
            break;
        }
    }
    // A check that keeps changing is not finished.
    let Some(_lock) = locked else {
        return Ok(End::Held);
    };
    let mut saved = Publication::read(dir)?;
    if saved.as_ref().map_or(!standalone, |p| p.run_id() != id) {
        if standalone {
            return Err(io::Error::other(
                "a run of this sample started while the reports were made, so they were not saved; run this step again after that run",
            ));
        }
        return Ok(End::EarlierRun);
    }
    // Everything made from the summary before.
    let old = [
        "search_index.json",
        "charts.json",
        "report.html",
        "report.txt",
    ]
    .map(|end| format!("{sample}_{end}"));
    if standalone
        && let Some(new) = old[2..]
            .iter()
            .find(|n| dir.join(n).exists() && !exports.iter().any(|(name, _)| name == *n))
    {
        return Err(io::Error::other(format!(
            "another step wrote {new} while the reports were made, so they were not saved; run this step again"
        )));
    }

    // Every new file is whole on this disk before an old one goes.
    let mut files = Vec::new();
    for (name, text) in exports {
        let mut file = og_io::AtomicFile::create(dir.join(name))?;
        file.write_all(text.as_bytes())?;
        file.flush()?;
        files.push(file);
    }
    if let Some(mut run) = saved.take() {
        for key in ["summary", "search", "charts", "html"] {
            run.0.shift_remove(key);
        }
        run.0.extend(fields.clone());
        let mut file = run.stage(dir)?;
        file.flush()?;
        files.push(file);
    }
    // The last look before the first file that a reader sees changes.
    if check.is_some_and(|check| shows_held(&Gate::read(check.root), dir, &fields).is_some()) {
        return Ok(End::Held);
    }
    // No old report may stand beside the new summary, also when this stops
    // half way.
    let unfinished = dir.join(UNFINISHED);
    File::create(&unfinished)?;
    for name in old {
        match fs::remove_file(dir.join(name)) {
            Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
            _ => {}
        }
    }
    for file in files {
        file.commit()?;
    }
    fs::remove_file(unfinished)?;
    Ok(End::Saved)
}

const USAGE: &str = "usage: og report publish start RUN_DIR RUN_ID | progress RUN_DIR RUN_ID TSV | report RUN_DIR RUN_ID STAGING_DIR --results-root ROOT [--wait SECONDS] | standalone RUN_DIR RUN_ID STAGING_DIR --results-root ROOT [--wait SECONDS] | finish RUN_DIR RUN_ID UTC [--snapshot-only] | id RUN_DIR\n";

/// The exit code for a report that shows a result which the relationship
/// check of step 38 holds: nothing is saved.
const HELD: u8 = 3;

/// Where a publisher asks for the relationship checks: the families are those
/// under `root`, because a report task sees none of them. While a check is not
/// finished it looks again until `end`, because a pipeline can still be
/// copying its tables. That is one time for the whole publication.
struct FamilyCheck<'a> {
    root: &'a Path,
    end: Instant,
}

impl FamilyCheck<'_> {
    /// Why a result is held, once that is more than a check that can still end.
    fn settled(&self, held: impl Fn(&Gate) -> Option<Why>) -> io::Result<Option<Why>> {
        // The error for a folder that is not there; a gate would hold everyone.
        fs::read_dir(self.root).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("--results-root {}: {e}", self.root.display()),
            )
        })?;
        loop {
            match held(&Gate::read(self.root)) {
                Some(Why::NotFinished) if Instant::now() < self.end => {
                    std::thread::sleep(Duration::from_secs(1));
                }
                why => return Ok(why),
            }
        }
    }
}

/// `--results-root ROOT [--wait SECONDS]`, in any order.
fn check_options(args: &[String]) -> Option<FamilyCheck<'_>> {
    let (mut root, mut wait) = (None, 0);
    for pair in args.chunks(2) {
        match pair {
            [name, v] if name == "--results-root" && !v.is_empty() => root = Some(Path::new(v)),
            [name, v] if name == "--wait" => wait = v.parse().ok()?,
            _ => return None,
        }
    }
    // `None` also for a wait that no clock can count.
    let end = Instant::now().checked_add(Duration::from_secs(wait))?;
    root.map(|root| FamilyCheck { root, end })
}

/// Why the summary among the `fields` of a new publication of `dir` shows a
/// result that is held, or its HTML report can: while the person is held, only
/// a report that was made without any family result is saved.
fn shows_held(gate: &Gate, dir: &Path, fields: &Fields) -> Option<Why> {
    let summary = fields.get("summary")?;
    let unmarked =
        matches!(fields.get("html"), Some(Value::Str(page)) if !family_hold::is_marked(page));
    let of_page = || family_hold::held(gate, dir, summary).filter(|_| unmarked);
    family_hold::shows_held(gate, dir, summary).or_else(of_page)
}

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.iter().any(|a| matches!(a.as_str(), "--help" | "-h")) {
        let _ = write!(out, "{USAGE}");
        return 0;
    }
    if let [op, dir] = args
        && op == "id"
    {
        return match Publication::read(Path::new(dir)) {
            Ok(Some(saved)) => {
                let _ = writeln!(out, "{}", saved.run_id());
                0
            }
            Ok(None) => 0,
            Err(e) => {
                let _ = writeln!(err, "og report publish: {e}");
                1
            }
        };
    }
    let result = match args {
        [op, dir, id, at, rest @ ..]
            if op == "finish" && (rest.is_empty() || rest == ["--snapshot-only"]) =>
        {
            change(
                Path::new(dir),
                id,
                Change::Finish {
                    at: at.clone(),
                    export_status: rest.is_empty(),
                },
            )
        }
        [op, dir, id] if op == "start" && !id.trim().is_empty() => {
            start(Path::new(dir), id).map(|()| true)
        }
        [op, dir, id, source] if op == "progress" => {
            fs::read_to_string(source).and_then(|data| progress(Path::new(dir), id, data))
        }
        [op, dir, id, source, rest @ ..] if op == "report" || op == "standalone" => {
            let Some(check) = check_options(rest) else {
                let _ = writeln!(
                    err,
                    "{USAGE}og report publish {op}: give --results-root ROOT"
                );
                return 2;
            };
            let (dir, source) = (Path::new(dir), Path::new(source));
            match publish(dir, id, source, op == "standalone", Some(&check)) {
                Ok(End::Held) => return HELD,
                end => end.map(|end| end == End::Saved),
            }
        }
        _ => {
            let _ = write!(err, "{USAGE}");
            return 2;
        }
    };
    match result {
        Ok(true) => 0,
        Ok(false) => {
            let _ = writeln!(
                err,
                "og report publish: skipped an earlier run's publication"
            );
            0
        }
        Err(e) => {
            let _ = writeln!(err, "og report publish: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sample folder with both reports of an earlier summary, and a stage
    /// with a new summary and an HTML report only.
    fn sample(tag: &str) -> (std::path::PathBuf, std::path::PathBuf) {
        let root =
            std::env::temp_dir().join(format!("og-publication-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let (dir, stage) = (root.join("S"), root.join("stage"));
        fs::create_dir_all(&dir).unwrap();
        fs::create_dir_all(&stage).unwrap();
        for name in ["summary.json", "S_report.html", "S_report.txt"] {
            fs::write(dir.join(name), "old").unwrap();
        }
        fs::write(
            stage.join("summary.json"),
            r#"{"run_id": "r1", "sections": {}}"#,
        )
        .unwrap();
        fs::write(stage.join("S_report.html"), "new").unwrap();
        (dir, stage)
    }

    fn read(dir: &Path, name: &str) -> Option<String> {
        fs::read_to_string(dir.join(name)).ok()
    }

    /// Nextflow publishes an HTML report and no text report.
    #[test]
    fn a_run_that_publishes_one_report_leaves_no_other_of_an_earlier_summary() {
        let (dir, stage) = sample("run");
        start(&dir, "r1").unwrap();
        assert!(report(&dir, "r1", &stage).unwrap());
        assert_eq!(read(&dir, "S_report.html").as_deref(), Some("new"));
        assert_eq!(read(&dir, "S_report.txt"), None);
        assert!(!dir.join(UNFINISHED).exists());
        fs::remove_dir_all(dir.parent().unwrap()).unwrap();
    }

    /// A report that another step wrote since this one looked is not lost.
    #[test]
    fn a_step_on_its_own_stops_at_a_report_it_did_not_make_again() {
        let (dir, stage) = sample("standalone");
        let why = standalone(&dir, "", &stage).unwrap_err().to_string();
        assert!(why.contains("another step wrote S_report.txt"), "{why}");
        for name in ["summary.json", "S_report.html", "S_report.txt"] {
            assert_eq!(read(&dir, name).as_deref(), Some("old"), "{name}");
        }
        fs::remove_file(dir.join("S_report.txt")).unwrap();
        assert!(standalone(&dir, "", &stage).unwrap());
        assert_eq!(read(&dir, "S_report.html").as_deref(), Some("new"));
        fs::remove_dir_all(dir.parent().unwrap()).unwrap();
    }

    /// One whole check of a family of S and B, with this verdict.
    fn family(root: &Path, verdict: &str) {
        let d = root.join("FAM");
        fs::create_dir_all(&d).unwrap();
        fs::write(
            d.join("members.tsv"),
            "sample\tsequenced\trun\nS\tyes\t1\nB\tyes\t1\n",
        )
        .unwrap();
        let run = og_pedigree::run_mark::of_members(d.join("members.tsv")).unwrap();
        let pairs = format!("sample_a\tsample_b\tverdict\trun\nS\tB\t{verdict}\t{run}\n");
        fs::write(d.join("relationships.tsv"), pairs).unwrap();
        let sexes = format!("sample\tverdict\trun\nS\tok\t{run}\nB\tok\t{run}\n");
        fs::write(d.join("sex_check.tsv"), sexes).unwrap();
    }

    #[test]
    fn a_wait_that_no_clock_can_count_is_no_option() {
        let options = |wait: &str| {
            let args = ["--results-root", "/", "--wait", wait].map(str::to_owned);
            check_options(&args).map(|check| check.end)
        };
        let left = options("60").unwrap() - Instant::now();
        assert!(left > Duration::from_secs(50) && left <= Duration::from_secs(60));
        assert!(options(&u64::MAX.to_string()).is_none());
        assert!(options("-1").is_none());
    }

    /// The check can refuse the family while this publisher waits for another
    /// one to end: the reports of before stay.
    #[test]
    fn a_check_that_changes_during_the_wait_for_the_lock_is_seen() {
        for (tag, after, want) in [
            ("lock-passed", "ok", End::Saved),
            ("lock-refused", "mismatch", End::Held),
        ] {
            let (dir, stage) = sample(tag);
            let root = dir.parent().unwrap();
            family(root, "ok");
            start(&dir, "r1").unwrap();
            let other = lock(&dir).unwrap();
            let end = std::thread::scope(|s| {
                let run = s.spawn(|| {
                    let end = Instant::now();
                    let check = FamilyCheck { root, end };
                    publish(&dir, "r1", &stage, false, Some(&check)).unwrap()
                });
                // Long enough for its first look at the check. A slower one
                // reads the later check at once, with the same end.
                std::thread::sleep(std::time::Duration::from_millis(500));
                assert!(!run.is_finished(), "{tag}: it does not wait");
                family(root, after);
                drop(other);
                run.join().unwrap()
            });
            assert_eq!(end, want, "{tag}");
            let text = if want == End::Saved { "new" } else { "old" };
            assert_eq!(read(&dir, "S_report.html").as_deref(), Some(text), "{tag}");
            fs::remove_dir_all(root).unwrap();
        }
    }
}
