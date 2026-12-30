//! The run files: what run-all.sh, main.nf and the weblog write while a
//! run goes, and the one key of `summary.json` the run state reads.

use indexmap::IndexMap;
use og_io::{Lines, Utf8};
use pycompat::json::{Value, loads};
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{self, BufReader};
use std::path::Path;

/// Each line of a text file, as Python's `for line in open(path,
/// errors="replace")` gives it, with its `\n` removed; `None` when the
/// file is not a regular file.
fn lines(path: &Path) -> io::Result<Option<Vec<String>>> {
    if !path.is_file() {
        return Ok(None);
    }
    let f = File::open(path)?;
    Lines::new(BufReader::new(f), Utf8::Replace)
        .collect::<io::Result<Vec<_>>>()
        .map(Some)
}

/// `logs/run_status.tsv`: `meta` rows (`started_epoch`, `finished_utc`,
/// `declared_sex`, `command`, ...) and the last row of each step, so
/// `planned` gives way to the step's result.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RunStatus {
    pub meta: IndexMap<String, String>,
    pub steps: IndexMap<String, String>,
}

impl RunStatus {
    /// `meta started_epoch` as a number; `None` when absent or not one.
    pub fn started(&self) -> Option<f64> {
        self.meta
            .get("started_epoch")
            .and_then(|v| pycompat::num::parse_float(v).ok())
    }
}

/// Reads `logs/run_status.tsv`; `None` when there is none.
pub fn read_run_status(path: &Path) -> io::Result<Option<RunStatus>> {
    let Some(lines) = lines(path)? else {
        return Ok(None);
    };
    Ok(Some(RunStatus::from_lines(
        lines.iter().map(String::as_str),
    )))
}

/// `logs/run_status.tsv` from bytes already read (`og mcp` reads the file
/// through its own confined reader), as [`read_run_status`] parses it.
pub fn parse_run_status(bytes: &[u8]) -> io::Result<RunStatus> {
    let lines = Lines::new(bytes, Utf8::Replace).collect::<io::Result<Vec<_>>>()?;
    Ok(RunStatus::from_lines(lines.iter().map(String::as_str)))
}

impl RunStatus {
    pub fn from_text(text: &str) -> Self {
        Self::from_lines(text.lines())
    }

    /// The status with each step's result as [`shown_result`] says it.
    pub fn shown(mut self) -> Self {
        for result in self.steps.values_mut() {
            *result = shown_result(result);
        }
        self
    }

    fn from_lines<'a>(lines: impl IntoIterator<Item = &'a str>) -> Self {
        let mut st = RunStatus::default();
        for line in lines {
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 3 || c[0].starts_with('#') {
                continue;
            }
            match c[0] {
                "meta" => {
                    st.meta.insert(c[1].to_owned(), c[2].to_owned());
                }
                "step" => {
                    st.steps.insert(c[1].to_owned(), c[2].to_owned());
                }
                _ => {}
            }
        }
        st
    }
}

/// The reasons of a skipped step that the summary, the reports and the live
/// page say: how `run_status.tsv` starts the reason, and the words shown.
/// The first match counts.
const SKIP_REASONS: [(&str, &str); 25] = [
    ("no BAM, old result kept", "no BAM, old result kept"),
    ("no BAM", "no BAM"),
    ("no gVCF", "no gVCF"),
    ("data not installed", "data not installed"),
    ("not installed", "not installed"),
    ("needs VEP", "needs VEP"),
    ("needs PRS", "needs PRS"),
    ("not run: exome", "not run on an exome"),
    ("not in TOOLS", "not in TOOLS"),
    ("opt-in", "opt-in, not selected"),
    ("genotyping array VCF", "genotyping array VCF"),
    ("not PacBio HiFi", "not PacBio HiFi"),
    ("no task ran", "no task ran"),
    ("expansion_hunter failed", "expansion_hunter failed"),
    ("female sample", "female sample: no Y chromosome"),
    (
        "INPUT=vcf",
        "INPUT=vcf: the gVCF beside the VCF is not read",
    ),
    ("HPO not set", "HPO not set"),
    ("ANCESTRY_PANEL=none", "switched off: ANCESTRY_PANEL=none"),
    (
        "ANCESTRY_FINE_DIR=none",
        "switched off: ANCESTRY_FINE_DIR=none",
    ),
    ("ARCHAIC_DIR=none", "switched off: ARCHAIC_DIR=none"),
    ("og family plan failed", "og family plan failed"),
    ("step 38 failed", "step 38 failed"),
    ("the family has", "the family has fewer than two samples"),
    (
        "no two samples of the family are marked as partners",
        "no two samples are marked as partners",
    ),
    ("waiting", "waiting for results from the family"),
];

/// The results other than a skip and a failure that are shown as they are.
/// No result reads as no result.
const PLAIN_RESULTS: [&str; 6] = ["", "ok", "planned", "started", "not finished", "not run"];

/// A step's result as the summary, the reports and the live page say it, in
/// fixed words only: a skipped step gives its reason in the words of
/// `SKIP_REASONS`, or reads "skipped" alone; a failed one gives its exit code
/// or reads "failed" alone; a result of no known form reads "unknown". The
/// log and the terminal keep the whole text. A result that went through this
/// once stays as it is.
pub fn shown_result(result: &str) -> String {
    if PLAIN_RESULTS.contains(&result) {
        return result.to_owned();
    }
    if result.starts_with("failed") {
        let exit = result
            .strip_prefix("failed (exit ")
            .and_then(|r| r.strip_suffix(')'))
            .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()));
        return if exit { result } else { "failed" }.to_owned();
    }
    if !result.starts_with("skipped") {
        return "unknown".to_owned();
    }
    let why = result
        .strip_prefix("skipped (")
        .and_then(|r| r.strip_suffix(')'))
        .unwrap_or_default();
    SKIP_REASONS
        .iter()
        .find(|(start, shown)| {
            why == *shown
                || why
                    .strip_prefix(start)
                    .is_some_and(|rest| rest.is_empty() || rest.starts_with([':', ',', ' ']))
        })
        .map_or_else(
            || "skipped".to_owned(),
            |(_, shown)| format!("skipped ({shown})"),
        )
}

/// One process's row of main.nf's `nextflow/process_status.tsv`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ProcessCounts {
    pub succeeded: i128,
    pub cached: i128,
    pub failed: i128,
    pub ignored: i128,
    pub unfinished: i128,
}

impl ProcessCounts {
    pub fn any(&self) -> bool {
        [
            self.succeeded,
            self.cached,
            self.failed,
            self.ignored,
            self.unfinished,
        ]
        .iter()
        .any(|&n| n != 0)
    }

    /// A task finished or came from the cache.
    pub fn ran(&self) -> bool {
        self.succeeded != 0 || self.cached != 0
    }

    /// A task failed, ignored or not.
    pub fn went_wrong(&self) -> bool {
        self.failed != 0 || self.ignored != 0
    }
}

/// The header of main.nf's table.
const PROCESS_STATUS: [&str; 6] = [
    "process",
    "succeeded",
    "cached",
    "failed",
    "ignored",
    "unfinished",
];

/// `{process name without the workflow prefix: counts}`; `None` without the
/// file, and for one that is not whole. main.nf writes the header, then one
/// row for each process, with five counts of 1 to 18 plain digits, and ends the
/// last line. One wrong row shows that the file was cut short or edited, and
/// then no other row is believed. run-all.sh reads the table by the same rules
/// (`process_table_whole`, scripts/lib/common.sh): change both. A header alone
/// is of a run that ended before it had a process: no step is done by it.
pub fn read_process_status(path: &Path) -> io::Result<Option<IndexMap<String, ProcessCounts>>> {
    if !path.is_file() {
        return Ok(None);
    }
    Ok(process_status(&fs::read(path)?))
}

fn process_status(bytes: &[u8]) -> Option<IndexMap<String, ProcessCounts>> {
    let text = std::str::from_utf8(bytes).ok()?.strip_suffix('\n')?;
    let mut rows = text.split('\n').map(|l| l.split('\t').collect::<Vec<_>>());
    if rows.next()? != PROCESS_STATUS {
        return None;
    }
    let count = |v: &str| {
        let digits = (1..=18).contains(&v.len()) && v.bytes().all(|b| b.is_ascii_digit());
        digits.then(|| v.parse().ok()).flatten()
    };
    let mut seen = HashSet::new();
    let mut out = IndexMap::new();
    for row in rows {
        let [process, succeeded, cached, failed, ignored, unfinished] = row[..] else {
            return None;
        };
        let named = |b: u8| b.is_ascii_alphanumeric() || b == b'_' || b == b':';
        if process.is_empty() || !process.bytes().all(named) || !seen.insert(process) {
            return None;
        }
        let name = process.rsplit(':').next().unwrap_or(process);
        out.insert(
            name.to_owned(),
            ProcessCounts {
                succeeded: count(succeeded)?,
                cached: count(cached)?,
                failed: count(failed)?,
                ignored: count(ignored)?,
                unfinished: count(unfinished)?,
            },
        );
    }
    Some(out)
}

/// Compare every route with the tasks that actually ended. The process table
/// has aggregate counts, so checking only that a producer ran loses samples.
pub(crate) fn alignment_complete(
    receipt: &str,
    input: &str,
    counts: &IndexMap<String, ProcessCounts>,
) -> bool {
    let Some((header, rows)) = receipt.strip_suffix('\n').and_then(|r| r.split_once('\n')) else {
        return false;
    };
    if header != "run\tsample\troute\tkey\tgeneration\tbam\tbai\tbam_sha256\tbai_sha256\tgroups" {
        return false;
    }
    let mut sources = IndexMap::new();
    for row in input.lines().skip(1) {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [id, kind, _] = fields[..] else {
            return false;
        };
        if kind != "vcf" && sources.insert(id, kind).is_some() {
            return false;
        }
    }
    let mut run = None;
    let mut want = IndexMap::new();
    let mut add = |name, n: i128| *want.entry(name).or_insert(0_i128) += n;
    let digest = |s: &str| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit());
    for row in rows.lines() {
        let f = row.split('\t').collect::<Vec<_>>();
        let [stamp, id, route, key, generation, bam, bai, bh, ih, groups] = f[..] else {
            return false;
        };
        let Some(source) = sources.shift_remove(id) else {
            return false;
        };
        if stamp.is_empty() || run.replace(stamp).is_some_and(|r| r != stamp) {
            return false;
        }
        if source != "fastq" {
            add("ALIGNMENT_PRECHECK", 1);
        }
        match (source, route) {
            ("fastq", "fastq") => add("ALIGN_MINIMAP2", 1),
            ("bam", "bam") => (),
            ("bam", "private") => add("PRIVATE_BAI", 1),
            ("cram", "cram") => add("CRAM_TO_BAM", 1),
            ("bam" | "cram", "hit" | "miss") => {
                if !digest(key)
                    || !digest(bh)
                    || !digest(ih)
                    || !generation.strip_prefix("g.").is_some_and(|s| {
                        s.len() == 8 && s.bytes().all(|b| b.is_ascii_alphanumeric())
                    })
                    || bam != format!("aligned/realigned/{key}/{generation}/{id}_sorted.bam")
                    || bai != format!("{bam}.bai")
                {
                    return false;
                }
                add("VERIFY_REALIGN", 1);
                if route == "miss" {
                    let Ok(n) = groups.parse::<u32>() else {
                        return false;
                    };
                    if n == 0 {
                        return false;
                    }
                    add("RECOVER_READS", 1);
                    add("REALIGN_RG", i128::from(n));
                    add("FINALIZE_REALIGN", 1);
                    add("PUBLISH_REALIGN", 1);
                }
            }
            _ => return false,
        }
    }
    sources.is_empty()
        && [
            "ALIGNMENT_PRECHECK",
            "ALIGN_MINIMAP2",
            "PRIVATE_BAI",
            "CRAM_TO_BAM",
            "VERIFY_REALIGN",
            "RECOVER_READS",
            "REALIGN_RG",
            "FINALIZE_REALIGN",
            "PUBLISH_REALIGN",
        ]
        .iter()
        .all(|&p| {
            counts.get(p).map_or(0, |c| c.succeeded + c.cached)
                == want.get(p).copied().unwrap_or_default()
        })
}

#[test]
fn mixed_routes_need_every_shard_and_publication() {
    let header = "run\tsample\troute\tkey\tgeneration\tbam\tbai\tbam_sha256\tbai_sha256\tgroups\n";
    let input = "sample\tinput\tgvcf\nA\tbam\tyes\nB\tcram\tyes\nC\tfastq\tyes\n";
    let key = "a".repeat(64);
    let row = |id, route, n| {
        let bam = format!("aligned/realigned/{key}/g.12345678/{id}_sorted.bam");
        format!("run\t{id}\t{route}\t{key}\tg.12345678\t{bam}\t{bam}.bai\t{key}\t{key}\t{n}\n")
    };
    let receipt = format!(
        "{header}{}{}run\tC\tfastq\t-\t-\t-\t-\t-\t-\t0\n",
        row("A", "miss", 2),
        row("B", "hit", 0)
    );
    let counts: IndexMap<_, _> = [
        ("ALIGNMENT_PRECHECK", 2),
        ("ALIGN_MINIMAP2", 1),
        ("RECOVER_READS", 1),
        ("REALIGN_RG", 2),
        ("FINALIZE_REALIGN", 1),
        ("VERIFY_REALIGN", 2),
        ("PUBLISH_REALIGN", 1),
    ]
    .into_iter()
    .map(|(p, cached)| {
        (
            p.to_owned(),
            ProcessCounts {
                cached,
                ..Default::default()
            },
        )
    })
    .collect();
    assert!(alignment_complete(&receipt, input, &counts));
    for p in [
        "ALIGN_MINIMAP2",
        "REALIGN_RG",
        "VERIFY_REALIGN",
        "PUBLISH_REALIGN",
    ] {
        let mut cut = counts.clone();
        cut[p].cached -= 1;
        assert!(!alignment_complete(&receipt, input, &cut));
    }
    assert!(!alignment_complete(
        &receipt.replace("hit", "pending"),
        input,
        &counts
    ));
}

/// What no sample of a run had, so that a step which reads it had no task.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct NoSampleHad {
    pub fastq: bool,
    /// FASTQ, BAM or CRAM: each sample started from a VCF.
    pub reads: bool,
    /// Its own gVCF, or one that `DeepVariant` writes.
    pub gvcf: bool,
}

/// main.nf's `process_input.tsv`, beside its table `table`. After the table it
/// writes the sample, `fastq`, `bam`, `cram` or `vcf`, and `yes` or `no` for a gVCF
/// on each line. Without the last column the gVCF is not known, so it counts as
/// there. A record says nothing when it is older than the table (of another run),
/// or when one line has another value or number of columns; nor does no record, as
/// an earlier release leaves it.
pub fn read_no_sample_had(table: &Path) -> NoSampleHad {
    use pycompat::mtime::mtime;
    let path = table.with_file_name("process_input.tsv");
    let read = || {
        let same_run = path.is_file() && mtime(&path).ok()? >= mtime(table).ok()?;
        no_sample_had(&fs::read(&path).ok().filter(|_| same_run)?)
    };
    read().unwrap_or_default()
}

fn no_sample_had(bytes: &[u8]) -> Option<NoSampleHad> {
    let text = std::str::from_utf8(bytes).ok()?.strip_suffix('\n')?;
    let (header, rows) = text.split_once('\n')?;
    let with_gvcf = match header {
        "sample\tinput\tgvcf" => true,
        "sample\tinput" => false,
        _ => return None,
    };
    let mut no = NoSampleHad {
        fastq: true,
        reads: true,
        gvcf: true,
    };
    for row in rows.split('\n') {
        let (sample, input, gvcf) = match (with_gvcf, &row.split('\t').collect::<Vec<_>>()[..]) {
            (true, &[sample, input, gvcf]) => (sample, input, gvcf),
            (false, &[sample, input]) => (sample, input, "yes"),
            _ => return None,
        };
        if sample.is_empty()
            || !["fastq", "bam", "cram", "vcf"].contains(&input)
            || !["yes", "no"].contains(&gvcf)
        {
            return None;
        }
        no.fastq &= input != "fastq";
        no.reads &= input == "vcf";
        no.gvcf &= gvcf == "no";
    }
    Some(no)
}

/// The weblog messages of an events file: one JSON object per line; a
/// line that is not a JSON object is skipped. No file is no message.
pub fn read_events(path: Option<&Path>) -> io::Result<Vec<Value>> {
    let Some(lines) = (match path {
        Some(p) => lines(p)?,
        None => None,
    }) else {
        return Ok(Vec::new());
    };
    Ok(events_from_lines(lines.iter().map(String::as_str)))
}

/// Decode the JSON objects in a saved weblog snapshot.
pub fn events_from_lines<'a>(lines: impl IntoIterator<Item = &'a str>) -> Vec<Value> {
    lines
        .into_iter()
        .map(|l| pycompat::text::strip(l, None))
        .filter(|l| !l.is_empty())
        .filter_map(|l| loads(l).ok())
        .filter(|v| matches!(v, Value::Object(_)))
        .collect()
}

/// `{section: (source path as summary.json gives it, its file time now)}`
/// from `SAMPLE_DIR/summary.json`; only each section's `source` is read.
/// No summary, or one that cannot be read, gives nothing.
pub fn summary_sources(sample_dir: &Path) -> IndexMap<String, (String, f64)> {
    let mut out = IndexMap::new();
    let Ok(text) = crate::util::read_text(&sample_dir.join("summary.json")) else {
        return out;
    };
    let Ok(Value::Object(top)) = loads(&text) else {
        return out;
    };
    let Some(Value::Object(secs)) = top.get("sections") else {
        return out;
    };
    for (k, v) in secs {
        let Value::Object(sec) = v else { continue };
        let Some(Value::Str(src)) = sec.get("source") else {
            continue;
        };
        if src.is_empty() {
            continue;
        }
        if let Ok(t) = pycompat::mtime::mtime(sample_dir.join(src)) {
            out.insert(k.clone(), (src.clone(), t));
        }
    }
    out
}

/// `run_manifest.tsv` as `{(section, key): value}`; nothing when there is
/// none. A value with tabs keeps them.
pub fn read_manifest(path: Option<&Path>) -> io::Result<IndexMap<(String, String), String>> {
    let mut rows = IndexMap::new();
    let Some(lines) = (match path {
        Some(p) => lines(p)?,
        None => None,
    }) else {
        return Ok(rows);
    };
    for line in &lines {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() >= 3 && !c[0].starts_with('#') {
            rows.insert((c[0].to_owned(), c[1].to_owned()), c[2..].join("\t"));
        }
    }
    Ok(rows)
}

pub const PREFERENCE: &str = ".owngenome-secondary-findings";
pub const FIELD: &str = "secondary_findings";

/// The preference saved separately from any recorded launch command.
pub fn saved_secondary_findings(dir: &Path) -> io::Result<Option<bool>> {
    match std::fs::read_to_string(dir.join(PREFERENCE)) {
        Ok(value) => match value.trim() {
            "true" => Ok(Some(true)),
            "false" => Ok(Some(false)),
            _ => Err(io::Error::new(io::ErrorKind::InvalidData, PREFERENCE)),
        },
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
    }
}

/// Read the current preference. On older runs the recorded launcher command
/// can still be the only record of the opt-out.
pub fn secondary_findings_enabled(dir: &Path) -> io::Result<bool> {
    secondary_findings_enabled_where(dir, |_| Ok(true))
}

/// Apply the caller's path policy to both sources of the preference.
pub fn secondary_findings_enabled_where(
    dir: &Path,
    allows: impl Fn(&Path) -> io::Result<bool>,
) -> io::Result<bool> {
    if allows(&dir.join(PREFERENCE))?
        && let Some(value) = saved_secondary_findings(dir)?
    {
        return Ok(value);
    }
    let path = dir.join("logs/run_status.tsv");
    let status = if allows(&path)? {
        read_run_status(&path)?
    } else {
        None
    };
    Ok(status.is_none_or(|status| {
        if let Some(value) = status.meta.get("cpsr_secondary_findings") {
            return value != "false";
        }
        !status
            .meta
            .get("command")
            .and_then(|command| shlex::split(command))
            .is_some_and(|words| recorded_opt_out(&words))
    }))
}

fn recorded_opt_out(words: &[String]) -> bool {
    // cd, working directory, &&, assignments, run-all.sh, sample, sex, switches
    let Some(launcher) = words
        .iter()
        .skip(3)
        .position(|word| word == "run-all.sh" || word.ends_with("/run-all.sh"))
        .map(|index| index + 3)
    else {
        return false;
    };
    let mut off = words[3..launcher]
        .iter()
        .any(|word| word == "CPSR_SECONDARY_FINDINGS=false");
    let mut args = words.iter().skip(launcher + 3);
    while let Some(arg) = args.next() {
        let setting = if arg == "--cpsr_secondary_findings" {
            args.next().map(String::as_str)
        } else {
            arg.strip_prefix("--cpsr_secondary_findings=")
        };
        if let Some(setting) = setting {
            off = setting == "false";
        }
    }
    off
}

/// This artifact was generated with filtering enabled.
pub fn filtered(value: &Value) -> bool {
    matches!(value, Value::Object(fields) if fields.get(FIELD) == Some(&Value::Bool(false)))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> std::path::PathBuf {
        og_io::scratch::new_dir(&format!("og-files-{name}"))
    }

    #[test]
    fn a_skipped_step_gives_its_reason_in_fixed_words() {
        for (result, want) in [
            ("ok", "ok"),
            ("planned", "planned"),
            ("failed (exit 1)", "failed (exit 1)"),
            ("skipped", "skipped"),
            ("skipped ()", "skipped"),
            ("skipped (no BAM)", "skipped (no BAM)"),
            (
                "skipped (no BAM, old result kept)",
                "skipped (no BAM, old result kept)",
            ),
            ("skipped (no BAMBOO)", "skipped"),
            ("skipped (no gVCF: P1/vcf/P1.g.vcf.gz)", "skipped (no gVCF)"),
            (
                "skipped (data not installed: reference/panel.bed)",
                "skipped (data not installed)",
            ),
            (
                "skipped (needs VEP, data not installed: vep_cache/info.txt)",
                "skipped (needs VEP)",
            ),
            ("skipped (not run: exome)", "skipped (not run on an exome)"),
            (
                "skipped (opt-in: add mocha to TOOLS)",
                "skipped (opt-in, not selected)",
            ),
            (
                "skipped (waiting: P2 has no ClinVar hits yet (step 06 writes it))",
                "skipped (waiting for results from the family)",
            ),
            (
                "skipped (not installed: setup.sh --cyrius (non-commercial licence))",
                "skipped (not installed)",
            ),
            (
                "skipped (step 38 failed, and the couple screen starts only after the family check passed)",
                "skipped (step 38 failed)",
            ),
            (
                "skipped (the family has 1 sample with a row (P2); the family analysis needs two or more)",
                "skipped (the family has fewer than two samples)",
            ),
            ("", ""),
            ("not finished", "not finished"),
            ("failed", "failed"),
            ("failed (exit 1: /srv/p2/calls.vcf)", "failed"),
            ("failed (P2.bam is missing)", "failed"),
            ("Skipped (data not installed: /srv/p2/panel.bed)", "unknown"),
            (" ok", "unknown"),
            ("ok (P2)", "unknown"),
            ("skipped (P2 is not in the family file)", "skipped"),
            ("skipped (no BAM", "skipped"),
        ] {
            assert_eq!(shown_result(result), want, "{result}");
            assert_eq!(shown_result(want), want, "{want}: a second time");
        }
        for (start, shown) in SKIP_REASONS {
            let want = format!("skipped ({shown})");
            for result in [start, shown, &format!("{start}: P2")] {
                assert_eq!(shown_result(&format!("skipped ({result})")), want);
            }
        }
        let st = RunStatus::from_text("step\t07\tskipped (no gVCF: a/b.g.vcf.gz)\n");
        assert_eq!(st.steps["07"], "skipped (no gVCF: a/b.g.vcf.gz)");
        assert_eq!(st.shown().steps["07"], "skipped (no gVCF)");
    }

    /// The reasons run-all.sh can give for a skipped step, up to the first
    /// quote or bracket in each: what a `plan` line and the functions it
    /// calls print, and the rows it writes itself. A reason that comes whole
    /// from og family plan is not among them.
    fn reasons_of(script: &str) -> std::collections::BTreeSet<String> {
        let starts = [
            "plan() {",
            "need() {",
            "optin() {",
            "hifi() {",
            "NOGV=",
            "NOSCORE=",
        ];
        let printed = [
            ("echo '", '\''),
            ("echo \"", '"'),
            ("NOGV=\"", '"'),
            ("r=\"", '"'),
            ("r=${r:-", '}'),
        ];
        let rows = [
            ("\\tskipped (", ')'),
            ("=\"skipped (", ')'),
            ("$'skipped\\t", '\''),
        ];
        let mut out = std::collections::BTreeSet::new();
        let (mut near, mut body) = (0, false);
        for line in script.lines().filter(|l| !l.trim_start().starts_with('#')) {
            let line_start = line.trim_start();
            if line.contains("plan \"") || starts.iter().any(|s| line_start.starts_with(s)) {
                // the statement can go on for two lines
                near = 3;
                body = line.ends_with('{') || line_start.starts_with("plan() {");
            }
            let marks = printed.iter().filter(|_| near > 0 || body).chain(&rows);
            for (open, close) in marks {
                for text in line.split(open).skip(1) {
                    let text = text.split(*close).next().unwrap_or_default();
                    let reason = text.starts_with(|c: char| c.is_alphabetic());
                    if reason && !text.starts_with("ERROR") && !text.starts_with("NOTE") {
                        out.insert(text.to_owned());
                    }
                }
            }
            near = if near > 0 { near - 1 } else { 0 };
            body &= line != "}";
        }
        out
    }

    /// A new reason in run-all.sh needs its fixed words in `SKIP_REASONS`.
    #[test]
    fn each_reason_of_run_all_has_fixed_words() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../scripts/run-all.sh");
        let script = std::fs::read_to_string(path).unwrap();
        let plain = |script: &str| -> Vec<String> {
            reasons_of(script)
                .into_iter()
                .filter(|r| shown_result(&format!("skipped ({r})")) == "skipped")
                .collect()
        };
        assert_eq!(plain(&script), Vec::<String>::new());
        let found = reasons_of(&script);
        for reason in [
            "no BAM",
            "not in TOOLS",
            "not run: exome",
            "needs PRS",
            "ARCHAIC_DIR=none",
            "og family plan failed",
        ] {
            assert!(found.contains(reason), "{reason} is not in {found:?}");
        }
        for start in [
            "opt-in: ",
            "not installed: ",
            "HPO not set",
            "step 38 failed",
            "INPUT=vcf",
            "not PacBio HiFi",
        ] {
            assert!(
                found.iter().any(|r| r.starts_with(start)),
                "{start}: {found:?}"
            );
        }
        // control: a new reason with no words of its own is seen
        let new = "plan \"99 New step\" new \"$(echo 'the moon is full')\"\n";
        assert_eq!(plain(&format!("{script}{new}")), ["the moon is full"]);
    }

    #[test]
    fn run_status_last_row_wins() {
        let d = tmp("rs");
        let p = d.join("run_status.tsv");
        std::fs::write(
            &p,
            "# x\nmeta\tstarted_epoch\t1767344400\nstep\t11\tplanned\nstep\t11\tok\nstep\t14\tskipped (no BAM)\nshort\tx\n",
        )
        .unwrap();
        let st = read_run_status(&p).unwrap().unwrap();
        assert_eq!(st.started(), Some(1_767_344_400.0));
        assert_eq!(st.steps["11"], "ok");
        assert_eq!(st.steps["14"], "skipped (no BAM)");
        assert!(read_run_status(&d.join("none")).unwrap().is_none());
        let bytes = std::fs::read(&p).unwrap();
        assert_eq!(parse_run_status(&bytes).unwrap(), st);
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn secondary_findings_follow_the_recorded_launcher_command() {
        let d = tmp("sf-recorded");
        let logs = d.join("logs");
        std::fs::create_dir(&logs).unwrap();
        let status = logs.join("run_status.tsv");
        for command in [
            "cd '/run folder' && CPSR_SECONDARY_FINDINGS=false ./scripts/run-all.sh S male",
            "cd /run && ./scripts/run-all.sh S male --cpsr_secondary_findings false",
            "cd /run && ./scripts/run-all.sh S male --cpsr_secondary_findings=false",
        ] {
            std::fs::write(&status, format!("meta\tcommand\t{command}\n")).unwrap();
            assert!(!secondary_findings_enabled(&d).unwrap(), "{command}");
        }
        std::fs::write(d.join(PREFERENCE), "true\n").unwrap();
        assert!(secondary_findings_enabled(&d).unwrap());
        std::fs::remove_dir_all(d).unwrap();
    }

    /// The Bash reader's answer to the same table.
    fn whole_in_bash(table: &Path) -> bool {
        let common = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/lib/common.sh");
        std::process::Command::new("bash")
            .args(["-c", ". \"$0\"; process_table_whole \"$1\""])
            .args([common.as_path(), table])
            .status()
            .unwrap()
            .success()
    }

    /// One wrong row, and the table says nothing, here and in run-all.sh.
    #[test]
    fn a_process_table_counts_only_when_it_is_whole() {
        let d = tmp("ps");
        let p = d.join("ps.tsv");
        let head = "process\tsucceeded\tcached\tfailed\tignored\tunfinished\n";
        let good = format!("{head}W:A\t1\t0\t0\t0\t0\nB\t0\t12\t0\t0\t0\n");
        std::fs::write(&p, &good).unwrap();
        let ps = read_process_status(&p).unwrap().unwrap();
        assert_eq!((ps["A"].succeeded, ps["B"].cached), (1, 12));
        assert!(whole_in_bash(&p));
        std::fs::write(&p, good.replace("\t12\t", "\t999999999999999999\t")).unwrap();
        assert!(read_process_status(&p).unwrap().is_some() && whole_in_bash(&p));
        std::fs::write(&p, head).unwrap();
        assert_eq!(read_process_status(&p).unwrap(), Some(IndexMap::new()));
        assert!(!whole_in_bash(&p));
        for bad in [
            String::new(),
            good.replace("succeeded\tcached", "cached\tsucceeded"),
            good.replace("\tunfinished\n", "\n"),
            good.replacen(head, "", 1),
            good.replace("\t12\t", "\t1bad\t"),
            good.replace("\t12\t", "\t-1\t"),
            good.replace("\t12\t", "\t+1\t"),
            good.replace("\t12\t", "\t 1\t"),
            good.replace("\t12\t", "\t\t"),
            good.replace("\t12\t", "\t1.0\t"),
            // More than a count can be, up to the sum that has no i128.
            good.replace("\t12\t", "\t1000000000000000000\t"),
            good.replace("\t0\t12\t", &format!("\t{}\t1\t", i128::MAX)),
            good.replace("\t0\t12\t", &format!("\t1\t{}\t", "9".repeat(60))),
            // Cut short: in a row, after a count, and before the end of a line.
            format!("{good}C\t1\t0\n"),
            format!("{good}C\t1\t0\t0\t0"),
            format!("{good}C\t1\t0\t0\t0\t\n"),
            good.trim_end().to_owned(),
            format!("{good}C\t1\t0\t0\t0\t0\t0\n"),
            format!("{good}\n"),
            format!("{good}\t1\t0\t0\t0\t0\n"),
            format!("{good}W:A\t0\t0\t0\t0\t1\n"),
            good.replace('\n', "\r\n"),
        ] {
            std::fs::write(&p, &bad).unwrap();
            assert_eq!(read_process_status(&p).unwrap(), None, "{bad:?}");
            assert!(!whole_in_bash(&p), "{bad:?}");
        }
        std::fs::remove_dir_all(&d).unwrap();
        assert_eq!(read_process_status(&p).unwrap(), None);
    }

    #[test]
    fn events_skip_bad_lines() {
        let d = tmp("ev");
        let p = d.join("e.jsonl");
        std::fs::write(
            &p,
            "{\"event\":\"started\"}\nnot json\n[1]\n\n  {\"event\":\"completed\"}  \n",
        )
        .unwrap();
        assert_eq!(read_events(Some(&p)).unwrap().len(), 2);
        assert!(read_events(None).unwrap().is_empty());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
