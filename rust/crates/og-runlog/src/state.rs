//! Where one sample's run stands, step by step: `run_state.json`.
//!
//! Per step, run-all.sh's last row decides (`ok`, `failed`, `skipped
//! (reason)`, `not finished`). A `planned` step, or one with no row, takes
//! its state from main.nf's process table when the run has ended, else from
//! its tasks so far; a planned step with neither is waiting (or not
//! finished once the run has ended), a step with no row and no task is not
//! planned. A waiting or running step whose summary section was written
//! before this run started carries `earlier_result`: that file is from an
//! earlier run and is being redone.

use crate::files::{self, NoSampleHad, ProcessCounts, RunStatus};
use crate::lock::{self, Owner};
use crate::steps::{Step, stale_after};
use crate::tasks::{self, Task, done_bad};
use crate::util::{Obj, list, opt_f, opt_s, py_max, py_min, s};
use indexmap::IndexMap;
use jiff::tz::TimeZone;
use og_nf::time::{RUN_ALL_UTC, iso, parse_iso8601, parse_utc};
use pycompat::json::Value;
use std::collections::HashSet;
use std::io;
use std::path::{Path, PathBuf};

pub const SCHEMA_VERSION: i128 = 1;

/// A step's state.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepState {
    Waiting,
    Running,
    Done,
    Failed,
    Skipped,
    NotFinished,
    NotPlanned,
}

impl StepState {
    pub fn as_str(self) -> &'static str {
        match self {
            StepState::Waiting => "waiting",
            StepState::Running => "running",
            StepState::Done => "done",
            StepState::Failed => "failed",
            StepState::Skipped => "skipped",
            StepState::NotFinished => "not finished",
            StepState::NotPlanned => "not planned",
        }
    }
}

/// The run's state. `Stopped`: no end record, and its run lock shows that it
/// was cut off, or nothing was heard from it for longer than `stale_after`
/// (the second only when the caller asks for it).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunState {
    NotStarted,
    Running,
    Stopped,
    Finished,
}

impl RunState {
    pub fn as_str(self) -> &'static str {
        match self {
            RunState::NotStarted => "not started",
            RunState::Running => "running",
            RunState::Stopped => "stopped",
            RunState::Finished => "finished",
        }
    }
}

/// How many of a process's tasks are in each state.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Counts {
    pub waiting: i128,
    pub running: i128,
    pub done: i128,
    pub cached: i128,
    pub failed: i128,
}

/// A section file an earlier run left, which this run is redoing.
#[derive(Debug, Clone, PartialEq)]
pub struct Earlier {
    pub section: String,
    pub source: String,
    pub file_date: Option<String>,
}

/// One step of the state.
#[derive(Debug, Clone, PartialEq)]
pub struct StepOut<'a> {
    pub step: &'a Step,
    pub state: StepState,
    pub reason: Option<String>,
    pub note: Option<String>,
    pub earlier: Option<Earlier>,
    pub started_utc: Option<String>,
    pub ended_utc: Option<String>,
    /// The step's processes that have tasks, in catalogue order.
    pub processes: Vec<(&'a str, Counts)>,
}

/// The whole state.
#[derive(Debug, Clone, PartialEq)]
pub struct State<'a> {
    pub sample: String,
    pub generated: f64,
    pub run: RunState,
    pub started: Option<f64>,
    /// run-all.sh's `meta finished_utc`, as ISO 8601 when it has its usual
    /// form, else as it is.
    pub finished_utc: Option<String>,
    pub declared_sex: Option<String>,
    pub status_file: bool,
    /// When the run was last heard from; only when the caller asked.
    pub last_heard: Option<f64>,
    pub steps: Vec<StepOut<'a>>,
}

/// What [`build`] reads.
#[derive(Default)]
pub struct Inputs<'a> {
    pub status: Option<&'a RunStatus>,
    pub process_status: Option<&'a IndexMap<String, ProcessCounts>>,
    /// What no sample of that table had ([`files::read_no_sample_had`]).
    pub no_sample_had: NoSampleHad,
    pub trace_tasks: Vec<Task>,
    pub event_tasks: Vec<Task>,
    /// The weblog messages, for the run's own start and end.
    pub events: &'a [Value],
    /// `{section: (source, file time)}` of the last summary.
    pub sources: IndexMap<String, (String, f64)>,
    /// When the run's own files last changed. Without it a run is never
    /// called stopped.
    pub heard: Option<f64>,
}

pub(crate) fn counts_of<'t>(ts: impl IntoIterator<Item = &'t Task>) -> Counts {
    let mut c = Counts::default();
    for t in ts {
        match t.status.as_str() {
            "CACHED" => c.cached += 1,
            "COMPLETED" => c.done += 1,
            s if done_bad(s) => c.failed += 1,
            "RUNNING" => c.running += 1,
            _ => c.waiting += 1,
        }
    }
    c
}

/// Pairs `(first, next)` of one step's processes where a task of `next`
/// always follows once a task of `first` has ended well: `next` reads
/// `first`'s output, and nothing in main.nf or workflows/*.nf can leave it
/// out after that. SLIVAR_PRIORITIZE and CODON_PHASE read the same VCF beside
/// each other, so either can end first: they are a pair in both directions,
/// which only says that a step with one of them needs the other. A trace has
/// a row only for a task that has ended, so while `next` waits or runs, the trace shows `first` alone; these pairs
/// keep such a step from reading done before its last process ends. They
/// apply when the run's tasks come from the trace alone: weblog messages
/// show a task from the moment Nextflow submits it.
pub const FOLLOWS: &[(&str, &str)] = &[
    ("DEEPVARIANT", "VCF_PRECHECK"),
    ("GVCF_PRECHECK", "VCF_PRECHECK"),
    ("CLINVAR_SCREEN", "CLINVAR_CDNA_CHECK"),
    ("PHARMCAT_PREPROCESS", "PHARMCAT"),
    ("HLA_QC_READS", "HLA_QC"),
    ("STRANGER", "STRANGER_RFC1"),
    ("MITO_EXTRACT_CHRM", "MITO_HAPLOGROUP"),
    ("VEP_NORM", "VEP"),
    ("DUPHOLD", "DUPHOLD_FILTER"),
    ("CPSR", "CPSR_CDNA_CHECK"),
    ("CNVPYTOR", "CNVPYTOR_VCF"),
    ("DELLY", "DELLY_BCF2VCF"),
    ("MITO_VARIANTS", "MITO_VARIANTS_ANNOTATE"),
    ("SURVIVOR_MERGE", "SURVIVOR_SORT"),
    ("PRS_SCORE_SITES", "PRS"),
    ("PRS", "PRS_SUMMARY"),
    ("ANCESTRY_FINE_GENOTYPE", "ANCESTRY_FINE_FRACTIONS"),
    ("ANCESTRY_FINE_FRACTIONS", "ANCESTRY_FINE_PHASE"),
    ("ANCESTRY_FINE_PHASE", "ANCESTRY_FINE_PAINT"),
    ("ANCESTRY_FINE_PAINT", "ANCESTRY_FINE_REPORT"),
    ("VCFANNO", "VCFANNO_INDEX"),
    ("SLIVAR_PRIORITIZE", "SLIVAR"),
    ("SLIVAR", "COMPHET_PHASE"),
    ("SLIVAR_PRIORITIZE", "CODON_PHASE"),
    ("CODON_PHASE", "SLIVAR_PRIORITIZE"),
    ("SOMALIER", "SOMALIER_RELATE"),
    ("PARAPHASE_CHECK", "PARAPHASE"),
    ("PARAPHASE", "PARAPHASE_REPORT"),
    ("Y_PILEUP", "Y_HAPLOGROUP"),
    ("TRAITS_SITES", "TRAITS"),
    ("TRAITS_PHASE", "TRAITS"),
    ("ARCHAIC_GENOTYPES", "ARCHAIC_IBDMIX"),
    ("ARCHAIC_IBDMIX", "ARCHAIC_REPORT"),
    ("ANCIENT_SITES", "ANCIENT_GENO"),
    ("ANCIENT_GENO", "ANCIENT_PCA"),
    ("ANCIENT_PCA", "ANCIENT_REPORT"),
    ("LPA_DEPTH", "LPA"),
    ("VIRAL_READS", "VIRAL_REPORT"),
    ("EXOMISER_PREPARE", "EXOMISER"),
    ("EXOMISER", "EXOMISER_REPORT"),
    ("CHIP_MUTECT2", "CHIP_ANNOTATE"),
    ("CHIP_ANNOTATE", "CHIP_REPORT"),
    ("MEI_DEPTH", "MEI"),
    ("MEI", "MEI_REPORT"),
    ("MOCHA_PREP", "MOCHA_PHASE"),
    ("MOCHA_PHASE", "MOCHA_CALL"),
    ("MOCHA_CALL", "MOCHA_REPORT"),
];

/// A process of the step that has no task yet, though a task of a process
/// of the same step it always follows ([`FOLLOWS`]) has ended well.
fn next_due(procs: &[String], ts: &[&Task]) -> bool {
    let mine = |p: &str| procs.iter().any(|x| x == p);
    let has = |p: &str| ts.iter().any(|t| t.process == p);
    let ended_well = |p: &str| {
        ts.iter()
            .any(|t| t.process == p && tasks::done_ok(&t.status))
    };
    FOLLOWS
        .iter()
        .any(|(first, next)| mine(first) && mine(next) && ended_well(first) && !has(next))
}

/// The step from its tasks so far. When its tasks all ended well but one of
/// its producers has no task yet, or with `trace_only` a process that always
/// follows, it is running while the run goes and not finished once the run
/// has ended: CYP2D6_DEPTH alone writes no step 32 result. A run that stopped
/// leaves such a step running, like one whose task it cut off. While the run goes
/// and sends messages, a producer whose own table only adds to that of the
/// producer before it ([`FOLLOWS`]) is not waited for: the first table can be read.
fn state_from_tasks(
    step: &Step,
    ts: &[&Task],
    trace_only: bool,
    run: RunState,
) -> Option<StepState> {
    if ts.is_empty() {
        return None;
    }
    let c = counts_of(ts.iter().copied());
    let ended_well = |p: &str| {
        ts.iter()
            .any(|t| t.process == p && tasks::done_ok(&t.status))
    };
    let adds_to_a_table = |p: &str| {
        FOLLOWS.iter().any(|(first, next)| {
            *next == p && step.producers.iter().any(|x| x == first) && ended_well(first)
        })
    };
    let no_result = || {
        step.producers.iter().any(|p| {
            !ts.iter().any(|t| t.process == *p)
                && (trace_only || run != RunState::Running || !adds_to_a_table(p))
        })
    };
    Some(if c.failed > 0 {
        StepState::Failed
    } else if c.running > 0 || (c.waiting > 0 && (c.done > 0 || c.cached > 0)) {
        StepState::Running
    } else if c.waiting > 0 {
        StepState::Waiting
    } else if no_result() || (trace_only && next_due(&step.processes, ts)) {
        if run == RunState::Finished {
            StepState::NotFinished
        } else {
            StepState::Running
        }
    } else {
        StepState::Done
    })
}

/// The processes that a whole run can leave without a task.
const RECOVERY: [&str; 12] = [
    "PRIVATE_BAI",
    "PROBE_CRAM_REF",
    "FETCH_CRAM_REF",
    "RECOVER_READS",
    "REALIGN_INDEX",
    "BWA_REALIGN_INDEX",
    "REALIGN_FASTP",
    "BWA_REALIGN_SAM",
    "REALIGN_RG",
    "FINALIZE_REALIGN",
    "VERIFY_REALIGN",
    "PUBLISH_REALIGN",
];

const IDLE: [&str; 8] = [
    "MULTIQC_COHORT",
    "SOMALIER_RELATE_COHORT",
    "PGX_CONSENSUS",
    "BLOODTYPE_DEPTH",
    "TRAITS_PHASE",
    "ALIGNMENT_PRECHECK",
    "CRAM_TO_BAM",
    "GVCF_PRECHECK",
];

/// HAPLOCHECK gets no task when step 20 made no calls (it did not run, had no
/// BAM or failed), as run-all.sh reads it.
fn no_haplocheck_task_expected(ps: &IndexMap<String, ProcessCounts>) -> bool {
    ps.get("MITO_VARIANTS")
        .is_none_or(|r| !r.ran() || r.went_wrong())
}

/// The aligner and its index get no task in a run from a BAM or a CRAM, nor
/// `DeepVariant` in one from a VCF: the check of that input ran in their place.
/// An index with no alignment is a step cut short.
fn starts_past(p: &str, ps: &IndexMap<String, ProcessCounts>) -> bool {
    let ran = |p: &str| ps.get(p).is_some_and(ProcessCounts::ran);
    match p {
        "MINIMAP2_INDEX" => ran("ALIGN_MINIMAP2") || ran("ALIGNMENT_PRECHECK"),
        // With VERIFY_REALIGN in the table, check_alignment_route has compared the
        // recorded route with the tasks, so no later step has to show that the
        // alignment was used: an exome has no INDEXCOV, and its calling can fail. An
        // older table has no such row: there, an index with no alignment is the sign.
        "ALIGN_MINIMAP2" => {
            ran("ALIGNMENT_PRECHECK")
                && (ps.contains_key("VERIFY_REALIGN") || !ran("MINIMAP2_INDEX"))
        }
        "DEEPVARIANT" => ran("VCF_PRECHECK"),
        _ => false,
    }
}

/// None of the step's processes (`rows`) had a task in a run whose tasks all
/// ended well, such as the read trimming in a run from a BAM.
fn left_out(rows: &[(&str, &ProcessCounts)], all: &IndexMap<String, ProcessCounts>) -> bool {
    !rows.iter().any(|(_, r)| r.any()) && ended_well(all)
}

/// All tasks of the run ended well. Every run checks a VCF, so one with no task
/// of `VCF_PRECHECK` stopped before it had one.
fn ended_well(all: &IndexMap<String, ProcessCounts>) -> bool {
    all.values().any(ProcessCounts::ran)
        && all.get("VCF_PRECHECK").is_none_or(ProcessCounts::ran)
        && !all.values().any(|r| r.went_wrong() || r.unfinished != 0)
}

/// The steps that main.nf cannot run for a sample without reads: the trimming, the
/// alignment, and each step that reads what these wrote. The catalogue names every
/// step whose result is read, also one that is used only when it is there, such as
/// the BAM's for CPIC. So one upstream that needs reads is not enough: a step needs
/// them when the alignment is an upstream, or when all of its upstreams need them.
/// Not the calling (03), which checks the VCF then. The consensus (36) is the one
/// exception: it reads `PharmCAT`'s step too, but starts from the BAM (workflows/pgx.nf).
/// A test holds the answer for each step, as main.nf feeds it.
fn need_reads(steps: &[Step]) -> HashSet<&str> {
    let mut need = HashSet::from(["01b", "02", "36"]);
    loop {
        let before = need.len();
        for s in steps.iter().filter(|s| s.step != "03") {
            let up = &s.upstream;
            if up.iter().any(|u| u == "02")
                || !up.is_empty() && up.iter().all(|u| need.contains(u.as_str()))
            {
                need.insert(&s.step);
            }
        }
        if need.len() == before {
            return need;
        }
    }
}

/// The step whose one process trims the FASTQ of a sample: workflows/upstream.nf
/// gives FASTP `ch_fastq`, the rows with a FASTQ.
const NEEDS_FASTQ: &str = "01b";

/// The steps whose first process reads `ch_gvcf` of main.nf, so without a gVCF none
/// of theirs has a task, and main.nf says "skipped" for the sample:
/// - 40: `CONSUMER_EXPORT(ch_export_in)`, workflows/clinical.nf
/// - 42: `TRAITS_SITES(ch_gvcf)`, main.nf
/// - 43: `ARCHAIC_GENOTYPES(ch_vcf joined with ch_gvcf)`, main.nf
/// - 44: `ANCIENT_SITES(ch_gvcf)`, main.nf
const NEED_GVCF: [&str; 4] = ["40", "42", "43", "44"];

/// The step had no task for a sample because no sample had what it reads, in a run
/// that ended well. A step that needs reads (`need_reads`) has no result then: none
/// of its producers had a task. Another process of it can have had one, such as
/// `T1K_BUILD`, which makes a reference and needs no sample. A step that needs a
/// FASTQ or a gVCF has no process with a task at all.
fn had_nothing_to_read(
    step: &Step,
    no: NoSampleHad,
    need_reads: &HashSet<&str>,
    all: &IndexMap<String, ProcessCounts>,
) -> bool {
    let id = step.step.as_str();
    let none = |of: &[String], had: fn(&ProcessCounts) -> bool| {
        !of.iter().any(|p| all.get(p).is_some_and(had))
    };
    let result = if step.producers.is_empty() {
        &step.processes
    } else {
        &step.producers
    };
    let reads = no.reads && need_reads.contains(id) && none(result, ProcessCounts::ran);
    let first = no.fastq && id == NEEDS_FASTQ || no.gvcf && NEED_GVCF.contains(&id);
    ended_well(all) && (reads || first && none(&step.processes, ProcessCounts::any))
}

/// The step from main.nf's end-of-run table, `rows` being its processes
/// that have a row. A process with no task had not started, so the step is
/// not finished, except HAPLOCHECK when step 20 gave it nothing to check, the
/// two that need two samples or more, the three whose results steps 07, 41
/// and 42 wait for and do without when there is no BAM, and those of steps 02
/// and 03 that serve another kind of input ([`starts_past`]). run-all.sh and
/// pipeline_results_whole (IDLE_PROCESSES, scripts/lib/common.sh) read the
/// table by the same rules: change all. A producer with no row was never
/// started, so the step is not finished either.
///
/// Except `CODON_PHASE`, which 1.0.1 did not have: a table without its row is
/// taken as a complete one of an older release. But a table can also be cut at
/// the end of a line. `VERIFY_REALIGN` tells the two apart: 1.0.1 did not have
/// it either, and main.nf now calls it in every run and before step 31. So a
/// cut table of this release that has the other rows of step 31 has its row
/// too. The live site, `og run eta` and the recheck read the table here as
/// well. In bash, pipeline_results_whole has no such exception on purpose: it
/// says whether the files of a run that was cut off are safe to use.
fn state_from_process_status(
    step: &Step,
    rows: &[(&str, &ProcessCounts)],
    all: &IndexMap<String, ProcessCounts>,
) -> StepState {
    if rows.iter().any(|(_, r)| r.went_wrong()) {
        return StepState::Failed;
    }
    if rows.iter().any(|(_, r)| r.unfinished != 0) {
        return StepState::NotFinished;
    }
    for (p, r) in rows {
        let excused = IDLE.contains(p)
            || RECOVERY.contains(p)
            || *p == "HAPLOCHECK" && no_haplocheck_task_expected(all)
            || starts_past(p, all);
        if !(r.any() || excused) {
            return StepState::NotFinished;
        }
    }
    let older = !all.contains_key("VERIFY_REALIGN");
    let made = |p: &String| older && p == "CODON_PHASE" || rows.iter().any(|(q, _)| q == p);
    if step.producers.iter().all(made) && rows.iter().any(|(_, r)| r.ran()) {
        StepState::Done
    } else {
        StepState::NotFinished
    }
}

/// What run-all.sh's last row of a step says.
enum Row {
    Planned,
    Is(StepState, Option<String>),
    Unknown,
}

fn from_row(row: Option<&str>) -> Row {
    match row {
        None => Row::Unknown,
        Some("planned") => Row::Planned,
        Some("ok") => Row::Is(StepState::Done, None),
        Some(r) if r.starts_with("failed") => Row::Is(StepState::Failed, None),
        Some("not finished") => Row::Is(StepState::NotFinished, None),
        Some("skipped") => Row::Is(StepState::Skipped, None),
        Some(r) => match r
            .strip_prefix("skipped (")
            .and_then(|x| x.strip_suffix(')'))
            .filter(|x| !x.contains('\n'))
        {
            Some(reason) => Row::Is(StepState::Skipped, Some(reason.to_owned())),
            None => Row::Unknown,
        },
    }
}

/// The run state at `now`, from what the run files hold.
pub fn build<'a>(
    sample: &str,
    steps: &'a [Step],
    inp: &Inputs<'_>,
    now: f64,
    tz: &TimeZone,
) -> State<'a> {
    build_run(sample, steps, inp, false, now, tz)
}

/// [`build`], with what the run lock says: `cut_off` when it shows that a run
/// without an end record does not go on.
fn build_run<'a>(
    sample: &str,
    steps: &'a [Step],
    inp: &Inputs<'_>,
    cut_off: bool,
    now: f64,
    tz: &TimeZone,
) -> State<'a> {
    let empty = RunStatus::default();
    let status = inp.status.unwrap_or(&empty);
    let started = status.started();
    let by_events = inp.events.iter().any(|ev| {
        matches!(ev, Value::Object(o) if matches!(o.get("event"), Some(Value::Str(e)) if e == "completed" || e == "error"))
    });
    let finished = status.meta.contains_key("finished_utc")
        || (inp.process_status.is_some() && inp.status.is_none())
        || by_events;
    let tasks = tasks::latest_tasks(inp.trace_tasks.clone(), inp.event_tasks.clone());
    let mut run = if finished {
        RunState::Finished
    } else if inp.status.is_some() || !tasks.is_empty() {
        RunState::Running
    } else {
        RunState::NotStarted
    };
    let last_heard = inp.heard.map(|h| {
        let msgs = inp.events.iter().map(|ev| match ev {
            Value::Object(o) => match o.get("utcTime") {
                Some(Value::Str(t)) => parse_iso8601(t, tz).unwrap_or(0.0),
                _ => 0.0,
            },
            _ => 0.0,
        });
        let task_times = tasks.iter().flat_map(|t| [t.start, t.end]).flatten();
        py_max(
            [h, started.filter(|x| *x != 0.0).unwrap_or(0.0)]
                .into_iter()
                .chain(msgs)
                .chain(task_times),
        )
        .unwrap_or(h)
    });
    if let Some(h) = last_heard
        && run == RunState::Running
        && now - h > stale_after(steps)
    {
        run = RunState::Stopped;
    }
    if cut_off && run == RunState::Running {
        run = RunState::Stopped;
    }
    let need_reads = need_reads(steps);
    let mut out = Vec::with_capacity(steps.len());
    for s in steps {
        let mine: Vec<&Task> = tasks
            .iter()
            .filter(|t| s.processes.contains(&t.process))
            .collect();
        let (mut state, reason) = match from_row(status.steps.get(&s.step).map(String::as_str)) {
            Row::Is(st, r) => (Some(st), r),
            Row::Planned | Row::Unknown => (None, None),
        };
        if state.is_none() {
            let planned = matches!(
                from_row(status.steps.get(&s.step).map(String::as_str)),
                Row::Planned
            );
            let ps: Vec<(&str, &ProcessCounts)> = inp.process_status.map_or_else(Vec::new, |all| {
                s.processes
                    .iter()
                    .filter_map(|p| all.get(p).map(|c| (p.as_str(), c)))
                    .collect()
            });
            let live = match inp.process_status {
                Some(all) if !ps.is_empty() => {
                    // run-all.sh gave the step no row, and the pipeline ended
                    // well without a task of it: this run does not have it.
                    let no_row = inp.status.is_some() && !status.steps.contains_key(&s.step);
                    let left = no_row && left_out(&ps, all)
                        || had_nothing_to_read(s, inp.no_sample_had, &need_reads, all);
                    (!left).then(|| state_from_process_status(s, &ps, all))
                }
                _ => state_from_tasks(s, &mine, inp.event_tasks.is_empty(), run),
            };
            state = Some(match live {
                Some(l) => l,
                None if planned && finished => StepState::NotFinished,
                None if planned => StepState::Waiting,
                None => StepState::NotPlanned,
            });
        }
        let state = state.unwrap_or(StepState::NotPlanned);
        let (mut earlier, mut note) = (None, None);
        if matches!(state, StepState::Waiting | StepState::Running)
            && let Some(start) = started
        {
            for k in &s.sections {
                if let Some((src, t)) = inp.sources.get(k)
                    && *t < start
                {
                    let date = iso(*t);
                    note = Some(format!(
                        "an earlier result ({}) is being redone",
                        date.as_deref().unwrap_or("None")
                    ));
                    earlier = Some(Earlier {
                        section: k.clone(),
                        source: src.clone(),
                        file_date: date,
                    });
                    break;
                }
            }
        }
        let starts = py_min(mine.iter().filter_map(|t| t.start));
        let ends = py_max(mine.iter().filter_map(|t| t.end));
        let processes = s
            .processes
            .iter()
            .filter(|p| mine.iter().any(|t| &t.process == *p))
            .map(|p| {
                (
                    p.as_str(),
                    counts_of(mine.iter().copied().filter(|t| &t.process == p)),
                )
            })
            .collect();
        out.push(StepOut {
            step: s,
            state,
            reason,
            note,
            earlier,
            started_utc: starts.and_then(iso),
            ended_utc: ends
                .filter(|_| matches!(state, StepState::Done | StepState::Failed))
                .and_then(iso),
            processes,
        });
    }
    let finished_utc = status.meta.get("finished_utc").map(|v| {
        parse_utc(v, &[RUN_ALL_UTC])
            .and_then(iso)
            .unwrap_or_else(|| v.clone())
    });
    State {
        sample: sample.to_owned(),
        generated: now,
        run,
        started,
        finished_utc,
        declared_sex: status.meta.get("declared_sex").cloned(),
        status_file: inp.status.is_some(),
        last_heard,
        steps: out,
    }
}

impl State<'_> {
    /// A short text table: the run on the first line, then one line per
    /// step with its state. Steps that are `not planned` are left out.
    pub fn table(&self) -> String {
        let mut t = format!("Run: {}", self.run.as_str());
        if let Some(st) = self.started.and_then(iso) {
            t.push_str(&format!(", started {st}"));
        }
        if let Some(f) = &self.finished_utc {
            t.push_str(&format!(", finished {f}"));
        }
        t.push('\n');
        let shown: Vec<&StepOut<'_>> = self
            .steps
            .iter()
            .filter(|o| o.state != StepState::NotPlanned)
            .collect();
        let w = shown
            .iter()
            .map(|o| o.step.label.chars().count())
            .max()
            .unwrap_or(0);
        for o in shown {
            let mut line = format!(
                "{:<4} {:<w$}  {}",
                o.step.step,
                o.step.label,
                o.state.as_str()
            );
            if let Some(r) = &o.reason {
                line.push_str(&format!(" ({r})"));
            }
            if let Some(n) = &o.note {
                line.push_str(&format!("; {n}"));
            }
            t.push_str(line.trim_end());
            t.push('\n');
        }
        t
    }

    /// The JSON of `run_state.json`, key for key.
    pub fn to_json(&self) -> Value {
        let mut run = Obj::new();
        run.insert("state".into(), s(self.run.as_str()));
        run.insert("started_utc".into(), opt_s(self.started.and_then(iso)));
        run.insert("finished_utc".into(), opt_s(self.finished_utc.clone()));
        run.insert("declared_sex".into(), opt_s(self.declared_sex.clone()));
        run.insert("status_file".into(), Value::Bool(self.status_file));
        if let Some(h) = self.last_heard {
            run.insert("last_heard_utc".into(), opt_s(iso(h)));
        }
        let steps = self
            .steps
            .iter()
            .map(|o| {
                let mut m = Obj::new();
                m.insert("step".into(), s(o.step.step.as_str()));
                m.insert("label".into(), s(o.step.label.as_str()));
                m.insert(
                    "tool".into(),
                    opt_s(Some(o.step.tool.as_str()).filter(|t| !t.is_empty())),
                );
                m.insert("state".into(), s(o.state.as_str()));
                m.insert("reason".into(), opt_s(o.reason.clone()));
                m.insert("note".into(), opt_s(o.note.clone()));
                m.insert(
                    "earlier_result".into(),
                    o.earlier.as_ref().map_or(Value::Null, |e| {
                        let mut x = Obj::new();
                        x.insert("section".into(), s(e.section.as_str()));
                        x.insert("source".into(), s(e.source.as_str()));
                        x.insert("file_date".into(), opt_s(e.file_date.clone()));
                        Value::Object(x)
                    }),
                );
                m.insert("started_utc".into(), opt_s(o.started_utc.clone()));
                m.insert("ended_utc".into(), opt_s(o.ended_utc.clone()));
                let procs = o
                    .processes
                    .iter()
                    .map(|(p, c)| {
                        let mut x = Obj::new();
                        for (k, v) in [
                            ("waiting", c.waiting),
                            ("running", c.running),
                            ("done", c.done),
                            ("cached", c.cached),
                            ("failed", c.failed),
                        ] {
                            x.insert(k.into(), Value::Int(v));
                        }
                        ((*p).to_owned(), Value::Object(x))
                    })
                    .collect();
                m.insert("processes".into(), Value::Object(procs));
                m.insert("sections".into(), list(&o.step.sections));
                m.insert("upstream".into(), list(&o.step.upstream));
                m.insert("hours".into(), opt_f(o.step.hours));
                m.insert(
                    "hours_from".into(),
                    opt_s(Some(o.step.hours_from.as_str()).filter(|t| !t.is_empty())),
                );
                Value::Object(m)
            })
            .collect();
        let mut top = Obj::new();
        top.insert("schema_version".into(), Value::Int(SCHEMA_VERSION));
        top.insert("sample".into(), s(self.sample.as_str()));
        top.insert("generated_utc".into(), opt_s(iso(self.generated)));
        top.insert("run".into(), Value::Object(run));
        top.insert("steps".into(), Value::Array(steps));
        Value::Object(top)
    }
}

/// The trace files of a run: those under `SAMPLE_DIR/../pipeline_info`
/// written since it started, oldest first, or only the newest when the
/// start is not known.
pub fn trace_files(sample_dir: &Path, started: Option<f64>) -> Vec<PathBuf> {
    let parent = crate::util::abspath(sample_dir);
    let parent = parent.parent().unwrap_or(Path::new("/"));
    let pattern = parent.join("pipeline_info").join("trace_*.txt");
    let mut found: Vec<(f64, PathBuf)> = pycompat::mtime::glob(pattern.as_os_str(), false)
        .into_iter()
        .filter_map(|p| pycompat::mtime::mtime(&p).ok().map(|t| (t, p)))
        .collect();
    found.sort_by(|a, b| {
        a.0.partial_cmp(&b.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| pycompat::mtime::py_cmp(&a.1, &b.1))
    });
    match started {
        None => found.pop().map(|(_, p)| p).into_iter().collect(),
        Some(st) => found
            .into_iter()
            .map(|(_, p)| p)
            .filter(|p| pycompat::mtime::mtime(p).unwrap_or(0.0) >= st)
            .collect(),
    }
}

/// The newest time any of the run's own files changed: `logs/run_status.tsv`,
/// `nextflow/process_status.tsv` and `extra` (its events file). Not the
/// trace files: every sample's run writes them, so another run would keep
/// this one alive.
pub fn last_heard(sample_dir: &Path, extra: &[&Path]) -> Option<f64> {
    let own = [
        sample_dir.join("logs").join("run_status.tsv"),
        sample_dir.join("nextflow").join("process_status.tsv"),
    ];
    py_max(
        own.iter()
            .map(PathBuf::as_path)
            .chain(extra.iter().copied())
            .filter_map(|p| pycompat::mtime::mtime(p).ok()),
    )
}

/// Compare the table `all`, read from `pt_path`, with the alignment route that the
/// same run recorded beside it. A route that is missing, or that the tasks do not
/// bear out, leaves the check of the alignment unfinished. The table of a pipeline
/// without routes has no `VERIFY_REALIGN` and stays as it is.
pub fn check_alignment_route(pt_path: &Path, all: &mut IndexMap<String, ProcessCounts>) {
    if !all.contains_key("VERIFY_REALIGN")
        || !["ALIGNMENT_PRECHECK", "ALIGN_MINIMAP2", "VERIFY_REALIGN"]
            .iter()
            .any(|&p| all.get(p).is_some_and(ProcessCounts::ran))
    {
        return;
    }
    let read = |name| std::fs::read_to_string(pt_path.with_file_name(name)).ok();
    let valid = read("alignment-route.tsv")
        .zip(read("process_input.tsv"))
        .is_some_and(|(rows, source)| files::alignment_complete(&rows, &source, all));
    if !valid {
        all.entry("ALIGNMENT_PRECHECK".to_owned())
            .or_default()
            .unfinished += 1;
    }
}

/// What [`RunFiles::read`] reads beyond the sample folder.
pub struct Sources<'a> {
    /// Trace files; empty means the run's own under `../pipeline_info`.
    pub traces: &'a [PathBuf],
    pub events: Option<&'a Path>,
    /// Also call a quiet run with no end record `stopped` (the live site's
    /// view). The guards that refuse to rerun under a run going on leave it
    /// off: they must keep reading `running` for a run alive but quiet.
    pub stale: bool,
}

/// The run files of `sample_dir`, read for [`build`]. A process table older
/// than the run start is an earlier run's and is left out.
pub struct RunFiles {
    pub status: Option<RunStatus>,
    pub process_status: Option<IndexMap<String, ProcessCounts>>,
    pub no_sample_had: NoSampleHad,
    pub events: Vec<Value>,
    pub traces: Vec<PathBuf>,
    pub sources: IndexMap<String, (String, f64)>,
    pub heard: Option<f64>,
    /// What the run lock says of a run without an end record.
    pub owner: Owner,
}

impl RunFiles {
    pub fn read(sample_dir: &Path, src: &Sources<'_>) -> io::Result<RunFiles> {
        // A run can start or end while its status is read, so the lock is
        // read on both sides. Two answers are a run that did just that.
        let before = lock::run_owner(sample_dir);
        let status = files::read_run_status(&sample_dir.join("logs").join("run_status.tsv"))?;
        let mut owner = lock::run_owner(sample_dir);
        if owner != before {
            owner = Owner::Running;
        }
        let started = status.as_ref().and_then(RunStatus::started);
        let pt_path = sample_dir.join("nextflow").join("process_status.tsv");
        let mut process_status = files::read_process_status(&pt_path)?;
        if process_status.is_some()
            && let Some(st) = started
            && pycompat::mtime::mtime(&pt_path)? < st
        {
            process_status = None;
        }
        if let Some(all) = process_status.as_mut() {
            check_alignment_route(&pt_path, all);
        }
        Ok(RunFiles {
            status,
            process_status,
            no_sample_had: files::read_no_sample_had(&pt_path),
            events: files::read_events(src.events)?,
            traces: if src.traces.is_empty() {
                trace_files(sample_dir, started)
            } else {
                src.traces.to_vec()
            },
            sources: files::summary_sources(sample_dir),
            heard: if src.stale {
                last_heard(sample_dir, &src.events.into_iter().collect::<Vec<_>>())
            } else {
                None
            },
            owner,
        })
    }

    /// The state of these files at `now`.
    pub fn state<'s>(&self, sample: &str, steps: &'s [Step], now: f64, tz: &TimeZone) -> State<'s> {
        let inp = Inputs {
            status: self.status.as_ref(),
            process_status: self.process_status.as_ref(),
            no_sample_had: self.no_sample_had,
            trace_tasks: tasks::trace_tasks(&self.traces, sample, tz),
            event_tasks: tasks::event_tasks(&self.events, sample),
            events: &self.events,
            sources: self.sources.clone(),
            heard: self.heard,
        };
        let cut_off = self.owner == Owner::CutOff;
        build_run(sample, steps, &inp, cut_off, now, tz)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn step(id: &str, procs: &[&str], hours: Option<f64>) -> Step {
        Step {
            step: id.into(),
            label: format!("step {id}"),
            tool: String::new(),
            processes: procs.iter().map(|p| (*p).to_owned()).collect(),
            sections: vec![format!("sec{id}")],
            upstream: vec![],
            hours,
            hours_from: String::new(),
            hours_low: String::new(),
            reads: vec![],
            producers: vec![],
        }
    }

    fn task(id: &str, proc: &str, status: &str, start: Option<f64>) -> Task {
        Task {
            id: id.into(),
            name: format!("W:{proc} (S1)"),
            process: proc.into(),
            status: status.into(),
            start,
            end: start.map(|s| s + 10.0),
            attempt: None,
            hash: None,
        }
    }

    fn states(st: &State<'_>) -> Vec<&'static str> {
        st.steps.iter().map(|s| s.state.as_str()).collect()
    }

    #[test]
    fn rows_then_tables_then_tasks() {
        let steps = [
            step("01", &["A"], Some(1.0)),
            step("02", &["B"], None),
            step("03", &["C"], None),
            step("04", &["D"], None),
            step("05", &["E"], None),
        ];
        let mut status = RunStatus::default();
        status.meta.insert("started_epoch".into(), "100".into());
        for (k, v) in [
            ("01", "ok"),
            ("02", "planned"),
            ("03", "skipped (no BAM)"),
            ("04", "planned"),
        ] {
            status.steps.insert(k.into(), v.into());
        }
        let inp = Inputs {
            status: Some(&status),
            event_tasks: vec![
                task("1", "B", "RUNNING", Some(150.0)),
                task("2", "E", "COMPLETED", Some(160.0)),
            ],
            sources: [("sec02".to_owned(), ("02/x.tsv".to_owned(), 50.0))]
                .into_iter()
                .collect(),
            ..Inputs::default()
        };
        let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
        assert_eq!(st.run, RunState::Running);
        assert_eq!(
            states(&st),
            ["done", "running", "skipped", "waiting", "done"]
        );
        assert_eq!(st.steps[2].reason.as_deref(), Some("no BAM"));
        assert_eq!(st.steps[1].earlier.as_ref().unwrap().source, "02/x.tsv");
        assert_eq!(
            st.steps[1].note.as_deref(),
            Some("an earlier result (1970-01-01T00:00:50Z) is being redone")
        );
        assert_eq!(
            st.steps[4].ended_utc.as_deref(),
            Some("1970-01-01T00:02:50Z")
        );
        assert_eq!(st.steps[1].ended_utc, None);
    }

    /// Step 32 of a genotyping array VCF with a BAM: CYP2D6_DEPTH reads the
    /// BAM and ends well, and PYPGX, which reads the VCF, gets no task.
    #[test]
    fn a_step_is_not_done_by_its_helpers_alone() {
        let mut pypgx = step("32", &["PYPGX", "CYP2D6_DEPTH"], None);
        pypgx.producers = vec!["PYPGX".into()];
        let steps = [pypgx];
        let mut status = RunStatus::default();
        status.meta.insert("started_epoch".into(), "100".into());
        let helper = task("1", "CYP2D6_DEPTH", "COMPLETED", Some(150.0));
        let state_of = |status: &RunStatus, inp: Inputs<'_>| {
            let inp = Inputs {
                status: Some(status),
                ..inp
            };
            let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
            st.steps[0].state.as_str()
        };
        let events = |ts: Vec<Task>| Inputs {
            event_tasks: ts,
            ..Inputs::default()
        };
        assert_eq!(state_of(&status, events(vec![helper.clone()])), "running");
        let made = task("2", "PYPGX", "CACHED", None);
        assert_eq!(
            state_of(&status, events(vec![helper.clone(), made])),
            "done"
        );
        status
            .meta
            .insert("finished_utc".into(), "2026-01-03 05:12:00 UTC".into());
        assert_eq!(state_of(&status, events(vec![helper])), "not finished");
        // main.nf's table at the end of the run: a row of zeros for PYPGX,
        // or no row when nothing called it, is no result.
        let counts = |succeeded, cached| ProcessCounts {
            succeeded,
            cached,
            ..ProcessCounts::default()
        };
        for (row, want) in [
            (None, "not finished"),
            (Some(counts(0, 0)), "not finished"),
            (Some(counts(1, 0)), "done"),
            (Some(counts(0, 1)), "done"),
        ] {
            let mut table = IndexMap::from([("CYP2D6_DEPTH".to_owned(), counts(1, 0))]);
            table.extend(row.map(|r| ("PYPGX".to_owned(), r)));
            let inp = Inputs {
                process_status: Some(&table),
                ..Inputs::default()
            };
            assert_eq!(state_of(&status, inp), want, "{table:?}");
        }
    }

    /// Step 20 after MITO_VARIANTS alone: the live page can show its table while
    /// the run goes, and a run that has ended left the step without its last part.
    #[test]
    fn a_run_that_ended_without_the_last_part_of_a_step_did_not_finish_it() {
        let mut mito = step("20", &["MITO_VARIANTS", "MITO_VARIANTS_ANNOTATE"], None);
        mito.producers = mito.processes.clone();
        let steps = [mito];
        let first = task("1", "MITO_VARIANTS", "COMPLETED", Some(150.0));
        let last = task("2", "MITO_VARIANTS_ANNOTATE", "COMPLETED", Some(160.0));
        for (finished, from_trace, tasks, want) in [
            (false, false, vec![first.clone()], "done"),
            (false, true, vec![first.clone()], "running"),
            (true, false, vec![first.clone()], "not finished"),
            (true, true, vec![first.clone()], "not finished"),
            (true, false, vec![first.clone(), last.clone()], "done"),
            (true, true, vec![first, last], "done"),
        ] {
            let mut status = RunStatus::default();
            status.meta.insert("started_epoch".into(), "100".into());
            if finished {
                let at = "2026-01-03 05:12:00 UTC".to_owned();
                status.meta.insert("finished_utc".into(), at);
            }
            let mut inp = Inputs {
                status: Some(&status),
                ..Inputs::default()
            };
            if from_trace {
                inp.trace_tasks = tasks;
            } else {
                inp.event_tasks = tasks;
            }
            let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
            assert_eq!(
                st.steps[0].state.as_str(),
                want,
                "finished {finished}, from a trace {from_trace}"
            );
        }
    }

    /// The first table of step 20 counts only while its run goes: one that was
    /// cut off, or that nothing was heard from, never writes the last part.
    #[test]
    fn a_run_that_stopped_without_the_last_part_of_a_step_did_not_do_it() {
        let mut mito = step("20", &["MITO_VARIANTS", "MITO_VARIANTS_ANNOTATE"], None);
        mito.producers = mito.processes.clone();
        let steps = [mito];
        let mut status = RunStatus::default();
        status.meta.insert("started_epoch".into(), "100".into());
        let first = task("1", "MITO_VARIANTS", "COMPLETED", Some(150.0));
        let last = task("2", "MITO_VARIANTS_ANNOTATE", "COMPLETED", Some(160.0));
        for (cut_off, heard, tasks, run, want) in [
            (false, None, vec![first.clone()], "running", "done"),
            (true, None, vec![first.clone()], "stopped", "running"),
            (
                false,
                Some(160.0),
                vec![first.clone()],
                "stopped",
                "running",
            ),
            (true, None, vec![first, last], "stopped", "done"),
        ] {
            let inp = Inputs {
                status: Some(&status),
                event_tasks: tasks,
                heard,
                ..Inputs::default()
            };
            let st = build_run("S1", &steps, &inp, cut_off, 1e6, &TimeZone::UTC);
            let got = (st.run.as_str(), st.steps[0].state.as_str());
            assert_eq!(got, (run, want), "cut off {cut_off}, heard {heard:?}");
        }
    }

    /// A VCF run while step 13 goes: the trace has VEP_NORM's row, as
    /// that task has ended, and none for VEP, which runs. Nextflow writes a
    /// trace row only when a task ends.
    #[test]
    fn a_step_is_not_done_while_its_next_process_has_no_row() {
        let dir = std::env::temp_dir().join(format!("og-runlog-follows-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let trace = dir.join("trace_1.txt");
        let head = "task_id\thash\tname\tstatus\texit\tsubmit\tduration\n";
        std::fs::write(
            &trace,
            format!(
                "{head}1\taa/01\tW:VCF_PRECHECK (S1)\tCOMPLETED\t0\t2026-01-02 10:00:00.000\t1m\n\
                 2\taa/02\tW:VEP_NORM (S1)\tCOMPLETED\t0\t2026-01-02 10:01:00.000\t2m\n"
            ),
        )
        .unwrap();
        let steps = [
            step(
                "03",
                &["DEEPVARIANT", "VCF_PRECHECK", "GVCF_PRECHECK"],
                None,
            ),
            step("13", &["VEP_NORM", "VEP"], None),
        ];
        let mut status = RunStatus::default();
        status.meta.insert("started_epoch".into(), "100".into());
        status.steps.insert("13".into(), "planned".into());
        let mut inp = Inputs {
            status: Some(&status),
            trace_tasks: tasks::trace_tasks(&[&trace], "S1", &TimeZone::UTC),
            ..Inputs::default()
        };
        let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
        // Step 03 of a VCF input has VCF_PRECHECK alone: done.
        assert_eq!(states(&st), ["done", "running"]);
        assert_eq!(st.steps[1].ended_utc, None);
        // VEP's row arrives: now the step is done.
        let mut vep = task("3", "VEP", "COMPLETED", Some(1_767_348_300.0));
        vep.name = "W:VEP (S1)".into();
        inp.trace_tasks.push(vep);
        let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
        assert_eq!(states(&st), ["done", "done"]);
        // A run that ended without VEP's task did not finish step 13.
        inp.trace_tasks.pop();
        let mut ended = status.clone();
        ended
            .meta
            .insert("finished_utc".into(), "2026-01-03 05:12:00 UTC".into());
        inp.status = Some(&ended);
        let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
        assert_eq!(states(&st), ["done", "not finished"]);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Step 31 reads the codons from the annotated VCF, beside the tiers, so
    /// CODON_PHASE can end before, between or after the other three.
    #[test]
    fn slivar_is_not_done_before_its_codons_are_read() {
        let procs = [
            "SLIVAR_PRIORITIZE",
            "SLIVAR",
            "COMPHET_PHASE",
            "CODON_PHASE",
        ];
        let steps = [step("31", &procs, None)];
        let mut status = RunStatus::default();
        status.steps.insert("31".into(), "planned".into());
        let mut ended = status.clone();
        ended
            .meta
            .insert("finished_utc".into(), "2026-01-03 05:12:00 UTC".into());
        let state = |order: &[usize], status| {
            let done = |&i: &usize| task(&i.to_string(), procs[i], "COMPLETED", Some(150.0));
            let inp = Inputs {
                status: Some(status),
                trace_tasks: order.iter().map(done).collect(),
                ..Inputs::default()
            };
            states(&build("S1", &steps, &inp, 1000.0, &TimeZone::UTC))[0]
        };
        for order in [[0, 1, 2, 3], [3, 0, 1, 2], [0, 3, 1, 2], [0, 1, 3, 2]] {
            for n in 1..4 {
                assert_eq!(state(&order[..n], &status), "running", "{:?}", &order[..n]);
                assert_eq!(state(&order[..n], &ended), "not finished");
            }
            assert_eq!(state(&order, &status), "done", "{order:?}");
            assert_eq!(state(&order, &ended), "done", "{order:?}");
        }
    }

    /// The states of step 31 in a direct run (no run_status.tsv), one for each
    /// table of `rows`.
    fn slivar_of_direct_runs(name: &str, tables: &[Vec<(&str, &str)>]) -> Vec<StepState> {
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        let d = std::env::temp_dir().join(format!("og-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("nextflow")).unwrap();
        let src = Sources {
            traces: &[],
            events: None,
            stale: false,
        };
        let mut got = Vec::new();
        for rows in tables {
            let mut table = "process\tsucceeded\tcached\tfailed\tignored\tunfinished\n".to_owned();
            for (p, counts) in rows {
                table += &format!("{p}\t{}\n", counts.replace(' ', "\t"));
            }
            std::fs::write(d.join("nextflow/process_status.tsv"), table).unwrap();
            let run = RunFiles::read(&d, &src).unwrap();
            let st = run.state("S1", &steps, 0.0, &TimeZone::UTC);
            got.push(st.steps.iter().find(|o| o.step.step == "31").unwrap().state);
        }
        std::fs::remove_dir_all(&d).unwrap();
        got
    }

    const RAN: &str = "1 0 0 0 0";
    const NO_TASK: &str = "0 0 0 0 0";

    /// A complete table of 1.0.1 has no row of CODON_PHASE and none of the recovery
    /// processes, and step 31 stays done. With the row of VERIFY_REALIGN the table is
    /// of a release that has CODON_PHASE, so its row is missing.
    #[test]
    fn slivar_stays_done_without_a_codon_row_only_in_an_older_table() {
        let older = [
            ("SLIVAR_PRIORITIZE", RAN),
            ("SLIVAR", RAN),
            ("COMPHET_PHASE", RAN),
        ];
        let with = |row| older.iter().copied().chain([row]).collect::<Vec<_>>();
        let without = |p| older.iter().copied().filter(|r| r.0 != p).collect();
        let cases = [
            (older.to_vec(), StepState::Done),
            (with(("VERIFY_REALIGN", NO_TASK)), StepState::NotFinished),
            (with(("VERIFY_REALIGN", RAN)), StepState::NotFinished),
            (with(("CODON_PHASE", RAN)), StepState::Done),
            (with(("CODON_PHASE", "0 1 0 0 0")), StepState::Done),
            (with(("CODON_PHASE", NO_TASK)), StepState::NotFinished),
            (with(("CODON_PHASE", "0 0 0 0 1")), StepState::NotFinished),
            (with(("CODON_PHASE", "0 0 1 0 0")), StepState::Failed),
            (without("COMPHET_PHASE"), StepState::NotFinished),
            (without("SLIVAR_PRIORITIZE"), StepState::NotFinished),
        ];
        let tables: Vec<_> = cases.iter().map(|(rows, _)| rows.clone()).collect();
        let got = slivar_of_direct_runs("codon-row", &tables);
        for ((rows, want), got) in cases.iter().zip(got) {
            assert_eq!(got, *want, "{rows:?}");
        }
    }

    /// A table of this release that was cut after any of its lines, as by a copy that
    /// stopped. main.nf writes the rows in the order in which it calls the processes:
    /// the recovery first, the codons after the other three.
    #[test]
    fn a_cut_table_never_hides_codons_that_were_not_read() {
        let order = [
            "ALIGNMENT_PRECHECK",
            "CRAM_TO_BAM",
            "PRIVATE_BAI",
            "PROBE_CRAM_REF",
            "FETCH_CRAM_REF",
            "RECOVER_READS",
            "REALIGN_INDEX",
            "BWA_REALIGN_INDEX",
            "REALIGN_FASTP",
            "BWA_REALIGN_SAM",
            "REALIGN_RG",
            "FINALIZE_REALIGN",
            "VERIFY_REALIGN",
            "PUBLISH_REALIGN",
            "FASTP",
            "MINIMAP2_INDEX",
            "ALIGN_MINIMAP2",
            "INDEXCOV",
            "DEEPVARIANT",
            "GVCF_PRECHECK",
            "VCF_PRECHECK",
            "VEP_NORM",
            "VEP_CLINVAR_NORM",
            "VEP",
            "VCFANNO",
            "VCFANNO_INDEX",
            "SLIVAR_PRIORITIZE",
            "SLIVAR",
            "COMPHET_PHASE",
            "CODON_PHASE",
            "CLINICAL_FILTER",
        ];
        for codons in ["0 0 1 0 0", NO_TASK] {
            let rows: Vec<(&str, &str)> = order
                .iter()
                .map(|p| (*p, if *p == "CODON_PHASE" { codons } else { RAN }))
                .collect();
            let tables: Vec<_> = (0..=rows.len()).map(|n| rows[..n].to_vec()).collect();
            let got = slivar_of_direct_runs("codon-cut", &tables);
            for (n, state) in got.iter().enumerate() {
                assert_ne!(
                    *state,
                    StepState::Done,
                    "{codons}, cut after {:?}",
                    rows[..n].last()
                );
            }
        }
    }

    /// Each pair of [`FOLLOWS`] names two processes of one step in
    /// assets/steps.tsv. The last process that always follows a producer is one
    /// too: without it a step whose last part never ran would be done.
    #[test]
    fn each_follows_pair_is_inside_one_step() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/steps.tsv");
        let steps = crate::steps::read_steps(&path).unwrap();
        for (first, next) in FOLLOWS {
            assert!(
                steps.iter().any(|s| s.processes.iter().any(|p| p == first)
                    && s.processes.iter().any(|p| p == next)),
                "{first} and {next} are not processes of one step"
            );
        }
        for s in &steps {
            for p in &s.producers {
                let mut last = p.as_str();
                while let Some((_, next)) = FOLLOWS.iter().find(|(first, _)| *first == last) {
                    last = next;
                }
                assert!(
                    s.producers.iter().any(|x| x == last),
                    "step {}: {p} is a producer, and {last}, which follows it, is not",
                    s.step
                );
            }
        }
    }

    #[test]
    fn the_table_shows_each_step_that_is_planned_or_ran() {
        let steps = [step("01", &["A"], None), step("02", &["B"], None)];
        let mut status = RunStatus::default();
        status.steps.insert("01".into(), "skipped (no BAM)".into());
        let inp = Inputs {
            status: Some(&status),
            ..Inputs::default()
        };
        let st = build("S1", &steps, &inp, 0.0, &TimeZone::UTC);
        assert_eq!(st.table(), "Run: running\n01   step 01  skipped (no BAM)\n");
    }

    #[test]
    fn a_finished_run_leaves_planned_steps_not_finished() {
        let steps = [step("01", &["A"], None), step("02", &["HAPLOCHECK"], None)];
        let mut status = RunStatus::default();
        status
            .meta
            .insert("finished_utc".into(), "2026-01-03 05:12:00 UTC".into());
        status.steps.insert("01".into(), "planned".into());
        let mut ps = IndexMap::new();
        ps.insert("HAPLOCHECK".to_owned(), ProcessCounts::default());
        let inp = Inputs {
            status: Some(&status),
            process_status: Some(&ps),
            ..Inputs::default()
        };
        let st = build("S1", &steps, &inp, 0.0, &TimeZone::UTC);
        assert_eq!(st.run, RunState::Finished);
        // No MITO_VARIANTS row: step 20 did not run, so no HAPLOCHECK task
        // was due and an empty row is not "not finished".
        assert_eq!(states(&st), ["not finished", "not finished"]);
        assert_eq!(st.finished_utc.as_deref(), Some("2026-01-03T05:12:00Z"));
    }

    /// Counts that have no sum in an `i128` still give each state.
    #[test]
    fn the_largest_counts_give_a_state_and_no_overflow() {
        let steps = [step("07", &["PHARMCAT"], None)];
        let status = RunStatus::default();
        let zero = ProcessCounts::default();
        for (succeeded, cached, failed, ignored, want) in [
            (i128::MAX, 1, 0, 0, "done"),
            (1, i128::MAX, 0, 0, "done"),
            (0, 0, i128::MAX, 1, "failed"),
            (i128::MAX, i128::MAX, 1, i128::MAX, "failed"),
        ] {
            let counts = ProcessCounts {
                succeeded,
                cached,
                failed,
                ignored,
                ..zero
            };
            let table = IndexMap::from([
                ("PHARMCAT".to_owned(), counts),
                ("MITO_VARIANTS".to_owned(), counts),
                ("HAPLOCHECK".to_owned(), zero),
            ]);
            let inp = Inputs {
                status: Some(&status),
                process_status: Some(&table),
                ..Inputs::default()
            };
            let st = build("S1", &steps, &inp, 1000.0, &TimeZone::UTC);
            assert_eq!(st.steps[0].state.as_str(), want, "{counts:?}");
            assert_eq!(no_haplocheck_task_expected(&table), want == "failed");
        }
    }

    /// Each step that has a result, with each of its processes left without a
    /// task in turn: `og run state` calls the step done exactly when the check
    /// after a killed run-all.sh, `pipeline_results_whole`, calls the run whole.
    #[test]
    fn a_process_without_a_task_counts_the_same_in_bash() {
        use std::fmt::Write as _;
        let repo = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let steps = crate::steps::read_steps(&repo.join("assets/steps.tsv")).unwrap();
        let ran = ProcessCounts {
            succeeded: 1,
            ..ProcessCounts::default()
        };
        let tmp = std::env::temp_dir().join(format!("og-state-idle-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        let (mut dirs, mut want) = (Vec::new(), Vec::new());
        for s in &steps {
            for idle in s.processes.iter().map(Some).chain([None]) {
                // Without a producer that ran, the step was skipped.
                if !s.producers.iter().any(|p| Some(p) != idle) {
                    continue;
                }
                // HAPLOCHECK of step 12 waits for the calls of step 20.
                for calls in [false, true] {
                    let mut all: IndexMap<String, ProcessCounts> = IndexMap::new();
                    if calls {
                        for p in ["MITO_VARIANTS", "MITO_VARIANTS_ANNOTATE"] {
                            all.insert(p.to_owned(), ran);
                        }
                    }
                    for p in &s.processes {
                        let counts = if Some(p) == idle {
                            ProcessCounts::default()
                        } else {
                            ran
                        };
                        all.insert(p.clone(), counts);
                    }
                    let mine: Vec<(&str, &ProcessCounts)> =
                        s.processes.iter().map(|p| (p.as_str(), &all[p])).collect();
                    let done = state_from_process_status(s, &mine, &all) == StepState::Done;
                    let mut table =
                        String::from("process\tsucceeded\tcached\tfailed\tignored\tunfinished\n");
                    for (p, c) in &all {
                        writeln!(table, "W:{p}\t{}\t0\t0\t0\t0", c.succeeded).unwrap();
                    }
                    let dir = tmp.join(dirs.len().to_string());
                    std::fs::create_dir_all(&dir).unwrap();
                    std::fs::write(dir.join("process_status.tsv"), table).unwrap();
                    dirs.push(dir);
                    want.push(format!("{} {idle:?} {calls} {done}", s.step));
                }
            }
        }
        let bash = std::process::Command::new("bash")
            .args(["-c", ". \"$0\"; for d; do pipeline_results_whole \"$d\" && echo true || echo false; done"])
            .arg(repo.join("scripts/lib/common.sh"))
            .args(&dirs)
            .output()
            .unwrap();
        std::fs::remove_dir_all(&tmp).unwrap();
        let said = String::from_utf8(bash.stdout).unwrap();
        assert_eq!(said.lines().count(), want.len());
        for (whole, step) in said.lines().zip(&want) {
            assert!(
                step.ends_with(&format!(" {whole}")),
                "{step}, in bash {whole}"
            );
        }
        for sure in [
            "20 Some(\"MITO_DELETIONS\") false false",
            "12 Some(\"HAPLOCHECK\") false true",
            "12 Some(\"HAPLOCHECK\") true false",
            "33 Some(\"SOMALIER_RELATE_COHORT\") false true",
        ] {
            assert!(want.iter().any(|w| w == sure), "{sure}");
        }
    }

    /// One table, one answer from this reader and run-all.sh: a run of one
    /// sample has an empty MULTIQC_COHORT row, and step 26's table comes from
    /// PRS_SUMMARY, so PRS alone gives neither step 25 nor step 26 a result.
    #[test]
    fn the_table_of_a_run_gives_the_states_run_all_writes() {
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        let ran = ProcessCounts {
            succeeded: 1,
            ..ProcessCounts::default()
        };
        let state_of = |rows: &[(&str, bool)], step: &str| {
            let all: IndexMap<String, ProcessCounts> = rows
                .iter()
                .map(|(p, any)| {
                    let counts = if *any { ran } else { ProcessCounts::default() };
                    ((*p).to_owned(), counts)
                })
                .collect();
            let s = steps.iter().find(|s| s.step == step).unwrap();
            let mine: Vec<(&str, &ProcessCounts)> = s
                .processes
                .iter()
                .filter_map(|p| all.get(p).map(|c| (p.as_str(), c)))
                .collect();
            state_from_process_status(s, &mine, &all)
        };
        let one_sample = [("MULTIQC", true), ("MULTIQC_COHORT", false)];
        assert_eq!(state_of(&one_sample, "28"), StepState::Done);
        let no_report = [("MULTIQC", false), ("MULTIQC_COHORT", false)];
        assert_eq!(state_of(&no_report, "28"), StepState::NotFinished);
        // Step 20's table is annotated last. Steps 41 and 42 do without a BAM.
        for (first, last, step) in [
            ("MITO_VARIANTS", "MITO_VARIANTS_ANNOTATE", "20"),
            ("CLINVAR_SCREEN", "CLINVAR_CDNA_CHECK", "06"),
            ("STRANGER", "STRANGER_RFC1", "09b"),
            ("CPSR", "CPSR_CDNA_CHECK", "17"),
        ] {
            let part = [(first, true)];
            assert_eq!(state_of(&part, step), StepState::NotFinished, "{step}");
            let part = [(first, true), (last, false)];
            assert_eq!(state_of(&part, step), StepState::NotFinished, "{step}");
            let whole = [(first, true), (last, true)];
            assert_eq!(state_of(&whole, step), StepState::Done, "{step}");
        }
        for (depth, table, step) in [
            ("BLOODTYPE_DEPTH", "BLOODTYPE", "41"),
            ("TRAITS_PHASE", "TRAITS", "42"),
        ] {
            let no_bam = [(depth, false), (table, true)];
            assert_eq!(state_of(&no_bam, step), StepState::Done, "{step}");
            let no_table = [(depth, true), (table, false)];
            assert_eq!(state_of(&no_table, step), StepState::NotFinished, "{step}");
        }
        for step in ["25", "26"] {
            let table = [("PRS", true)];
            assert_eq!(state_of(&table, step), StepState::NotFinished, "{step}");
            let table = [("PRS", true), ("PRS_SUMMARY", true)];
            assert_eq!(state_of(&table, step), StepState::Done, "{step}");
        }
    }

    /// The whole table of a run that ended well, for each kind of input. The
    /// processes with no task are those of main.nf's own stub runs. Steps that
    /// run-all.sh gave no row: the trimming, the alignment and the calls.
    #[test]
    fn a_whole_run_is_done_from_each_kind_of_input() {
        const READS: [&str; 3] = ["FASTP", "MINIMAP2_INDEX", "ALIGN_MINIMAP2"];
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        // The states of 01b, 02 and 03 when `idle` had no task and `gone` no row.
        let first = |idle: &[&str], gone: &str| {
            let mut all: IndexMap<String, ProcessCounts> = IndexMap::new();
            let mut status = RunStatus::default();
            for s in steps.iter().filter(|s| !["38", "39"].contains(&&*s.step)) {
                for p in s.processes.iter().filter(|p| *p != gone) {
                    let none = p.ends_with("_COHORT")
                        || RECOVERY.contains(&p.as_str())
                        || idle.contains(&p.as_str());
                    let succeeded = i128::from(!none);
                    all.insert(
                        p.clone(),
                        ProcessCounts {
                            succeeded,
                            ..ProcessCounts::default()
                        },
                    );
                }
                if s.step == "11" {
                    status.steps.insert(s.step.clone(), "planned".into());
                }
            }
            let inp = Inputs {
                status: Some(&status),
                process_status: Some(&all),
                ..Inputs::default()
            };
            let st = build("S1", &steps, &inp, 0.0, &TimeZone::UTC);
            let mut early = Vec::new();
            for o in &st.steps {
                match &*o.step.step {
                    "01b" | "02" | "03" => early.push(o.state.as_str()),
                    "38" | "39" => {}
                    _ if o.step.processes.is_empty() => {}
                    _ => assert_eq!(o.state, StepState::Done, "{} {idle:?}", o.step.step),
                }
            }
            early
        };
        let with = |more: &[&'static str]| [&READS[..], more].concat();
        let fastq = ["ALIGNMENT_PRECHECK", "CRAM_TO_BAM", "GVCF_PRECHECK"];
        assert_eq!(first(&fastq, ""), ["done"; 3]);
        assert_eq!(first(&fastq, "MINIMAP2_INDEX"), ["done"; 3]);
        let past = ["not planned", "done", "done"];
        let bam = with(&["CRAM_TO_BAM", "GVCF_PRECHECK"]);
        assert_eq!(first(&bam, ""), past);
        assert_eq!(first(&bam, "MINIMAP2_INDEX"), past);
        assert_eq!(first(&with(&["GVCF_PRECHECK"]), ""), past);
        let calls = with(&["CRAM_TO_BAM", "DEEPVARIANT"]);
        assert_eq!(first(&calls, ""), past);
        let vcf = with(&[
            "ALIGNMENT_PRECHECK",
            "CRAM_TO_BAM",
            "DEEPVARIANT",
            "GVCF_PRECHECK",
        ]);
        assert_eq!(first(&vcf, ""), ["not planned", "not planned", "done"]);
        // Two samples, one from reads and one from a BAM.
        assert_eq!(first(&["CRAM_TO_BAM", "GVCF_PRECHECK"], ""), ["done"; 3]);
        // Cut short, for each kind: the process that makes the step's result had
        // no task, and no VCF was checked.
        let none = "not finished";
        let stop = |idle: &[&'static str], more: &[&'static str], gone: &str| {
            first(&[idle, more, &["VCF_PRECHECK"]].concat(), gone)
        };
        let calls = "DEEPVARIANT";
        assert_eq!(stop(&fastq, &with(&[calls]), ""), [none; 3]);
        let index = ["ALIGN_MINIMAP2", calls];
        assert_eq!(stop(&fastq, &index, ""), ["done", none, none]);
        assert_eq!(stop(&fastq, &index, "MINIMAP2_INDEX"), ["done", none, none]);
        assert_eq!(stop(&fastq, &[calls], ""), ["done", "done", none]);
        assert_eq!(stop(&fastq, &[], ""), ["done", "done", none]);
        let cut = [none, "done", none];
        assert_eq!(stop(&bam, &[calls], ""), cut);
        assert_eq!(stop(&with(&["GVCF_PRECHECK"]), &[calls], ""), cut);
        assert_eq!(stop(&vcf, &[], ""), [none; 3]);
        let gvcf: Vec<&str> = vcf
            .iter()
            .copied()
            .filter(|p| *p != "GVCF_PRECHECK")
            .collect();
        assert_eq!(first(&gvcf, ""), ["not planned", "not planned", "done"]);
        assert_eq!(stop(&gvcf, &[], ""), [none; 3]);
    }

    /// `nextflow run main.nf` from a VCF, without run-all.sh: a step that needs
    /// reads is not planned, also when it made its reference (`T1K_BUILD`). Without
    /// the record of the input, for a run that stopped and for a step that reads
    /// the calls, it is not finished, as before.
    #[test]
    fn a_direct_run_from_a_vcf_did_not_plan_the_steps_that_need_reads() {
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        let state = |from_vcf: bool, ran: &[&str], unfinished: &[&str], id: &str| {
            let count = |on: &[&str], p: &str| i128::from(on.contains(&p));
            let all: IndexMap<String, ProcessCounts> = steps
                .iter()
                .flat_map(|s| &s.processes)
                .map(|p| {
                    let row = ProcessCounts {
                        succeeded: count(ran, p),
                        unfinished: count(unfinished, p),
                        ..ProcessCounts::default()
                    };
                    (p.clone(), row)
                })
                .collect();
            let inp = Inputs {
                process_status: Some(&all),
                no_sample_had: NoSampleHad {
                    reads: from_vcf,
                    ..NoSampleHad::default()
                },
                ..Inputs::default()
            };
            let st = build("S1", &steps, &inp, 0.0, &TimeZone::UTC);
            st.steps.iter().find(|o| o.step.step == id).unwrap().state
        };
        let ran = ["VCF_PRECHECK", "ROH", "T1K_BUILD", "KIR_BUILD"];
        for id in ["01b", "02", "04", "08", "09b", "16", "18", "22", "36"] {
            assert_eq!(state(true, &ran, &[], id), StepState::NotPlanned, "{id}");
            assert_eq!(state(false, &ran, &[], id), StepState::NotFinished, "{id}");
            // A run that stopped: a task was cut off, or no VCF was checked.
            let cut = state(true, &ran, &["VEP"], id);
            assert_eq!(cut, StepState::NotFinished, "{id}");
            let early = state(true, &ran[1..], &[], id);
            assert_eq!(early, StepState::NotFinished, "{id}");
        }
        assert_eq!(state(true, &ran, &[], "03"), StepState::Done);
        assert_eq!(state(true, &ran, &[], "11"), StepState::Done);
        // They run from a VCF alone, also those that read a BAM's step when it is there.
        for id in ["06", "12", "13", "25", "27", "39"] {
            assert_eq!(state(true, &ran, &[], id), StepState::NotFinished, "{id}");
        }
        // A step that has its result is done, and one with a part of it is not.
        let hla = ["VCF_PRECHECK", "MITO_VARIANTS"];
        assert_eq!(state(true, &hla, &[], "20"), StepState::NotFinished);
    }

    /// Whether each step needs reads, read from main.nf and workflows/*.nf, not from
    /// the catalogue. A new step, or an upstream that changes the answer, stops here:
    /// look what feeds the first process of the step, and then set its line.
    #[test]
    fn each_step_needs_reads_as_the_pipeline_feeds_it() {
        const NEEDS_READS: [(&str, bool); 63] = [
            ("01b", true),  // FASTP(ch_fastq), workflows/upstream.nf
            ("02", true), // ALIGNMENT_PRECHECK(ch_alignment_rows), main.nf; ALIGN_MINIMAP2(ch_reads), upstream.nf
            ("03", false), // VCF_PRECHECK(ch_vcf_input), main.nf
            ("03a", true), // no process: a script that calls from the BAM
            ("03b", true), // the same
            ("03c", true), // the same
            ("03d", true), // the same
            ("04", true), // MANTA(ch_bam), sv.nf
            ("04a", true), // no process: a script that calls from the BAM
            ("04b", true), // the same
            ("05", true), // ANNOTSV: Manta's calls, sv.nf
            ("06", false), // CLINVAR_SCREEN(ch_clinvar_vcf), pgx.nf
            ("07", false), // PHARMCAT_PREPROCESS: ch_pgx_vcf, pgx.nf
            ("08", true), // HLA_TYPING(ch_bam), bam_analysis.nf
            ("09", true), // EXPANSION_HUNTER(ch_bam), bam_analysis.nf
            ("09b", true), // STRANGER(ch_expansion_vcf), bam_analysis.nf
            ("10", true), // TELOMERE_HUNTER(ch_bam), bam_analysis.nf
            ("11", false), // ROH: ch_vcf, clinical.nf
            ("12", false), // MITO_EXTRACT_CHRM: ch_vcf, with step 20's calls when they are there, clinical.nf
            ("13", false), // VEP_NORM: ch_review_vcf, annotation.nf
            ("14", false), // no process: a script that reads the VCF
            ("15", true),  // DUPHOLD: Manta's calls joined with ch_bam, sv.nf
            ("16", true),  // INDEXCOV(ch_all_bam), upstream.nf
            ("16b", true), // MOSDEPTH(ch_bam), bam_analysis.nf
            ("17", false), // CPSR: ch_vcf, clinical.nf
            ("18", true),  // CNVPYTOR(ch_bam), sv.nf
            ("19", true),  // DELLY(ch_bam), sv.nf
            ("20", true),  // MITO_VARIANTS: ch_bam, bam_analysis.nf
            ("21", true),  // CYRIUS: ch_bam, pgx.nf
            ("22", true),  // SURVIVOR_PREP: the calls of Manta, Delly and CNVpytor, sv.nf
            ("23", false), // CLINICAL_FILTER: VEP's VCF, annotation.nf
            ("24", false), // HTML_REPORT(ch_report_inputs), reporting.nf
            ("25", false), // PRS_SCORE_SITES: ch_vcf, clinical.nf
            ("26", false), // the processes of 25
            ("26b", false), // ANCESTRY_FINE_GENOTYPE: ch_vcf, clinical.nf
            ("27", false), // CPIC_LOOKUP: PharmCAT's result, with the others when they are there, pgx.nf
            ("28", true),  // MULTIQC: mosdepth's coverage, reporting.nf
            ("29", true),  // no process: a script that calls from the BAM
            ("30", false), // VCFANNO: VEP's VCF, annotation.nf
            ("31", false), // SLIVAR_PRIORITIZE: VEP's VCF, annotation.nf
            ("32", true),  // PYPGX: ch_bam joined with the VCF, pgx.nf
            ("33", true),  // SOMALIER(ch_bam), bam_analysis.nf
            ("34", true),  // CRAM_ARCHIVE(ch_bam), main.nf
            ("35", true),  // PARASCOPY(ch_bam), bam_analysis.nf
            ("35b", true), // PARAPHASE_CHECK(ch_bam), bam_analysis.nf
            ("36", true),  // PGX_CONSENSUS: ch_bam, pgx.nf
            ("37", true),  // Y_PILEUP(ch_y_bam), bam_analysis.nf
            ("38", false), // GLNEXUS: ch_gvcf, family.nf
            ("39", false), // COUPLE_CARRIER: the ClinVar hits, with the others when they are there, family.nf
            ("40", false), // CONSUMER_EXPORT: ch_gvcf, clinical.nf
            ("41", false), // BLOODTYPE: ch_vcf, main.nf
            ("42", false), // TRAITS_SITES(ch_gvcf), main.nf
            ("43", false), // ARCHAIC_GENOTYPES: ch_vcf joined with ch_gvcf, main.nf
            ("44", false), // ANCIENT_SITES(ch_gvcf), main.nf
            ("45", true),  // Y_STR(ch_ystr_bam), bam_analysis.nf
            ("46", true),  // LPA_DEPTH(ch_bam), main.nf
            ("47", true),  // VIRAL_READS(ch_bam), main.nf
            ("48", false), // EXOMISER_PREPARE: ch_vcf, main.nf
            ("49", true),  // CHIP_MUTECT2(ch_bam), main.nf
            ("50", true),  // MEI_DEPTH(ch_bam), main.nf
            ("51", false), // MOCHA_PREP(ch_vcf), main.nf
            ("52", true),  // VNTYPER(ch_bam), main.nf
            ("53", true),  // LOCITYPER(ch_bam), main.nf
        ];
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        let need = need_reads(&steps);
        let now: Vec<(&str, bool)> = steps
            .iter()
            .map(|s| (s.step.as_str(), need.contains(s.step.as_str())))
            .collect();
        assert_eq!(now, NEEDS_READS);
    }

    /// An exome from an indexed BAM that matches: no task aligned, `INDEXCOV` does
    /// not run, and calling failed. The recorded route alone says that step 02 is done.
    #[test]
    fn a_recorded_route_excuses_the_aligner_whatever_later_steps_did() {
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        let d = std::env::temp_dir().join(format!("og-route-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("nextflow")).unwrap();
        let mut table = "process\tsucceeded\tcached\tfailed\tignored\tunfinished\n".to_owned();
        // Steps can share a process, and the table has one row for each.
        let all: std::collections::BTreeSet<_> = steps.iter().flat_map(|s| &s.processes).collect();
        for p in all {
            let (ran, failed) = (p == "ALIGNMENT_PRECHECK", p == "DEEPVARIANT");
            table += &format!("{p}\t{}\t0\t{}\t0\t0\n", u8::from(ran), u8::from(failed));
        }
        std::fs::write(d.join("nextflow/process_status.tsv"), table).unwrap();
        std::fs::write(
            d.join("nextflow/process_input.tsv"),
            "sample\tinput\tgvcf\nS1\tbam\tno\n",
        )
        .unwrap();
        for (route, want) in [
            (Some("bam"), StepState::Done),
            (Some("pending"), StepState::NotFinished),
            (Some("private"), StepState::NotFinished),
            (None, StepState::NotFinished),
        ] {
            let path = d.join("nextflow/alignment-route.tsv");
            let _ = std::fs::remove_file(&path);
            if let Some(r) = route {
                let row = format!("run\tS1\t{r}\t-\t-\t-\t-\t-\t-\t0\n");
                let head = "run\tsample\troute\tkey\tgeneration\tbam\tbai\tbam_sha256\tbai_sha256\tgroups\n";
                std::fs::write(&path, head.to_owned() + &row).unwrap();
            }
            let src = Sources {
                traces: &[],
                events: None,
                stale: false,
            };
            let run = RunFiles::read(&d, &src).unwrap();
            let st = run.state("S1", &steps, 0.0, &TimeZone::UTC);
            let of = |id| st.steps.iter().find(|o| o.step.step == id).unwrap().state;
            assert_eq!(of("02"), want, "{route:?}");
            assert_eq!(of("03"), StepState::Failed);
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// The same exome in a table written before the recovery processes existed. It has
    /// no route, and step 02 stays done unless an index was built with no alignment.
    #[test]
    fn a_table_without_recovery_rows_excuses_the_aligner_of_an_exome_bam() {
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        let step = steps.iter().find(|s| s.step == "02").unwrap();
        let count = |succeeded| ProcessCounts {
            succeeded,
            ..ProcessCounts::default()
        };
        for (indexed, want) in [(0, StepState::Done), (1, StepState::NotFinished)] {
            let mut all: IndexMap<String, ProcessCounts> = steps
                .iter()
                .flat_map(|s| &s.processes)
                .filter(|p| !RECOVERY.contains(&p.as_str()))
                .map(|p| (p.clone(), count(0)))
                .collect();
            all.insert("ALIGNMENT_PRECHECK".to_owned(), count(1));
            all.insert("MINIMAP2_INDEX".to_owned(), count(indexed));
            all.get_mut("DEEPVARIANT").unwrap().failed = 1;
            let rows: Vec<(&str, &ProcessCounts)> = step
                .processes
                .iter()
                .filter_map(|p| all.get(p).map(|r| (p.as_str(), r)))
                .collect();
            let got = state_from_process_status(step, &rows, &all);
            assert_eq!(got, want, "index tasks: {indexed}");
        }
    }

    /// A direct run from the samples of `process_input.tsv`: a step is not planned
    /// when none of them had the FASTQ or the gVCF it reads. In every other case it
    /// is not finished, as in a run that was aborted at it.
    #[test]
    fn a_direct_run_did_not_plan_the_steps_whose_input_no_sample_had() {
        let steps = crate::steps::read_steps(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/steps.tsv"
        )))
        .unwrap();
        // A step that is no longer in the catalogue would never be looked at.
        for id in NEED_GVCF.iter().chain([&NEEDS_FASTQ]) {
            assert!(steps.iter().any(|s| s.step == *id), "{id}");
        }
        let d = std::env::temp_dir().join(format!("og-direct-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("nextflow")).unwrap();
        // The state of step `id` with this record, `ran` and `cut` having a task.
        let state = |record: Option<&str>, ran: &[&str], cut: &[&str], id: &str| {
            let mut table = "process\tsucceeded\tcached\tfailed\tignored\tunfinished\n".to_owned();
            let names: HashSet<&str> = steps
                .iter()
                .flat_map(|s| s.processes.iter().map(String::as_str))
                .collect();
            for p in names {
                let (ran, cut) = (ran.contains(&p), cut.contains(&p));
                table += &format!("{p}\t{}\t0\t0\t0\t{}\n", u8::from(ran), u8::from(cut));
            }
            std::fs::write(d.join("nextflow/process_status.tsv"), table).unwrap();
            let path = d.join("nextflow/process_input.tsv");
            let _ = std::fs::remove_file(&path);
            if let Some(r) = record {
                std::fs::write(&path, r).unwrap();
            }
            let src = Sources {
                traces: &[],
                events: None,
                stale: false,
            };
            let run = RunFiles::read(&d, &src).unwrap();
            let st = run.state("S1", &steps, 0.0, &TimeZone::UTC);
            st.steps.iter().find(|o| o.step.step == id).unwrap().state
        };
        let (out, open) = (StepState::NotPlanned, StepState::NotFinished);
        let ran = ["VCF_PRECHECK", "ROH"];
        let first = [
            ("40", "CONSUMER_EXPORT"),
            ("42", "TRAITS_SITES"),
            ("43", "ARCHAIC_GENOTYPES"),
            ("44", "ANCIENT_SITES"),
        ];
        for (id, process) in first {
            for (rows, want) in [
                ("S1\tvcf\tno\n", out),
                // main.nf writes bam for a row with a BAM and a VCF.
                ("S1\tbam\tno\n", out),
                ("S1\tcram\tno\nS2\tvcf\tno\n", out),
                ("S1\tvcf\tyes\n", open),
                ("S1\tbam\tyes\n", open),
                ("S1\tvcf\tno\nS2\tvcf\tyes\n", open),
                ("S1\tvcf\tyes\nS2\tbam\tno\n", open),
            ] {
                let record = format!("sample\tinput\tgvcf\n{rows}");
                assert_eq!(state(Some(&record), &ran, &[], id), want, "{id} {rows}");
                // Aborted at this step or at another, or before the VCF was checked.
                for cut in [process, "VEP"] {
                    assert_eq!(state(Some(&record), &ran, &[cut], id), open, "{id} {cut}");
                }
                assert_eq!(state(Some(&record), &ran[1..], &[], id), open, "{id}");
            }
            // The gVCF is not known.
            let old = "sample\tinput\nS1\tvcf\n";
            assert_eq!(state(Some(old), &ran, &[], id), open, "{id}");
            assert_eq!(state(None, &ran, &[], id), open, "{id}");
        }
        // A part of the step ran: it is not finished, whatever the record says.
        let part = ["VCF_PRECHECK", "TRAITS_SITES"];
        let none = "sample\tinput\tgvcf\nS1\tvcf\tno\n";
        assert_eq!(state(Some(none), &part, &[], "42"), open);

        for (record, want) in [
            ("sample\tinput\tgvcf\nS1\tbam\tyes\n", out),
            ("sample\tinput\tgvcf\nS1\tcram\tyes\nS2\tvcf\tno\n", out),
            ("sample\tinput\nS1\tbam\n", out),
            ("sample\tinput\tgvcf\nS1\tfastq\tyes\n", open),
            ("sample\tinput\tgvcf\nS1\tbam\tyes\nS2\tfastq\tyes\n", open),
        ] {
            assert_eq!(state(Some(record), &ran, &[], "01b"), want, "{record}");
            for cut in ["FASTP", "VEP"] {
                assert_eq!(state(Some(record), &ran, &[cut], "01b"), open, "{cut}");
            }
            assert_eq!(state(Some(record), &ran[1..], &[], "01b"), open);
        }
        assert_eq!(state(None, &ran, &[], "01b"), open);
        // A BAM is there: the steps that need reads are not finished.
        let bam = "sample\tinput\tgvcf\nS1\tbam\tno\n";
        assert_eq!(state(Some(bam), &ran, &[], "04"), open);
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// The record counts when it is whole, beside the table of its own run alone.
    #[test]
    fn the_input_record_is_read_when_it_is_whole_and_of_this_run() {
        let d = std::env::temp_dir().join(format!("og-input-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let (table, record) = (d.join("process_status.tsv"), d.join("process_input.tsv"));
        std::fs::write(&table, "").unwrap();
        // What no sample had: a FASTQ, reads, a gVCF.
        let read = || {
            let no = files::read_no_sample_had(&table);
            [no.fastq, no.reads, no.gvcf]
        };
        let nothing = [false; 3];
        assert_eq!(read(), nothing, "no record");
        for (text, want) in [
            ("sample\tinput\nS1\tvcf\n", [true, true, false]),
            ("sample\tinput\nS1\tvcf\nS2\tbam\n", [true, false, false]),
            ("sample\tinput\nS1\tfastq\n", nothing),
            ("sample\tinput\tgvcf\nS1\tvcf\tno\n", [true; 3]),
            ("sample\tinput\tgvcf\nS1\tvcf\tyes\n", [true, true, false]),
            ("sample\tinput\tgvcf\nS1\tbam\tno\n", [true, false, true]),
            ("sample\tinput\tgvcf\nS1\tfastq\tyes\n", nothing),
            // One wrong line, and the whole record says nothing.
            ("sample\tinput\tgvcf\nS1\tvcf\tno\nS2\tvcf\n", nothing),
            ("sample\tinput\tgvcf\nS1\tvcf\tno\nS2\tvcf\t\n", nothing),
            (
                "sample\tinput\tgvcf\nS1\tvcf\tno\nS2\tvcf\tmaybe\n",
                nothing,
            ),
            ("sample\tinput\tgvcf\nS1\tvcf\tno\nS2\tpod5\tno\n", nothing),
            ("sample\tinput\tgvcf\nS1\tvcf\tno\tx\n", nothing),
            ("sample\tinput\tgvcf\n\tvcf\tno\n", nothing),
            ("sample\tinput\nS1\tvcf\tno\n", nothing),
            ("sample\tinput\tgvcf\nS1\tvcf\tno", nothing),
            ("sample\tinput\tgvcf\n", nothing),
            ("sample\tinput\tother\nS1\tvcf\tno\n", nothing),
            ("S1\tvcf\tno\n", nothing),
            ("", nothing),
        ] {
            std::fs::write(&record, text).unwrap();
            assert_eq!(read(), want, "{text:?}");
        }
        std::fs::write(&record, "sample\tinput\tgvcf\nS1\tvcf\tno\n").unwrap();
        let hour = std::time::Duration::from_secs(3600);
        let later = std::time::SystemTime::now() + hour;
        let file = std::fs::File::options().write(true).open(&table).unwrap();
        file.set_modified(later).unwrap();
        assert_eq!(read(), nothing, "an earlier run's");
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// A step with no row and no task is left out only when all tasks ended
    /// well. A planned one is not finished.
    #[test]
    fn a_step_without_a_row_is_left_out_of_a_run_that_ended_well() {
        let steps = [step("01b", &["FASTP"], None), step("11", &["ROH"], None)];
        let state = |row: Option<&str>, unfinished: i128, run_all: bool| {
            let mut status = RunStatus::default();
            if let Some(r) = row {
                status.steps.insert("01b".into(), r.into());
            }
            let roh = ProcessCounts {
                succeeded: 1,
                unfinished,
                ..ProcessCounts::default()
            };
            let table = IndexMap::from([
                ("FASTP".to_owned(), ProcessCounts::default()),
                ("ROH".to_owned(), roh),
            ]);
            let inp = Inputs {
                status: run_all.then_some(&status),
                process_status: Some(&table),
                ..Inputs::default()
            };
            build("S1", &steps, &inp, 0.0, &TimeZone::UTC).steps[0].state
        };
        assert_eq!(state(None, 0, true), StepState::NotPlanned);
        assert_eq!(state(None, 1, true), StepState::NotFinished);
        assert_eq!(state(Some("planned"), 0, true), StepState::NotFinished);
        assert_eq!(state(None, 0, false), StepState::NotFinished);
    }

    #[test]
    fn a_quiet_run_reads_stopped_only_when_asked() {
        let steps = [step("01", &["A"], Some(1.0))];
        let tasks = vec![task("1", "A", "RUNNING", Some(10.0))];
        let mut inp = Inputs {
            event_tasks: tasks,
            ..Inputs::default()
        };
        let late = 10.0 + 6.0 * 3600.0 + 11.0;
        assert_eq!(
            build("S1", &steps, &inp, late, &TimeZone::UTC).run,
            RunState::Running
        );
        inp.heard = Some(5.0);
        let st = build("S1", &steps, &inp, late, &TimeZone::UTC);
        assert_eq!(st.run, RunState::Stopped);
        assert_eq!(st.last_heard, Some(20.0));
        assert_eq!(
            build("S1", &steps, &inp, late - 2.0, &TimeZone::UTC).run,
            RunState::Running
        );
    }
}
