//! The typed summary: section states, the run status, the manifest, and
//! how each is written into summary.json.
//!
//! Every object is built in the key order the Python collector inserted
//! its keys, because summary.json is compared with key order.

use super::sections::Data;
use super::time::utc_minute;
use indexmap::IndexMap;
use pycompat::json::Value;
use std::collections::HashMap;

/// summary.json's `schema_version`.
pub const SCHEMA_VERSION: i128 = 2;

/// Steps run-all.sh records in `logs/run_status.tsv`: the rows of
/// `assets/steps.tsv` with `recorded=yes` (a test keeps the two equal). A
/// section of another step (alignment and variant calling, steps 02 and 03,
/// which a run reuses on purpose) follows its row only when the run did the
/// step itself and wrote one ([`RunStatus::records`]); else it is never stale.
pub const RUN_ALL_STEPS: &[&str] = &[
    "03a", "03b", "03c", "03d", "04", "04a", "04b", "05", "06", "07", "08", "09", "09b", "10",
    "11", "12", "13", "14", "15", "16", "16b", "17", "18", "19", "20", "21", "22", "23", "25",
    "26", "26b", "27", "28", "29", "30", "31", "32", "33", "35", "35b", "37", "38", "39", "40",
    "41", "42", "43", "44", "45", "46", "47", "48", "49", "50", "51", "52", "53",
];

/// What a section's answer is worth.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum State {
    /// Read from its file.
    Ok,
    /// No file: the step has not run.
    Missing,
    /// No file, and the step failed in the last run.
    Failed,
    /// The file is older than the last run, and its step was not ok in it.
    Stale,
    /// The file is there but could not be read; the note says why.
    Unreadable,
}

impl State {
    /// The word summary.json uses.
    pub fn word(self) -> &'static str {
        match self {
            State::Ok => "ok",
            State::Missing => "missing",
            State::Failed => "failed",
            State::Stale => "stale",
            State::Unreadable => "unreadable",
        }
    }
}

/// One section's place in summary.json.
#[derive(Debug, Clone, Copy)]
pub struct Spec {
    pub key: &'static str,
    pub title: &'static str,
    pub step: &'static str,
}

/// The sections `og summary collect --only a` reads, in summary.json's
/// order (the start of the Python `SECTIONS`).
pub const GROUP_A: [Spec; 7] = [
    Spec {
        key: "coverage",
        title: "Coverage (mosdepth)",
        step: "16b",
    },
    Spec {
        key: "callability",
        title: "Gene callability (mosdepth)",
        step: "16b",
    },
    Spec {
        key: "sex_check",
        title: "Sex check (indexcov)",
        step: "16",
    },
    Spec {
        key: "sample_qc",
        title: "Sample identity and contamination (somalier, VerifyBamID2)",
        step: "33",
    },
    Spec {
        key: "mosaic_sex_loss",
        title: "Mosaic loss of chromosome Y or X",
        step: "33",
    },
    Spec {
        key: "read_count",
        title: "Reads kept by alignment",
        step: "02",
    },
    Spec {
        key: "variants",
        title: "Variant calling",
        step: "03",
    },
];

/// A file from an earlier run beside a section's new main file.
#[derive(Debug, Clone)]
pub struct OlderFile {
    /// Relative to the sample folder.
    pub file: String,
    pub date: String,
    /// The step that writes it, and that step's result in the last run.
    pub step: String,
    pub result: String,
}

impl OlderFile {
    pub fn to_json(&self) -> Value {
        obj([
            ("file", Value::Str(self.file.clone())),
            ("date", Value::Str(self.date.clone())),
            ("step", Value::Str(self.step.clone())),
            ("result", Value::Str(self.result.clone())),
        ])
    }
}

/// One section of the summary.
#[derive(Debug)]
pub struct Section {
    pub spec: Spec,
    pub state: State,
    /// The file it was read from, relative to the sample folder.
    pub source: Option<String>,
    pub file_date: Option<String>,
    pub note: Option<String>,
    /// The files of an `ok` section that are from an earlier run; `note` then
    /// names them. `stale` is for the main file alone.
    pub older_files: Vec<OlderFile>,
    /// Present for `ok` and `stale` only.
    pub data: Option<Data>,
}

impl Section {
    /// Sets the state from what the reader returned, the file's time and
    /// the run status, as the Python collector did.
    pub fn new(
        spec: Spec,
        read: Result<Option<(String, f64, Data)>, String>,
        run: Option<&RunStatus>,
    ) -> Section {
        let mut s = Section {
            spec,
            state: State::Missing,
            source: None,
            file_date: None,
            note: None,
            older_files: Vec::new(),
            data: None,
        };
        match read {
            Err(note) => {
                s.state = State::Unreadable;
                s.note = Some(note);
            }
            Ok(None) => {
                if let Some(run) = run
                    && run
                        .steps
                        .get(spec.step)
                        .is_some_and(|r| r.starts_with("failed"))
                {
                    s.state = State::Failed;
                    s.note = Some(format!(
                        "step {} failed in the run of {}; its log is in logs/",
                        spec.step,
                        run.started_utc
                            .as_deref()
                            .filter(|t| !t.is_empty())
                            .unwrap_or("unknown date")
                    ));
                }
            }
            Ok(Some((source, mtime, data))) => {
                s.state = State::Ok;
                s.source = Some(source);
                s.file_date = utc_minute(mtime);
                s.data = Some(data);
                if let Some(run) = run
                    && let Some(started) = run.started_epoch
                    && run.records(spec.step)
                {
                    let result = run.steps.get(spec.step).map(String::as_str);
                    if result != Some("ok") && is_stale(mtime, started) {
                        s.state = State::Stale;
                        s.note = Some(format!(
                            "from an earlier run ({}); step {} was {} in the run of {}",
                            utc_minute(mtime).unwrap_or_default(),
                            spec.step,
                            result.filter(|r| !r.is_empty()).unwrap_or("not run"),
                            run.started_utc.as_deref().unwrap_or("None"),
                        ));
                    }
                }
            }
        }
        s
    }

    /// Marks a section whose reading failed after its file was read (a
    /// part of the post pass): `unreadable`, as a reader's error leaves it,
    /// with a note that names the file the section came from.
    pub fn make_unreadable(&mut self, why: &str) {
        self.note = Some(match self.source.as_deref() {
            Some(src) => format!("{}: {why}", crate::basename(src)),
            None => why.to_owned(),
        });
        self.state = State::Unreadable;
        self.source = None;
        self.file_date = None;
        self.older_files.clear();
        self.data = None;
    }

    /// Whether the section reads an older file whose name ends in `end`.
    pub fn has_older(&self, end: &str) -> bool {
        self.older_files.iter().any(|f| f.file.ends_with(end))
    }

    pub fn to_json(&self) -> Value {
        let mut m = IndexMap::new();
        m.insert("title".into(), Value::Str(self.spec.title.into()));
        m.insert("step".into(), Value::Str(self.spec.step.into()));
        m.insert("state".into(), Value::Str(self.state.word().into()));
        m.insert("source".into(), opt_s(self.source.as_deref()));
        m.insert("file_date".into(), opt_s(self.file_date.as_deref()));
        m.insert("note".into(), opt_s(self.note.as_deref()));
        if !self.older_files.is_empty() {
            let files = self.older_files.iter().map(OlderFile::to_json);
            m.insert("older_files".into(), Value::Array(files.collect()));
        }
        m.insert(
            "data".into(),
            self.data
                .as_ref()
                .map_or_else(|| Value::Object(IndexMap::new()), Data::to_json),
        );
        Value::Object(m)
    }
}

/// A file written before the run started is from an earlier run. A file
/// written in the very second the run started is the run's own.
pub fn is_stale(mtime: f64, started_epoch: f64) -> bool {
    mtime < started_epoch
}

/// `logs/run_status.tsv`, which run-all.sh writes.
#[derive(Debug, Default)]
pub struct RunStatus {
    pub started_epoch: Option<f64>,
    pub started_utc: Option<String>,
    pub declared_sex: Option<String>,
    /// Each step's result (`ok`, `skipped (no BAM)`, `failed (exit 1)`), as
    /// [`og_runlog::files::shown_result`] says it.
    pub steps: HashMap<String, String>,
}

impl RunStatus {
    /// Whether the run answers for `step`: run-all.sh always records it, or
    /// it wrote a row because this run did the step itself. A skipped one was
    /// reused on purpose.
    pub fn records(&self, step: &str) -> bool {
        RUN_ALL_STEPS.contains(&step)
            || self
                .steps
                .get(step)
                .is_some_and(|r| !r.starts_with("skipped"))
    }

    /// Reads the table: `meta` and `step` rows of at least three cells;
    /// lines starting with `#` are comments. A `started_epoch` that is not
    /// a number leaves the one before it. The start time is written from
    /// the epoch; without one, from a `meta started_utc` row.
    pub fn parse(text: &str) -> RunStatus {
        let mut st = RunStatus::default();
        for line in text.lines() {
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 3 || c[0].starts_with('#') {
                continue;
            }
            match (c[0], c[1]) {
                ("meta", "started_epoch") => {
                    if let Ok(v) = pycompat::num::parse_float(c[2]) {
                        st.started_epoch = Some(v);
                    }
                }
                ("meta", "started_utc") => st.started_utc = Some(c[2].to_owned()),
                ("meta", "declared_sex") => st.declared_sex = Some(c[2].to_owned()),
                ("step", step) => {
                    st.steps
                        .insert(step.to_owned(), og_runlog::files::shown_result(c[2]));
                }
                _ => {}
            }
        }
        // A start time that names no date (NaN, infinity) is no start time:
        // Python stopped with a traceback here and wrote no summary.
        if let Some(e) = st.started_epoch {
            match utc_minute(e) {
                Some(t) => st.started_utc = Some(t),
                None => st.started_epoch = None,
            }
        }
        st
    }
}

/// `run_manifest.tsv` (bin/write_manifest.sh): section, key, value; a
/// value with tabs keeps them.
#[derive(Debug, Default)]
pub struct Manifest(pub Vec<[String; 3]>);

impl Manifest {
    pub fn parse(text: &str) -> Manifest {
        Manifest(
            text.lines()
                .filter_map(|line| {
                    let c: Vec<&str> = line.split('\t').collect();
                    (c.len() >= 3 && !c[0].starts_with('#'))
                        .then(|| [c[0].to_owned(), c[1].to_owned(), c[2..].join("\t")])
                })
                .collect(),
        )
    }

    /// The value of the first row of `section` and `key`.
    pub fn value(&self, section: &str, key: &str) -> Option<&str> {
        self.0
            .iter()
            .find(|r| r[0] == section && r[1] == key)
            .map(|r| r[2].as_str())
    }

    pub fn to_json(&self) -> Value {
        Value::Array(
            self.0
                .iter()
                .map(|r| Value::Array(r.iter().map(|c| Value::Str(c.clone())).collect()))
                .collect(),
        )
    }
}

/// The summary of one sample, as far as the ported sections go.
#[derive(Debug)]
pub struct Summary {
    pub sample: String,
    pub generated_utc: String,
    pub run: Option<RunStatus>,
    pub manifest: Option<Manifest>,
    pub secondary_findings: bool,
    pub declared_sex: Option<String>,
    pub sections: Vec<Section>,
    /// The CYP2D6 callers side by side (group b).
    pub cyp2d6: Option<super::pgx::Cyp2d6>,
    /// With a hits VCF: the date of the ClinVar file step 06 used, as it
    /// stamped it (none when the hits VCF has no stamp). Without one, the
    /// manifest's date stands.
    pub hits_clinvar_date: Option<Option<String>>,
}

impl Summary {
    pub fn to_json(&self) -> Value {
        let manifest = self.manifest.as_ref();
        let db = |key: &str| opt_s(manifest.and_then(|m| m.value("data", key)));
        let mut run = IndexMap::new();
        run.insert("status_file".into(), Value::Bool(self.run.is_some()));
        run.insert(
            "started_utc".into(),
            opt_s(self.run.as_ref().and_then(|r| r.started_utc.as_deref())),
        );
        run.insert("declared_sex".into(), opt_s(self.declared_sex.as_deref()));
        let mut databases = IndexMap::new();
        // The date of the file that produced the hits, never one read from
        // the installed files when the report was built.
        let clinvar_release = match &self.hits_clinvar_date {
            Some(stamp) => stamp
                .as_deref()
                .map_or(Value::Null, |s| Value::Str(s.to_owned())),
            None => db("clinvar_file_date"),
        };
        databases.insert("clinvar_release".into(), clinvar_release);
        databases.insert("cpsr_clinvar_release".into(), db("cpsr_clinvar_release"));
        databases.insert("hla_database".into(), db("hla_database"));
        let mut m = IndexMap::new();
        m.insert("schema_version".into(), Value::Int(SCHEMA_VERSION));
        m.insert("sample".into(), Value::Str(self.sample.clone()));
        m.insert(
            "generated_utc".into(),
            Value::Str(self.generated_utc.clone()),
        );
        m.insert("run".into(), Value::Object(run));
        m.insert("databases".into(), Value::Object(databases));
        m.insert(
            "manifest".into(),
            manifest.map_or(Value::Array(Vec::new()), Manifest::to_json),
        );
        m.insert(
            "sections".into(),
            Value::Object(
                self.sections
                    .iter()
                    .filter(|s| self.secondary_findings || s.spec.key != "acmg_sf")
                    .map(|s| {
                        let mut value = s.to_json();
                        if !self.secondary_findings
                            && !crate::secondary_findings::PGX_SECTIONS.contains(&s.spec.key)
                        {
                            crate::secondary_findings::prune_rows(&mut value);
                        }
                        (s.spec.key.to_owned(), value)
                    })
                    .collect(),
            ),
        );
        if !self.secondary_findings {
            m.insert(crate::secondary_findings::FIELD.into(), Value::Bool(false));
        }
        if let Some(c) = &self.cyp2d6 {
            m.insert("cyp2d6".into(), c.to_json());
        }
        Value::Object(m)
    }
}

pub fn opt_s(s: Option<&str>) -> Value {
    s.map_or(Value::Null, |s| Value::Str(s.to_owned()))
}

/// An ordered JSON object of `pairs`.
pub fn obj<'a>(pairs: impl IntoIterator<Item = (&'a str, Value)>) -> Value {
    Value::Object(pairs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}
