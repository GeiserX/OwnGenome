//! `og summary collect`: one sample folder's step outputs read into
//! summary.json, the file both reports, the live site and the run delta
//! read.
//!
//! The port came in groups (`--only`), each checked against the Python
//! collector (`bin/collect_summary.py`) section by section before anything
//! switched to it. Group `a` is the model and the first seven sections:
//! coverage, callability, sex_check, sample_qc, mosaic_sex_loss,
//! read_count and variants, with the run status, the manifest and each
//! section's state. Group `b` is the clinical sections ([`group_b`]):
//! clinvar, carrier, acmg_sf, pharmcat, cpic, pypgx, cyrius, cpsr,
//! clinical (with the ACMG SF tier and the two-hit rule) and slivar, and
//! the CYP2D6 block.
//! Group `c` is copy number, HLA, the polygenic scores,
//! ancestry, structural variants, repeats, telomeres, runs of
//! homozygosity, the haplogroups, the opt-in step tables, chrM, traits with
//! the APOL1 G2 deletion, and the couple screen ([`group_c`]).
//! Without `--only` it reads all three groups and runs the post pass
//! ([`post`]): the readings that join sections, the steps not run, what no
//! step assessed, the last database re-check and what changed since the
//! previous run. That is the whole summary.json.
//!
//! How it reads a folder: one walk of the folder (`scan::FolderIndex`)
//! instead of a `glob` per candidate path; each input read once (the
//! step 33 table feeds two sections); the sample VCF, the one big input,
//! read on its own thread with BGZF inflated on many cores while the other
//! sections are read. A reader's error stays in its section, which is
//! then `unreadable` with a note that names the file.

pub mod acmg;
pub mod acmg_card;
pub mod assets;
pub mod carrier;
pub mod cdna_check;
pub(crate) mod clinical;
pub mod clinvar;
pub mod cpsr;
pub mod genes;
pub mod group_b;
pub mod group_c;
pub mod kept;
pub mod model;
pub mod older;
pub mod pgx;
pub mod phase;
pub mod post;
pub(crate) mod scan;
pub mod sections;
pub mod text;
pub(crate) mod time;
pub mod two_hits;

use crate::args::{self, Kind, Opt};
use model::{GROUP_A, Manifest, RunStatus, Section, Spec, Summary};
use pycompat::json::{Dump, dumps};
use scan::FolderIndex;
use sections::{Callability, Coverage, Data, Mosaic, ReadCount, SampleQc, SexCheck, Variants};
use std::io::Write;
use std::path::Path;

/// The note of a couple screen or a family ranking that is not shown.
pub const REFUSED_FAMILY: &str = "not shown: the relationship check (step 38) refused the family this \
    result came from, so its samples may be swapped. Correct the samples or the pedigree and run the \
    family check again (step 38, or the pipeline with the pedigree), then make this result and the \
    report again";

const USAGE: &str = "usage: og summary collect --sample SAMPLE --sample-dir SAMPLE_DIR [--out OUT]
                          [--declared-sex {male,female,}] [--assets ASSETS] [--only {a,b,c}] [--run-id ID]
";

const OPTS: &[Opt] = &[
    Opt("--sample", Kind::Value, true),
    Opt("--sample-dir", Kind::Value, true),
    Opt(
        "--declared-sex",
        Kind::Choice(&["male", "female", ""]),
        false,
    ),
    Opt("--out", Kind::Value, false),
    Opt("--run-id", Kind::Value, false),
    Opt("--assets", Kind::Value, false),
    Opt("--only", Kind::Choice(&["a", "b", "c"]), false),
];

/// What one collect reads.
#[derive(Debug, Clone)]
pub struct Input {
    pub sample: String,
    pub sample_dir: String,
    /// The samplesheet's sex, for a folder whose run status and manifest
    /// record none.
    pub declared_sex: Option<String>,
    /// The repository's `assets/` folder.
    pub assets: String,
    /// The group of sections to read: `a`, `b`, `c`, or all of them.
    pub group: Group,
    /// The folder of the two tables group c reads from `bin/`.
    pub tables: String,
}

/// The group of sections a collect reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Group {
    A,
    B,
    C,
    /// Every section and the post pass: the whole summary.json.
    All,
}

/// `og summary collect`: exit 0 when summary.json is written (whatever
/// its sections say), 1 when the sample folder cannot be read or the
/// summary cannot be written, 2 for a command line it cannot read.
pub fn cli(argv: &[String], out: &mut impl Write, err: &mut impl Write) -> u8 {
    let a = match args::parse(argv, OPTS) {
        Ok(a) => a,
        Err(e) => {
            let _ = write!(err, "{USAGE}");
            let _ = writeln!(err, "og summary collect: error: {e}");
            return 2;
        }
    };
    let input = Input {
        sample: a.text("--sample").to_owned(),
        sample_dir: a.text("--sample-dir").to_owned(),
        declared_sex: a.get("--declared-sex").map(str::to_owned),
        assets: a.get("--assets").map_or_else(default_assets, str::to_owned),
        tables: group_c::util::default_tables(),
        group: match a.get("--only") {
            Some("a") => Group::A,
            Some("b") => Group::B,
            Some("c") => Group::C,
            _ => Group::All,
        },
    };
    // A part of the sections must never replace the sample's complete
    // summary.json, so a part is written only where `--out` says.
    let target = match a.get("--out") {
        Some(t) => t.to_owned(),
        None if input.group == Group::All => crate::join(&input.sample_dir, "summary.json"),
        None => {
            let _ = write!(err, "{USAGE}");
            let _ = writeln!(
                err,
                "og summary collect: error: --only needs --out: a part of the sections never replaces summary.json"
            );
            return 2;
        }
    };
    // A mistyped or unreadable sample folder would read as one where no
    // step ran, and its summary would replace a good one with every section
    // missing. Only the folders below it count as empty when unreadable.
    if let Err(e) = readable_folder(&input.sample_dir) {
        return crate::finish(
            Err(format!("{}: not a readable folder: {e}", input.sample_dir)),
            err,
        );
    }
    // The sections' own data is freed before the text is made, and the
    // tree before the file is written: a large ClinVar list is in memory in
    // one form at a time.
    let read = match input.group {
        Group::All => post::collect(&input),
        Group::B => group_b::collect(&input).map(|s| s.to_json()),
        Group::A | Group::C => collect(&input).map(|s| s.to_json()),
    };
    let mut value = match read {
        Ok(v) => v,
        Err(e) => return crate::finish(Err(e), err),
    };
    if let Some(run_id) = a.get("--run-id")
        && let pycompat::json::Value::Object(fields) = &mut value
    {
        fields.insert(
            "run_id".into(),
            pycompat::json::Value::Str(run_id.to_owned()),
        );
    }
    let body = match dumps(
        &value,
        &Dump {
            indent: Some(1),
            ..Dump::default()
        },
    ) {
        Ok(b) => b + "\n",
        Err(e) => return crate::finish(Err(e.to_string()), err),
    };
    drop(value);
    let r = crate::write_file(&target, body.as_bytes());
    if r.is_ok() {
        let _ = writeln!(out, "Summary written: {target}");
    }
    crate::finish(r, err)
}

/// Ok when `dir` is a folder whose entries can be listed.
fn readable_folder(dir: &str) -> std::io::Result<()> {
    if !std::fs::metadata(dir)?.is_dir() {
        return Err(std::io::Error::other("not a folder"));
    }
    std::fs::read_dir(dir).map(drop)
}

/// The `assets/` folder of the checkout the binary sits in (`bin/.og/og-*`
/// and `rust/target/*/og` both do), else the one beside the binary's
/// folder, as the Python found it beside `bin/`.
fn default_assets() -> String {
    let exe = std::env::current_exe().unwrap_or_default();
    exe.ancestors()
        .skip(1)
        .map(|d| d.join("assets"))
        .find(|p| p.join("callability_genes.tsv").is_file())
        .unwrap_or_else(|| {
            exe.parent()
                .and_then(Path::parent)
                .unwrap_or(Path::new("."))
                .join("assets")
        })
        .display()
        .to_string()
}

/// What every group reads first: one walk of the folder, the run status
/// and the manifest.
pub struct Folder {
    pub index: FolderIndex,
    pub run: Option<RunStatus>,
    pub manifest: Option<Manifest>,
    pub secondary_findings: bool,
}

impl Folder {
    /// Walks the folder and reads its run status and manifest. An error is
    /// a run status or a manifest that is there and cannot be read: without
    /// it a result of an earlier run would be called current, so no summary
    /// is written.
    pub fn open(input: &Input) -> Result<Folder, String> {
        let dir = Path::new(&input.sample_dir);
        Self::read(dir, FolderIndex::walk(dir))
    }

    fn open_within(input: &Input) -> Result<Folder, String> {
        let dir = Path::new(&input.sample_dir);
        let index = FolderIndex::walk_within(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        Self::read(dir, index)
    }

    fn read(dir: &Path, index: FolderIndex) -> Result<Folder, String> {
        let run =
            read_optional(&index, &dir.join("logs/run_status.tsv"))?.map(|t| RunStatus::parse(&t));
        let manifest =
            read_optional(&index, &dir.join("run_manifest.tsv"))?.map(|t| Manifest::parse(&t));
        let secondary_findings = og_runlog::files::secondary_findings_enabled_where(dir, |path| {
            index.allows_metadata(path)
        })
        .map_err(|e| format!("cannot read the secondary-findings preference: {e}"))?;
        Ok(Folder {
            index,
            run,
            manifest,
            secondary_findings,
        })
    }
}

/// The Live preference, using only paths within the sample folder.
pub fn secondary_findings_enabled_within(dir: &Path) -> std::io::Result<bool> {
    let root = match dir.canonicalize() {
        Ok(root) => root,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            // An unsequenced family member may have no sample folder.
            scan::missing_or_refused(dir)?;
            return Ok(true);
        }
        Err(e) => return Err(e),
    };
    og_runlog::files::secondary_findings_enabled_where(dir, |path| {
        scan::metadata_within(&root, path)
    })
}

/// With a hits VCF in the folder, the ClinVar date step 06 stamped in it
/// (none without the stamp); none without a hits VCF.
pub fn hits_clinvar_date(input: &Input, folder: &Folder) -> Option<Option<String>> {
    folder
        .index
        .first(&[format!(
            "clinvar/{}_clinvar_hits.vcf",
            pycompat::mtime::escape(&input.sample)
        )])
        .map(|rel| clinvar::clinvar_file_date(&crate::join(&input.sample_dir, rel)))
}

/// Reads the folder into the summary of group a or group c.
pub fn collect(input: &Input) -> Result<Summary, String> {
    let folder = Folder::open(input)?;
    let (sections, declared_sex) = if input.group == Group::C {
        // The declared sex the chrY filter of CNVpytor reads comes from
        // step 33's table when the run status and manifest have none.
        let qc_declared = qc_table_declared(input, &folder);
        let declared_sex = declared(input, &folder, qc_declared.as_deref());
        let mut sections = read_c(input, &folder);
        post_c(
            input,
            &folder,
            &mut sections,
            &group_c::Others::default(),
            declared_sex.as_deref(),
        );
        (sections, declared_sex)
    } else {
        let sections = read_a(input, &folder);
        let declared_sex = declared(input, &folder, qc_declared(&sections));
        (sections, declared_sex)
    };
    let hits_clinvar_date = hits_clinvar_date(input, &folder);
    Ok(Summary {
        sample: input.sample.clone(),
        generated_utc: time::utc_minute(now()).unwrap_or_default(),
        run: folder.run,
        manifest: folder.manifest,
        secondary_findings: folder.secondary_findings,
        declared_sex,
        sections,
        cyp2d6: None,
        hits_clinvar_date,
    })
}

/// Reads the sections of group a, in [`GROUP_A`] order: the sample VCF on
/// its own thread while the other six are read.
pub fn read_a(input: &Input, folder: &Folder) -> Vec<Section> {
    let s = pycompat::mtime::escape(&input.sample);
    let find = |pats: &[String]| folder.index.first(pats).map(str::to_owned);
    let file = |rel: String| -> (String, String) { (crate::join(&input.sample_dir, &rel), rel) };
    let variants_at = find(&[format!("vcf/{s}.vcf.gz")]);
    // Nextflow's HTML_REPORT and run-all.sh (bin/write_manifest.sh) write
    // `run input vcf` for a run that started from the samplesheet's VCF.
    let vcf_input = folder
        .manifest
        .as_ref()
        .and_then(|m| m.value("run", "input"))
        == Some("vcf");
    let (variants, rest) = std::thread::scope(|scope| {
        let v = scope.spawn(|| {
            read_at(variants_at.map(file), |p| {
                Variants::read(p, vcf_input).map(Data::Variants)
            })
        });
        let rest = read_rest(input, &folder.index, &find, &file, exome(folder));
        (
            v.join()
                .unwrap_or_else(|_| Err("internal error: the variant reader stopped".into())),
            rest,
        )
    });
    let [
        coverage,
        callability,
        sex_check,
        sample_qc,
        mosaic,
        read_count,
    ] = rest;
    let reads = [
        coverage,
        callability,
        sex_check,
        sample_qc,
        mosaic,
        read_count,
        variants,
    ];
    let mut sections: Vec<Section> = GROUP_A
        .iter()
        .zip(reads)
        .map(|(spec, r): (&Spec, _)| Section::new(*spec, r, folder.run.as_ref()))
        .collect();
    older::mark(&mut sections, input, folder);
    let declared_sex = declared(input, folder, qc_declared(&sections));
    without_y(&mut sections, declared_sex.as_deref(), input);
    sections
}

/// Leaves the chrY genes out of the callability count when the sample's
/// sex chromosomes show no Y ([`sections::no_y_chromosome`]). Only current
/// evidence counts, and indexcov's only from the sample's own row: the
/// sex-check section shows the ped's last row, as the archived collector did.
fn without_y(sections: &mut [Section], declared: Option<&str>, input: &Input) {
    let current = |key: &str| {
        sections
            .iter()
            .find(|s| s.state == model::State::Ok && s.spec.key == key)
    };
    let qc = match current("sample_qc").and_then(|s| s.data.as_ref()) {
        Some(Data::SampleQc(q)) => Some(q),
        _ => None,
    };
    let sex = current("sex_check")
        .and_then(|s| s.source.as_deref())
        .and_then(|rel| {
            let path = crate::join(&input.sample_dir, rel);
            SexCheck::read_sample(
                &path,
                Some(&input.sample),
                &mut text::EvidenceRows::default(),
            )
            .ok()
        });
    if !sections::no_y_chromosome(qc, sex.as_ref(), declared) {
        return;
    }
    for s in sections.iter_mut() {
        if let Some(Data::Callability(c)) = &mut s.data {
            c.without_y();
        }
    }
}

/// Whether the run manifest says the run was an exome: its `run model_type`
/// row is `WES` (Nextflow's HTML_REPORT writes it for `--model_type WES`).
/// Without the row, `Coverage::read` still tells an exome from mosdepth's
/// summary.
fn exome(folder: &Folder) -> bool {
    folder
        .manifest
        .as_ref()
        .and_then(|m| m.value("run", "model_type"))
        == Some("WES")
}

/// The declared sex step 33's table records, from its section (read when
/// the section is ok or stale).
pub fn qc_declared(sections: &[Section]) -> Option<&str> {
    sections
        .iter()
        .find(|s| s.state == model::State::Ok && s.spec.key == "sample_qc")
        .and_then(|s| match &s.data {
            Some(Data::SampleQc(q)) => q.declared_sex(),
            _ => None,
        })
}

/// The Unix time now, in seconds; 0 for a clock before 1970.
pub(super) fn now() -> f64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0.0, |d| d.as_secs_f64())
}

/// The declared sex step 33's table records, read from the file, for a
/// group that does not read the `sample_qc` section (b and c). `None` when
/// the table is missing or cannot be read.
pub(super) fn qc_table_declared(input: &Input, folder: &Folder) -> Option<String> {
    let s = pycompat::mtime::escape(&input.sample);
    let rel = folder.index.first(&[format!("qc/{s}_sample_qc.tsv")])?;
    let p = crate::join(&input.sample_dir, rel);
    let rows = sections::read_tsv(&p).ok()?;
    SampleQc::read(&p, &rows)
        .ok()?
        .declared_sex()
        .map(str::to_owned)
}

/// The declared sex: the command line's, the run status's, the
/// manifest's, then step 33's; the first that is not empty.
pub fn declared(input: &Input, folder: &Folder, qc: Option<&str>) -> Option<String> {
    [
        input.declared_sex.as_deref(),
        folder.run.as_ref().and_then(|r| r.declared_sex.as_deref()),
        folder
            .manifest
            .as_ref()
            .and_then(|m| m.value("run", "declared_sex")),
        qc,
    ]
    .into_iter()
    .flatten()
    .find(|v| !v.is_empty())
    .map(str::to_owned)
}

/// Reads the sections of group c, in [`group_c::GROUP_C`] order.
pub fn read_c(input: &Input, folder: &Folder) -> Vec<Section> {
    let c = ctx_c(input, folder);
    let mut sections: Vec<Section> = group_c::read_all(&c)
        .into_iter()
        .zip(group_c::GROUP_C.iter())
        .map(|(r, spec)| {
            let r = r.and_then(|found| match found {
                None => Ok(None),
                Some((f, v)) => with_mtime(&f.path, f.rel, Data::Json(v)),
            });
            Section::new(*spec, r, folder.run.as_ref())
        })
        .collect();
    older::mark(&mut sections, input, folder);
    sections
}

/// The parts of the post pass that change group c's sections: the repeat
/// readings, Locityper's primary calls and CNVpytor's chrY filter. A part
/// that fails makes its own section unreadable, with a note that names the
/// file and the reading; the other sections and the summary stay.
fn post_c(
    input: &Input,
    folder: &Folder,
    sections: &mut [Section],
    others: &group_c::Others,
    declared_sex: Option<&str>,
) {
    let c = ctx_c(input, folder);
    let failed = {
        let mut view: Vec<(Spec, model::State, Option<&mut Data>)> = sections
            .iter_mut()
            .map(|s| (s.spec, s.state, s.data.as_mut()))
            .collect();
        group_c::post(&c, &mut view, others, declared_sex)
    };
    for (key, why) in failed {
        if let Some(s) = sections.iter_mut().find(|s| s.spec.key == key) {
            s.make_unreadable(&why);
        }
    }
}

fn ctx_c<'a>(input: &'a Input, folder: &'a Folder) -> group_c::Ctx<'a> {
    group_c::Ctx {
        sample: &input.sample,
        dir: &input.sample_dir,
        assets: &input.assets,
        tables: &input.tables,
        index: &folder.index,
        secondary_findings: folder.secondary_findings,
    }
}

/// What one reader gave: the file (relative), its mtime and its data.
type Read = Result<Option<(String, f64, Data)>, String>;

/// Reads the six sections other than variants, in order.
fn read_rest(
    input: &Input,
    index: &FolderIndex,
    find: &dyn Fn(&[String]) -> Option<String>,
    file: &dyn Fn(String) -> (String, String),
    exome: bool,
) -> [Read; 6] {
    let s = pycompat::mtime::escape(&input.sample);
    let coverage = read_at(
        find(&[
            format!("mosdepth/{s}.mosdepth.summary.txt"),
            format!("coverage/{s}.mosdepth.summary.txt"),
        ])
        .map(file),
        |p| Coverage::read_with_index(p, index, exome).map(Data::Coverage),
    );
    // An exome by the manifest or by mosdepth's summary (Coverage::read).
    let exome = exome || matches!(&coverage, Ok(Some((_, _, Data::Coverage(c)))) if c.on_target);
    let callability = read_at(
        find(&[
            format!("mosdepth/{s}_callability.bed.gz"),
            format!("coverage/{s}_callability.bed.gz"),
        ])
        .map(file),
        |p| {
            let catalog = sections::read_catalog(&input.assets)?;
            let exons = sections::read_exon_catalog(&input.assets)?;
            Callability::read_with_index(&catalog, exons.as_deref(), p, index, exome)
                .map(Data::Callability)
        },
    );
    let sex_check = read_at(
        find(&[
            "indexcov/indexcov-indexcov.ped".to_owned(),
            "indexcov/*-indexcov.ped".to_owned(),
        ])
        .map(file),
        |p| SexCheck::read(p).map(Data::SexCheck),
    );
    // Step 33's table feeds two sections; it is read once.
    let qc_at = find(&[format!("qc/{s}_sample_qc.tsv")]).map(file);
    let qc_rows = qc_at.as_ref().map(|(p, _)| sections::read_tsv(p));
    let rows = |p: &str| qc_rows.clone().unwrap_or_else(|| sections::read_tsv(p));
    let sample_qc = read_at(qc_at.clone(), |p| {
        SampleQc::read(p, &rows(p)?).map(Data::SampleQc)
    });
    let mosaic = match qc_at {
        None => Ok(None),
        Some((p, rel)) => match rows(&p).and_then(|r| Mosaic::read(&p, &r)) {
            Err(e) => Err(e),
            Ok(None) => Ok(None),
            Ok(Some(m)) => with_mtime(&p, rel, Data::MosaicSexLoss(m)),
        },
    };
    let read_count = read_at(find(&[format!("qc/{s}_read_count.tsv")]).map(file), |p| {
        ReadCount::read(p).map(Data::ReadCount)
    });
    [
        coverage,
        callability,
        sex_check,
        sample_qc,
        mosaic,
        read_count,
    ]
}

/// Runs a reader on the file found, if one was.
fn read_at(
    found: Option<(String, String)>,
    reader: impl FnOnce(&str) -> Result<Data, String>,
) -> Read {
    let Some((path, rel)) = found else {
        return Ok(None);
    };
    let data = reader(&path)?;
    with_mtime(&path, rel, data)
}

fn with_mtime(path: &str, rel: String, data: Data) -> Read {
    let t = pycompat::mtime::mtime(path).map_err(|e| format!("{}: {e}", crate::basename(path)))?;
    Ok(Some((rel, t, data)))
}

/// The text of a file that may not be there: `None` when it is no file,
/// an error when it is one and cannot be read.
fn read_optional(index: &FolderIndex, p: &Path) -> Result<Option<String>, String> {
    if !index.allows_metadata(p).map_err(|e| e.to_string())? {
        return Ok(None);
    }
    let Some(p) = p.to_str() else {
        return Ok(None);
    };
    if !crate::is_file(p) {
        return Ok(None);
    }
    crate::read_text(p).map(Some)
}

/// The place of a section in summary.json by its key: its title and step as
/// this version writes them, not as a saved file gives them.
pub fn spec_of(key: &str) -> Option<&'static Spec> {
    GROUP_A
        .iter()
        .chain(&group_b::GROUP_B)
        .chain(&group_c::GROUP_C)
        .find(|spec| spec.key == key)
}

/// Why a section that ran has no result to read, from its `data`: the step
/// wrote its file, and the file says that it could not assess the sample. Its
/// state is `ok`, so a reader that looks at the state alone takes its empty
/// list for a negative result. Every section says it in one of these ways:
/// `unavailable` with the reason, a `status` that is no reading, or a `call`
/// of `not_estimated`. AnnotSV's saved zero without a status is
/// [`group_c::annotsv_unavailable`]'s.
pub fn no_result(key: &str, data: &pycompat::json::Value) -> Option<String> {
    use pycompat::json::Value;
    if key == "annotsv" {
        return group_c::annotsv_unavailable(data);
    }
    let Value::Object(m) = data else { return None };
    if let Some(Value::Str(why)) = m.get("unavailable")
        && !why.is_empty()
    {
        return Some(why.clone());
    }
    match (m.get("status"), m.get("call")) {
        (Some(Value::Str(x)), _) if matches!(x.as_str(), "not assessed" | "too little depth") => {
            Some(x.clone())
        }
        (_, Some(Value::Str(x))) if x == "not_estimated" => Some("not estimated".to_owned()),
        _ => None,
    }
}

#[cfg(test)]
mod tests;
