//! The readers of group a: depth, gene callability, sex and karyotype,
//! sample identity, mosaic sex-chromosome loss, read count and variant
//! counts. Each returns the file it read and its typed data, `None` when
//! the step wrote nothing, or the note of an unreadable section.

use super::group_c::util::os_note;
use super::model::{Manifest, RunStatus, Section, State, is_stale, obj, opt_s};
pub use crate::callability::OwnerStatus;
use crate::callability::{CALLABLE_SHARE, CLINICAL_PANEL, CallableBases};
use crate::{basename, float, int, text_lines};
use indexmap::IndexMap;
use pycompat::csv::{DictReader, DictRow, Quoting};
use pycompat::json::Value;
use std::collections::{HashMap, HashSet};
use std::io::BufRead;
use std::sync::LazyLock;

/// The data of one section.
#[derive(Debug, Clone, PartialEq)]
pub enum Data {
    Coverage(Coverage),
    Callability(Callability),
    SexCheck(SexCheck),
    SampleQc(SampleQc),
    MosaicSexLoss(Mosaic),
    ReadCount(ReadCount),
    Variants(Variants),
    /// A section of group c, kept as the ordered JSON it writes.
    Json(Value),
    ClinVar(super::clinvar::ClinVar),
    Carrier(super::carrier::Carrier),
    AcmgSf(super::acmg_card::AcmgCard),
    PharmCat(super::pgx::PharmCat),
    Cpic(super::pgx::Cpic),
    Pypgx(super::pgx::Pypgx),
    Cyrius(super::pgx::Cyrius),
    Cpsr(super::cpsr::Cpsr),
    Clinical(super::clinical::Clinical),
    Slivar(super::clinical::Slivar),
}

impl Data {
    pub fn to_json(&self) -> Value {
        match self {
            Data::Coverage(d) => d.to_json(),
            Data::Callability(d) => d.to_json(),
            Data::SexCheck(d) => d.to_json(),
            Data::SampleQc(d) => d.to_json(),
            Data::MosaicSexLoss(d) => d.to_json(),
            Data::ReadCount(d) => d.to_json(),
            Data::Variants(d) => d.to_json(),
            Data::Json(v) => v.clone(),
            Data::ClinVar(d) => d.to_json(),
            Data::Carrier(d) => d.to_json(),
            Data::AcmgSf(d) => d.to_json(),
            Data::PharmCat(d) => d.to_json(),
            Data::Cpic(d) => d.to_json(),
            Data::Pypgx(d) => d.to_json(),
            Data::Cyrius(d) => d.to_json(),
            Data::Cpsr(d) => d.to_json(),
            Data::Clinical(d) => d.to_json(),
            Data::Slivar(d) => d.to_json(),
        }
    }
}

fn opt_float(x: Option<f64>) -> Value {
    x.map_or(Value::Null, Value::Float)
}

/// `Exception` text as the Python collector's catch-all wrote it.
pub fn py_error(kind: &str, msg: &str) -> String {
    format!("{kind}: {msg}")
}

/// `float(x)` that is a number and not NaN, else `None` (`num` in Python).
pub fn num(x: Option<&str>) -> Option<f64> {
    pycompat::num::parse_float(x?).ok().filter(|v| !v.is_nan())
}

// --- tables ------------------------------------------------------------------------

/// The rows of a tab-separated table with a header, as `csv.DictReader`
/// reads it. An error is the note of the section.
pub fn read_tsv(path: &str) -> Result<Vec<DictRow>, String> {
    let mut lines = text_lines(path).map_err(|e| os_note(&e))?;
    let iter = std::iter::from_fn(move || {
        let mut s = String::new();
        match lines.read_line(&mut s) {
            Ok(true) => Some(Ok(s)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    });
    DictReader::new(iter, '\t', Quoting::Minimal)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| py_error(e.exception(), &e.to_string()))
}

/// The key and value rows of a step's `key\tvalue` table: a row with an
/// empty key is left out, a later key replaces an earlier one in its place.
/// The value is `None` when the row has no value cell, `""` when the table
/// has no value column.
fn key_values(rows: &[DictRow]) -> IndexMap<String, Option<String>> {
    let mut out = IndexMap::new();
    for r in rows {
        if let Some(Some(k)) = r.get("key")
            && !k.is_empty()
        {
            let v = match r.get("value") {
                None => Some(String::new()),
                Some(v) => v.map(str::to_owned),
            };
            out.insert(k.to_owned(), v);
        }
    }
    out
}

fn kv_json(rows: &IndexMap<String, Option<String>>) -> IndexMap<String, Value> {
    rows.iter()
        .map(|(k, v)| (k.clone(), opt_s(v.as_deref())))
        .collect()
}

// --- coverage (step 16b, mosdepth) -----------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct Coverage {
    /// The `mean` of the `total` row, the last one when there are several;
    /// for an exome, of the `total_region` row.
    pub mean_depth: Option<f64>,
    /// The run is an exome (by the rule `read` describes), so the mean is
    /// over the capture regions. summary.json carries `on_target: true`
    /// only then, so a whole genome's section keeps its one key; og facts
    /// reads it to write the assay type `wes`.
    pub on_target: bool,
}

impl Coverage {
    /// Reads mosdepth's summary. A whole genome's mean depth is the `total`
    /// row. An exome's is the `total_region` row, the mean over the capture
    /// regions mosdepth was given: `total` spreads the reads over the whole
    /// genome, a few X for a 100x exome, and every reader of the mean (the
    /// QC lines, the live headline, the genome facts' depth floor) would
    /// read the exome as too thin. An exome summary without `total_region`
    /// has no mean depth.
    ///
    /// The run is an exome when `exome` says so (the run manifest's
    /// `run model_type` is `WES`), or when the summary shows a capture: a
    /// `total_region` under half as long as `total`. 500 bp windows tile
    /// every contig mosdepth reads, so their `total_region` is exactly as
    /// long as `total`; a capture kit covers 1-3% of the genome. The second
    /// rule serves every path that writes no manifest row: run-all.sh with
    /// `--model_type WES`, a re-render with 24-html-report.sh, og live's
    /// re-read of a sample folder, and step 16b with `CAPTURE_BED`.
    pub fn read(path: &str, exome: bool) -> Result<Coverage, String> {
        Self::read_inner(path, None, exome)
    }

    pub(super) fn read_with_index(
        path: &str,
        index: &super::scan::FolderIndex,
        exome: bool,
    ) -> Result<Coverage, String> {
        Self::read_inner(path, Some(index), exome)
    }

    fn read_inner(
        path: &str,
        index: Option<&super::scan::FolderIndex>,
        exome: bool,
    ) -> Result<Coverage, String> {
        // The `length` and `mean` of the last `total` and `total_region` rows.
        let (mut total, mut region) = (None, None);
        for r in read_tsv(path)? {
            let row = match r.get("chrom") {
                Some(Some("total")) => &mut total,
                Some(Some("total_region")) => &mut region,
                _ => continue,
            };
            let cell = |k: &str| r.get(k).flatten().map(str::to_owned);
            *row = Some((cell("length"), cell("mean")));
        }
        let length = |row: &Option<(Option<String>, Option<String>)>| {
            row.as_ref()
                .and_then(|(l, _)| l.as_deref())
                .and_then(|l| l.parse::<u64>().ok())
        };
        let on_target =
            og_caveat::assay_from_evidence(None, exome, length(&total), length(&region))
                == og_caveat::Assay::Exome;
        let summed = if on_target { length(&region) } else { None };
        let row = if on_target { region } else { total };
        let mut mean_depth = match row.and_then(|(_, m)| m) {
            Some(m) if !m.is_empty() => Some(float(&m).map_err(|e| py_error("ValueError", &e))?),
            _ => None,
        };
        // mosdepth leaves a target on a contig with no reads out of
        // `total_region`, though it writes the target to regions.bed.gz with
        // depth 0. Every target base belongs in the capture's mean.
        if let (Some(m), Some(summed)) = (mean_depth, summed)
            && let Some(all) = capture_length(path, index)?
            && all > summed
        {
            mean_depth = Some((m * summed as f64 / all as f64 * 100.0).round() / 100.0);
        }
        Ok(Coverage {
            mean_depth,
            on_target,
        })
    }

    fn to_json(&self) -> Value {
        let mut pairs = vec![("mean_depth", opt_float(self.mean_depth))];
        if self.on_target {
            pairs.push(("on_target", Value::Bool(true)));
        }
        obj(pairs)
    }
}

/// The bases of every capture target in mosdepth's `<prefix>.regions.bed.gz`
/// beside the summary `<prefix>.mosdepth.summary.txt`; `None` when there
/// is no such file (or the active `FolderIndex` refuses it).
fn capture_length(
    summary: &str,
    index: Option<&super::scan::FolderIndex>,
) -> Result<Option<u64>, String> {
    let Some(prefix) = summary.strip_suffix(".mosdepth.summary.txt") else {
        return Ok(None);
    };
    let regions = format!("{prefix}.regions.bed.gz");
    let exists = match index {
        Some(index) => index.is_file(&regions),
        None => std::path::Path::new(&regions).is_file(),
    };
    if !exists {
        return Ok(None);
    }
    let name = basename(&regions);
    // Checked again on the open file: the path can change after `is_file`.
    let file = match index {
        Some(index) => index.open(&regions),
        None => super::scan::FolderIndex::default().open(&regions),
    }
    .map_err(|e| os_note(&e))?;
    let mut lines = crate::file_lines(file, &regions).map_err(|e| os_note(&e))?;
    let mut line = String::new();
    let mut all: u64 = 0;
    while lines
        .read_line(&mut line)
        .map_err(|e| py_error("OSError", &e.to_string()))?
    {
        let body = line.trim_end_matches(['\n', '\r']);
        if body.is_empty() || body.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = body.split('\t').collect();
        let bound = |i: usize| c.get(i).and_then(|v| v.parse::<u64>().ok());
        let (Some(start), Some(end)) = (bound(1), bound(2)) else {
            return Err(format!("{name}: a row has no start and end"));
        };
        all += end.saturating_sub(start);
    }
    Ok(Some(all))
}

// --- selected steps that left no result ------------------------------------------

/// What a section's note and its `not_run` line say of a step the run
/// selected that wrote nothing for the sample.
pub const SELECTED_NO_RESULT: &str = "selected, no result";

/// The sections whose step the run selected and that have no file, in the
/// order of `sections`, each with a note that says so.
///
/// The selection is the `run tools` row of `run_manifest.tsv`: the
/// `--tools` names, separated by spaces (HTML_REPORT writes it from
/// main.nf's tool list). `assets/steps.tsv` names the step of each tool and
/// the sections each step feeds; the one in `assets` is read, else the one
/// beside the binary. A section is marked when it is `missing` (a `failed`
/// one already says its step failed), a selected step feeds it, and it is
/// not in `skip` (the sections that are no step of their own).
/// Nextflow runs the Y haplogroup and Y-STR steps only for declared males.
///
/// `None` when the run did not say what it selected (no `run tools` row:
/// the bash runner writes none), or the catalogue cannot be read: the
/// sections then read as before, `missing` with no note.
pub fn selected_no_result(
    sections: &mut [Section],
    manifest: Option<&Manifest>,
    assets: &str,
    skip: &[&str],
    declared_sex: Option<&str>,
) -> Option<Vec<&'static str>> {
    let tools: Vec<&str> = manifest?
        .value("run", "tools")?
        .split_whitespace()
        .collect();
    let here = std::path::Path::new(assets).join("steps.tsv");
    let catalogue = if here.is_file() {
        here
    } else {
        og_runlog::steps::default_path()?
    };
    let steps = og_runlog::steps::read_steps(&catalogue).ok()?;
    let mut out = Vec::new();
    const MALE_ONLY: [&str; 3] = ["y_haplogroup", "y_tree", "y_str"];
    for s in sections.iter_mut().filter(|s| {
        let key = s.spec.key;
        s.state == State::Missing
            && !skip.contains(&key)
            && (declared_sex == Some("male") || !MALE_ONLY.contains(&key))
    }) {
        let Some(step) = steps.iter().find(|st| {
            !st.tool.is_empty()
                && tools.contains(&st.tool.as_str())
                && st.sections.iter().any(|k| k == s.spec.key)
        }) else {
            continue;
        };
        s.note = Some(format!(
            "{SELECTED_NO_RESULT}: --tools named {}, but step {} wrote nothing for this sample",
            step.tool, step.step
        ));
        out.push(s.spec.key);
    }
    Some(out)
}

// --- gene callability (step 16b) -----------------------------------------------------

/// The share of a gene's bases at the depth, and what it means.
#[derive(Debug, Clone, PartialEq)]
pub enum Reading {
    Read(f64),
    NotRead(f64),
    /// The body reached the share, a coding exon did not (step 16b's exon
    /// table): the gene is not read.
    ExonNotRead(f64),
    /// A gene of the clinical panel whose body reached the share, in a table
    /// with none of its coding exons: whether they were read is not known.
    ExonsNotMeasured(f64),
    NotOnReference,
    /// An exome, judged on coding exons: the exon table has none of this
    /// gene, so its capture cannot be judged.
    NotAssessedExome,
    /// A gene of the male-specific part of chrY in a sample whose sex
    /// chromosomes show no Y ([`Callability::without_y`]): nothing to read.
    NoY,
}

impl Reading {
    fn word(&self) -> &'static str {
        match self {
            Reading::Read(_) => "read",
            Reading::NotRead(_) => "not read",
            Reading::ExonNotRead(_) => "exon not read",
            Reading::ExonsNotMeasured(_) => "coding exons not measured",
            Reading::NotOnReference => "not on this reference",
            Reading::NotAssessedExome => "not assessed on an exome",
            Reading::NoY => "no Y chromosome",
        }
    }

    fn share(&self) -> Value {
        match self {
            Reading::Read(s)
            | Reading::NotRead(s)
            | Reading::ExonNotRead(s)
            | Reading::ExonsNotMeasured(s) => Value::Float(*s),
            Reading::NotOnReference | Reading::NotAssessedExome | Reading::NoY => Value::Null,
        }
    }
}

/// A gene's coding exon with the lowest share at the depth.
#[derive(Debug, Clone, PartialEq)]
pub struct WorstExon {
    /// `GENE:exonN`, as `assets/callability_exons.tsv` names it.
    pub exon: String,
    pub share: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Gene {
    pub gene: String,
    pub hgnc_id: String,
    pub reasons: Vec<String>,
    pub owner: Option<String>,
    /// The owner's step and whether it ran, for an owner `owner_step` knows.
    pub owner_run: Option<OwnerRun>,
    pub reading: Reading,
    /// Its worst coding exon, when step 16b measured exons and one was
    /// under the share.
    pub worst_exon: Option<WorstExon>,
    /// The coding exons step 16b's exon table measured.
    pub exons: usize,
    /// On chrY outside the pseudoautosomal regions: only a Y carries it.
    pub y_specific: bool,
}

impl Gene {
    /// The summary's row of a gene that was not read. A gene with an owner
    /// says what the owner's step left, another gives its HGNC id.
    fn unread_row(&self) -> Value {
        let mut m = vec![("gene", Value::Str(self.gene.clone()))];
        if let Some(owner) = &self.owner {
            let run = self.owner_run.as_ref();
            m.push(("owner", Value::Str(owner.clone())));
            m.push(("owner_step", opt_s(run.map(|r| r.step))));
            m.push(("owner_status", opt_s(run.map(|r| r.status.word()))));
        } else {
            m.push(("hgnc_id", Value::Str(self.hgnc_id.clone())));
        }
        m.push((
            "reasons",
            Value::Array(self.reasons.iter().map(|r| Value::Str(r.clone())).collect()),
        ));
        m.push(("share", self.reading.share()));
        m.push(("status", Value::Str(self.reading.word().into())));
        if let Some(w) = &self.worst_exon {
            m.push((
                "worst_exon",
                obj([
                    ("exon", Value::Str(w.exon.clone())),
                    ("share", Value::Float(w.share)),
                ]),
            ));
        }
        obj(m)
    }
}

/// The step that calls an owned gene, and what it left for this sample.
#[derive(Debug, Clone, PartialEq)]
pub struct OwnerRun {
    pub step: &'static str,
    pub status: OwnerStatus,
}

/// The step behind an owner of `assets/callability_genes.tsv` and the file
/// that step writes in the sample folder (`{s}` the sample, `{t}` the
/// gene's table in `assets/paralog_loci.tsv`) when it ran. `None` for an
/// owner this list does not know. Step 08's T1K tables are under
/// `hla_t1k/` and `kir_t1k/` from the bash step, `hla/` and `kir/` from
/// the pipeline: [`owner_also`] names the second place.
fn owner_step(owner: &str) -> Option<(&'static str, &'static str)> {
    Some(match owner {
        "hla" => ("08", "hla_t1k/{s}_hla_genotype.tsv"),
        "kir" => ("08", "kir_t1k/{s}_kir_genotype.tsv"),
        "parascopy" => ("35", "paralogs/{s}_{t}_copy_number.tsv"),
        "pypgx" => ("32", "pypgx/{s}_pypgx_summary.tsv"),
        "cn_loci:HBA" => ("35", "paralogs/{s}_hba_copy_number.tsv"),
        "cn_loci:CYP21A2" => ("35", "paralogs/{s}_cyp21a2_psv.tsv"),
        "cn_loci:HP" | "cn_loci:CCL3L1" | "cn_loci:LCE3BC" => ("35", "paralogs/{s}_cn_dosage.tsv"),
        "cn_loci:LPA_KIV2" => ("46", "lpa/{s}_lpa_kiv2.tsv"),
        "cn_loci:RHD" => ("41", "bloodtype/{s}_bloodtype.tsv"),
        _ => return None,
    })
}

/// Where the Nextflow pipeline publishes an owner's file that the bash
/// step writes elsewhere.
fn owner_also(owner: &str) -> Option<&'static str> {
    match owner {
        "hla" => Some("hla/{s}_hla_genotype.tsv"),
        "kir" => Some("kir/{s}_kir_genotype.tsv"),
        _ => None,
    }
}

/// The file the owner's step writes for this gene in `dir`, the sample
/// folder, and its step. A Parascopy gene without a table has no file:
/// step 35 never answers for it. Of two places, the one that holds the
/// file.
fn owner_file(
    r: &CatalogRow,
    dir: &std::path::Path,
    s: &str,
    index: &super::scan::FolderIndex,
) -> Option<(&'static str, Option<std::path::PathBuf>)> {
    let (step, file) = owner_step(&r.owner)?;
    let file = if r.owner == "parascopy" {
        r.table.as_deref().map(|t| file.replace("{t}", t))
    } else {
        Some(file.to_owned())
    };
    let path = |f: &str| dir.join(f.replace("{s}", s));
    let file = file
        .map(|f| path(&f))
        .map(|p| match owner_also(&r.owner).map(path) {
            Some(other) if !index.is_file(&p) && index.is_file(&other) => other,
            _ => p,
        });
    Some((step, file))
}

/// What the owner's step left at `file`, judged as a section is
/// ([`super::model::Section::new`]): a file older than the run's start, from
/// a step that was not ok in that run, is from an earlier run.
fn owner_status(
    step: &str,
    file: Option<&std::path::Path>,
    run: Option<&RunStatus>,
    index: &super::scan::FolderIndex,
) -> OwnerStatus {
    let Some(mtime) = file
        .filter(|f| index.is_file(f))
        .and_then(|f| pycompat::mtime::mtime(f).ok())
    else {
        return OwnerStatus::NotRun;
    };
    if let Some(run) = run
        && let Some(started) = run.started_epoch
        && run.records(step)
        && run.steps.get(step).map(String::as_str) != Some("ok")
        && is_stale(mtime, started)
    {
        return OwnerStatus::Earlier;
    }
    OwnerStatus::Ran
}

/// The genes an owner's table holds a result for.
enum Called {
    /// Every gene the owner calls from this table.
    All,
    Genes(HashSet<String>),
}

impl Called {
    fn all_or_none(yes: bool) -> Called {
        if yes {
            Called::All
        } else {
            Called::Genes(HashSet::new())
        }
    }
}

/// What the table of `owner` holds a result for. A step writes its table
/// also when it has no result: Parascopy could not run on a locus, the
/// flanks have too little depth, T1K typed no allele. `Err` for a table that
/// cannot be read. `None` for an owner this list does not know.
fn called_genes(owner: &str, path: &str) -> Option<Result<Called, String>> {
    use super::group_c as c;
    Some(match owner {
        "hla" => c::hla_typed_genes(path).map(Called::Genes),
        "kir" => c::kir_typed_genes(path).map(Called::Genes),
        "pypgx" => super::pgx::pypgx_called_genes(path).map(Called::Genes),
        "parascopy" => c::parascopy_called(path).map(|genes| match genes {
            None => Called::All,
            Some(g) => Called::Genes(g.into_iter().map(str::to_owned).collect()),
        }),
        "cn_loci:HBA" => c::metric_table_called(path).map(Called::all_or_none),
        "cn_loci:CYP21A2" => c::cyp21a2_called(path).map(Called::all_or_none),
        "cn_loci:HP" | "cn_loci:CCL3L1" | "cn_loci:LCE3BC" => {
            c::dosage_called(path, owner.trim_start_matches("cn_loci:")).map(Called::all_or_none)
        }
        "cn_loci:LPA_KIV2" => c::kiv2_estimated(path).map(Called::all_or_none),
        "cn_loci:RHD" => c::rhd_determined(path).map(Called::all_or_none),
        _ => return None,
    })
}

/// Each owner's table and what it holds a result for, read once.
type CalledTables = HashMap<(String, std::path::PathBuf), Option<Result<Called, String>>>;

/// The status of a gene whose owner's step ran, by what the step's table
/// holds for the gene ([`called_genes`]): a table with no result for it is
/// no call, never "ran". A table that is there but cannot be read says
/// nothing about any gene: unknown, never "gave no call".
fn table_status(
    r: &CatalogRow,
    status: OwnerStatus,
    file: Option<&std::path::Path>,
    tables: &mut CalledTables,
) -> OwnerStatus {
    let (OwnerStatus::Ran, Some(file)) = (status, file) else {
        return status;
    };
    let called = tables
        .entry((r.owner.clone(), file.to_owned()))
        .or_insert_with(|| called_genes(&r.owner, &file.to_string_lossy()));
    match called {
        None | Some(Ok(Called::All)) => status,
        Some(Err(_)) => OwnerStatus::Unknown,
        Some(Ok(Called::Genes(genes))) if genes.contains(&r.gene) => OwnerStatus::Ran,
        Some(Ok(Called::Genes(_))) => OwnerStatus::NoCall,
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Callability {
    pub min_depth: i128,
    /// The hard-to-read genes of the catalog.
    pub genes: Vec<Gene>,
    /// The catalog's other genes, listed for the ACMG SF or CPIC list alone.
    /// `None` when the table is from a catalog that did not have them: then
    /// nothing says how well any of them was read.
    pub clinical_panel: Option<Vec<Gene>>,
    /// The coding exons of the hard-to-read genes step 16b's exon table measured;
    /// `None` when there was no exon table (a folder from before it).
    pub exons_checked: Option<usize>,
    /// An exome with the exon table: each gene judged on its coding exons,
    /// not on its body, whose introns a capture leaves out.
    pub on_exons: bool,
}

/// One data row of a mosdepth thresholds table of one depth.
struct ThresholdRow {
    chrom: String,
    start: i128,
    end: i128,
    region: String,
    counts: CallableBases,
}

/// The data rows of a mosdepth thresholds table of one depth: the depth,
/// and each row's chromosome, interval, region and callable counts.
type Thresholds = (i128, Vec<ThresholdRow>);

fn thresholds(table: &str) -> Result<Thresholds, String> {
    let name = basename(table);
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut lines = text_lines(table).map_err(|e| os_note(&e))?;
    let mut line = String::new();
    while lines
        .read_line(&mut line)
        .map_err(|e| py_error("OSError", &e.to_string()))?
    {
        if pycompat::num::py_strip(&line).is_empty() {
            continue;
        }
        let body = line.trim_end_matches('\n');
        rows.push(body.split('\t').map(str::to_owned).collect());
    }
    let depth_col = rows.first().filter(|h| {
        h[0].starts_with('#')
            && h.len() == 5
            && h[4]
                .strip_suffix('X')
                .is_some_and(|d| !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()))
    });
    let Some(head) = depth_col else {
        return Err(format!(
            "{name} is not mosdepth's thresholds table of one depth"
        ));
    };
    let min_depth = int(&head[4][..head[4].len() - 1]).map_err(|e| py_error("ValueError", &e))?;
    let mut out = Vec::with_capacity(rows.len() - 1);
    for c in &rows[1..] {
        if c.len() != 5 {
            return Err(format!("{name}: a row has {} columns, not 5", c.len()));
        }
        let v = |s: &str| int(s).map_err(|e| py_error("ValueError", &e));
        let (start, end, ok) = (v(&c[1])?, v(&c[2])?, v(&c[4])?);
        let counts = end
            .checked_sub(start)
            .and_then(|total| CallableBases::new(ok, total))
            .ok_or_else(|| format!("{name}: invalid callable base count for {}", c[3]))?;
        out.push(ThresholdRow {
            chrom: c[0].clone(),
            start,
            end,
            region: c[3].clone(),
            counts,
        });
    }
    Ok((min_depth, out))
}

struct MeasuredExon {
    exon: String,
    number: u32,
    counts: CallableBases,
}

/// Each gene's coding exons as one: their bases and callable bases, and how
/// many exons those are.
type ExonSums = HashMap<String, (CallableBases, usize)>;

/// One row of `assets/callability_exons.tsv`: a coding exon of a catalog
/// gene, its interval 0-based and end-exclusive as in a BED file.
pub struct ExpectedExon {
    pub exon: String,
    pub gene: String,
    pub chrom: String,
    pub start: i128,
    pub end: i128,
}

/// The exon catalog this version ships.
static SHIPPED_EXONS: LazyLock<Vec<ExpectedExon>> = LazyLock::new(|| {
    include_str!("../../../../../assets/callability_exons.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .filter_map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            let [exon, gene, _, chrom, start, end] = c[..] else {
                return None;
            };
            Some(ExpectedExon {
                exon: exon.to_owned(),
                gene: gene.to_owned(),
                chrom: chrom.to_owned(),
                start: start.parse().ok()?,
                end: end.parse().ok()?,
            })
        })
        .collect()
});

/// The coding exons this version's exon catalog has for `gene`.
fn shipped_exons(gene: &str) -> &'static [&'static ExpectedExon] {
    static BY_GENE: LazyLock<HashMap<&str, Vec<&ExpectedExon>>> = LazyLock::new(|| {
        let mut by_gene: HashMap<&str, Vec<&ExpectedExon>> = HashMap::new();
        for x in SHIPPED_EXONS.iter() {
            by_gene.entry(x.gene.as_str()).or_default().push(x);
        }
        by_gene
    });
    BY_GENE.get(gene).map_or(&[], Vec::as_slice)
}

/// How many they are: a gene of the clinical panel was read only when step 16b
/// measured each of them.
pub fn coding_exons(gene: &str) -> usize {
    shipped_exons(gene).len()
}

/// The gene and the exon number of a name `GENE:exonN`, written as the exon
/// catalog writes it: 1 to 5 digits and no leading zero, so an exon has one
/// name, and a name read from a file has a bounded length.
pub fn exon_name(name: &str) -> Option<(&str, u32)> {
    let (gene, digits) = name.rsplit_once(":exon")?;
    let plain = (1..=5).contains(&digits.len())
        && !digits.starts_with('0')
        && digits.bytes().all(|b| b.is_ascii_digit());
    (plain && !gene.is_empty())
        .then(|| digits.parse().ok())
        .flatten()
        .map(|number| (gene, number))
}

/// The interval of each row of an exon table, by the exon's name.
type Measured<'a> = HashMap<&'a str, (&'a str, i128, i128)>;

fn measured_at(measured: &Measured, x: &ExpectedExon) -> bool {
    measured.get(x.exon.as_str()) == Some(&(x.chrom.as_str(), x.start, x.end))
}

/// Reads `assets/callability_exons.tsv`, or `None` when the assets folder
/// has none (then the shipped catalog checks the exon table).
pub fn read_exon_catalog(assets: &str) -> Result<Option<Vec<ExpectedExon>>, String> {
    const NAME: &str = "callability_exons.tsv";
    if !crate::is_file(crate::join(assets, NAME)) {
        return Ok(None);
    }
    let mut out = Vec::new();
    for r in super::assets::asset_rows(assets, NAME)? {
        let cell = |k: &str| -> Result<String, String> {
            match r.get(k) {
                None => Err(py_error("KeyError", &crate::repr(k))),
                Some(v) => Ok(v.unwrap_or_default().to_owned()),
            }
        };
        let v = |k: &str| cell(k).and_then(|c| int(&c).map_err(|e| py_error("ValueError", &e)));
        out.push(ExpectedExon {
            exon: cell("exon")?,
            gene: cell("gene")?,
            chrom: cell("chrom")?,
            start: v("start")?,
            end: v("end")?,
        });
    }
    Ok(Some(out))
}

/// Read the exon table against the catalog. Keep each gene's least
/// callable unread exon, using its exon number to break exact ties, and
/// each gene's coding exons summed.
/// Every coding exon of a catalog gene with a position on a chromosome of the
/// gene table (`contigs`) must have its row, at the interval the exon catalog
/// gives: an exon without a row was never measured, so its gene could
/// otherwise read as read. An exon with two rows is refused too.
fn worst_unread_exons(
    catalog: &[&CatalogRow],
    expected: &[ExpectedExon],
    contigs: &HashSet<&str>,
    name: &str,
    rows: &[ThresholdRow],
    measured: &Measured,
) -> Result<(HashMap<String, MeasuredExon>, ExonSums), String> {
    // Whether each catalog gene is of the clinical panel.
    let genes: HashMap<&str, bool> = catalog
        .iter()
        .map(|r| (r.gene.as_str(), r.clinical_panel()))
        .collect();
    let mut coding: HashMap<&str, Vec<&ExpectedExon>> = HashMap::new();
    for x in expected {
        coding.entry(x.gene.as_str()).or_default().push(x);
    }
    let mut worst: HashMap<String, MeasuredExon> = HashMap::new();
    let mut sums: ExonSums = HashMap::new();
    let mut seen: HashSet<&str> = HashSet::new();
    for ThresholdRow { region, counts, .. } in rows {
        let counts = *counts;
        let Some((gene, number)) = exon_name(region) else {
            return Err(format!("{name}: {region:?} is not named GENE:exonN"));
        };
        let Some(&panel) = genes.get(gene) else {
            continue;
        };
        // mosdepth writes one row for each exon. A second one would count its
        // bases twice in the gene's share.
        if !seen.insert(region) {
            return Err(format!(
                "{name} has more than one row for {region}; delete it and run step 16b again"
            ));
        }
        // A row that is no coding exon of the gene is not counted, or the gene
        // would have more exons than it has. A clinical gene is judged on this
        // version's exons, as og-facts does.
        let known = if panel {
            shipped_exons(gene)
        } else {
            coding.get(gene).map_or(&[][..], Vec::as_slice)
        };
        if !known.is_empty()
            && !known
                .iter()
                .any(|x| x.exon == *region && measured_at(measured, x))
        {
            continue;
        }
        sums.entry(gene.to_owned())
            .and_modify(|(c, n)| (*c, *n) = (c.add(counts), *n + 1))
            .or_insert((counts, 1));
        if counts.is_read() {
            continue;
        }
        if worst.get(gene).is_none_or(|w| {
            counts
                .compare_share(w.counts)
                .then_with(|| number.cmp(&w.number))
                .is_lt()
        }) {
            worst.insert(
                gene.to_owned(),
                MeasuredExon {
                    exon: region.clone(),
                    number,
                    counts,
                },
            );
        }
    }
    let placed: HashSet<&str> = catalog
        .iter()
        .filter(|r| r.start != ".")
        .map(|r| r.gene.as_str())
        .collect();
    for x in expected
        .iter()
        .filter(|x| placed.contains(x.gene.as_str()) && contigs.contains(x.chrom.as_str()))
    {
        if !measured_at(measured, x) {
            return Err(format!(
                "{name} has no row for {} at {}:{}-{}: it was written from another assets/callability_exons.tsv; delete it and run step 16b again, without CALLABILITY_EXONS if you set it",
                x.exon, x.chrom, x.start, x.end
            ));
        }
    }
    Ok((worst, sums))
}

/// Identify the full step 16b gene list, including genes absent from the
/// sample's reference. Sorting makes the ID independent of file order.
pub fn catalog_id<'a>(genes: impl IntoIterator<Item = &'a str>) -> String {
    use sha2::{Digest, Sha256};

    let mut names: Vec<_> = genes.into_iter().collect();
    names.sort_unstable();
    let mut hash = Sha256::new();
    for name in names {
        hash.update((name.len() as u64).to_be_bytes());
        hash.update(name.as_bytes());
    }
    hash.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

/// One row of `assets/callability_genes.tsv`.
pub struct CatalogRow {
    pub gene: String,
    pub hgnc_id: String,
    pub chrom: String,
    pub start: String,
    pub reasons: String,
    pub owner: String,
    /// A Parascopy gene's table in `assets/paralog_loci.tsv`.
    pub table: Option<String>,
}

impl CatalogRow {
    /// Listed for the ACMG SF or CPIC list alone, not as hard to read.
    pub fn clinical_panel(&self) -> bool {
        self.reasons == CLINICAL_PANEL
    }
}

/// Reads the catalog: its comment lines left out, cells as written.
pub fn read_catalog(assets: &str) -> Result<Vec<CatalogRow>, String> {
    const NAME: &str = "callability_genes.tsv";
    let p = crate::join(assets, NAME);
    if !crate::is_file(&p) {
        return Err(format!(
            "{NAME} is not in {assets}: the report needs the repository's assets/ folder (og report render --assets)"
        ));
    }
    let text = std::fs::read(&p).map_err(|e| py_error("OSError", &e.to_string()))?;
    let text =
        String::from_utf8(text).map_err(|e| py_error("UnicodeDecodeError", &e.to_string()))?;
    let lines = text
        .split_inclusive('\n')
        .filter(|l| !l.starts_with('#'))
        .map(|l| Ok::<_, std::io::Error>(l.to_owned()));
    let mut out = Vec::new();
    for r in DictReader::new(lines, '\t', Quoting::None) {
        let r = r.map_err(|e| py_error(e.exception(), &e.to_string()))?;
        let cell = |k: &str| -> Result<String, String> {
            match r.get(k) {
                None => Err(py_error("KeyError", &crate::repr(k))),
                Some(v) => Ok(v.unwrap_or_default().to_owned()),
            }
        };
        out.push(CatalogRow {
            gene: cell("gene")?,
            hgnc_id: cell("hgnc_id")?,
            chrom: cell("chrom")?,
            start: cell("start")?,
            reasons: cell("reasons")?,
            owner: cell("owner")?,
            table: None,
        });
    }
    // Step 35 writes one Parascopy table per row of paralog_loci.tsv, for
    // the genes the row names.
    if out.iter().any(|r| r.owner == "parascopy")
        && crate::is_file(crate::join(assets, "paralog_loci.tsv"))
    {
        let mut tables = HashMap::new();
        for r in super::assets::asset_rows(assets, "paralog_loci.tsv")? {
            let cell = |k: &str| r.get(k).flatten().unwrap_or_default().to_owned();
            for g in cell("genes").split(',') {
                tables.entry(g.to_owned()).or_insert_with(|| cell("table"));
            }
        }
        for r in out.iter_mut().filter(|r| r.owner == "parascopy") {
            r.table = tables.get(&r.gene).cloned();
        }
    }
    Ok(out)
}

impl Callability {
    /// Step 16b's per-gene table (mosdepth `--thresholds` of one depth over
    /// the catalog's genes: chrom, start, end, gene, bases at the depth)
    /// read against the catalog.
    /// A gene table with a row for none of the clinical panel's genes, though it
    /// has rows on their chromosomes, is from a catalog before them: the
    /// hard-to-read genes are read as ever and the panel stays unmeasured. Not
    /// so when the exon table beside it holds their exons: the two tables are
    /// then of two catalogs, and neither is read.
    /// The exon table is checked for missing rows against the exon catalog of
    /// the assets folder (`read_exon_catalog`), else against the shipped one.
    pub fn read(catalog: &[CatalogRow], table: &str) -> Result<Callability, String> {
        Self::read_with_index(
            catalog,
            None,
            table,
            &super::scan::FolderIndex::default(),
            false,
        )
    }

    /// With `exome` (the run is one, [`Coverage::read`]) and step 16b's
    /// exon table beside the gene table, each gene is judged on its coding
    /// exons: a capture reads exons, not introns, so on the gene body almost
    /// every gene would fall short.
    pub(super) fn read_with_index(
        catalog: &[CatalogRow],
        expected_exons: Option<&[ExpectedExon]>,
        table: &str,
        index: &super::scan::FolderIndex,
        exome: bool,
    ) -> Result<Callability, String> {
        let name = basename(table);
        let (min_depth, rows) = thresholds(table)?;
        let bases: HashMap<&str, CallableBases> =
            rows.iter().map(|r| (r.region.as_str(), r.counts)).collect();
        if bases.is_empty() {
            return Err(format!("{name} has no gene rows"));
        }
        // mosdepth writes no row on a contig the BAM lacks: a chromosome with
        // no row at all is not on the sample's reference; a gene missing from
        // a chromosome that has rows means another catalog wrote the table.
        let contigs: HashSet<&str> = rows.iter().map(|c| c.chrom.as_str()).collect();
        let sample = name.strip_suffix("_callability.bed.gz");
        // Step 16b's exon table beside it, when that step measured exons.
        let exon_table = sample.and_then(|s| {
            let p =
                std::path::Path::new(table).with_file_name(format!("{s}_callability_exons.bed.gz"));
            index.is_file(&p).then(|| p.to_string_lossy().into_owned())
        });
        let exon_rows = match &exon_table {
            Some(p) => Some((basename(p), thresholds(p)?.1)),
            None => None,
        };
        let before_panel = {
            let mut due = catalog
                .iter()
                .filter(|r| r.clinical_panel() && contigs.contains(r.chrom.as_str()))
                .peekable();
            let panel: HashSet<&str> = catalog
                .iter()
                .filter(|r| r.clinical_panel())
                .map(|r| r.gene.as_str())
                .collect();
            let exons = exon_rows.iter().flat_map(|(_, rows)| rows).any(|x| {
                x.region
                    .rsplit_once(":exon")
                    .is_some_and(|(gene, _)| panel.contains(gene))
            });
            !exons && due.peek().is_some() && !due.any(|r| bases.contains_key(r.gene.as_str()))
        };
        let catalog: Vec<&CatalogRow> = catalog
            .iter()
            .filter(|r| !(before_panel && r.clinical_panel()))
            .collect();
        // The table is <sample folder>/mosdepth/ (bash) or coverage/ (Nextflow)
        // <s>_callability.bed.gz: the owner steps write into the same folder.
        let folder = std::path::Path::new(table)
            .parent()
            .and_then(|p| p.parent());
        // run-all.sh's run status, which tells a file of this run from one an
        // earlier run left (Folder::open has read it already; a run status it
        // could not read stopped the summary before this reader).
        let run = folder
            .map(|d| d.join("logs/run_status.tsv"))
            .filter(|p| index.allows(p))
            .and_then(|p| std::fs::read_to_string(p).ok())
            .map(|t| RunStatus::parse(&t));
        let measured: Measured = exon_rows
            .iter()
            .flat_map(|(_, rows)| rows)
            .map(|r| (r.region.as_str(), (r.chrom.as_str(), r.start, r.end)))
            .collect();
        // The worst coding exon of each catalog gene.
        let (worst, sums) = match &exon_rows {
            Some((name, rows)) => {
                let expected = expected_exons.unwrap_or(&SHIPPED_EXONS);
                worst_unread_exons(&catalog, expected, &contigs, name, rows, &measured)?
            }
            None => (HashMap::new(), HashMap::new()),
        };
        let on_exons = exome && exon_table.is_some();
        let mut genes = Vec::with_capacity(catalog.len());
        let mut panel = Vec::new();
        let mut tables = HashMap::new();
        for r in catalog {
            let exons = sums.get(r.gene.as_str());
            let (reading, worst_exon) = if r.start == "." || !contigs.contains(r.chrom.as_str()) {
                (Reading::NotOnReference, None)
            } else {
                let Some(&counts) = bases.get(r.gene.as_str()) else {
                    return Err(format!(
                        "{name} has no row for {}: it was written from another assets/callability_genes.tsv; delete it and run step 16b again, without CALLABILITY_GENES if you set it",
                        r.gene
                    ));
                };
                let read = counts.is_read();
                let share = counts.summary_share();
                let worst_exon = worst.get(r.gene.as_str()).map(|w| WorstExon {
                    exon: w.exon.clone(),
                    share: w.counts.summary_share(),
                });
                // A clinical gene is read only with each of its coding exons
                // measured where it lies, whatever exon catalog the assets
                // folder has: a count of rows does not show which they are.
                let coding = shipped_exons(&r.gene);
                let complete = !r.clinical_panel()
                    || (!coding.is_empty() && coding.iter().all(|x| measured_at(&measured, x)));
                let reading = if on_exons {
                    match exons {
                        None => Reading::NotAssessedExome,
                        Some((c, _)) if worst_exon.is_some() => Reading::NotRead(c.summary_share()),
                        Some((c, _)) if complete => Reading::Read(c.summary_share()),
                        Some((c, _)) => Reading::ExonsNotMeasured(c.summary_share()),
                    }
                } else if !read {
                    Reading::NotRead(share)
                } else if worst_exon.is_some() {
                    Reading::ExonNotRead(share)
                } else if !complete {
                    Reading::ExonsNotMeasured(share)
                } else {
                    Reading::Read(share)
                };
                (reading, worst_exon)
            };
            let owner = (r.owner != ".").then(|| r.owner.clone());
            let owner_run = match (folder, sample) {
                (Some(dir), Some(s)) => owner_file(r, dir, s, index).map(|(step, file)| {
                    let status = owner_status(step, file.as_deref(), run.as_ref(), index);
                    let status = table_status(r, status, file.as_deref(), &mut tables);
                    OwnerRun { step, status }
                }),
                _ => None,
            };
            let list = if r.clinical_panel() {
                &mut panel
            } else {
                &mut genes
            };
            list.push(Gene {
                gene: r.gene.clone(),
                hgnc_id: r.hgnc_id.clone(),
                reasons: r.reasons.split(',').map(str::to_owned).collect(),
                owner,
                owner_run,
                reading,
                worst_exon,
                exons: exons.map_or(0, |(_, n)| *n),
                y_specific: y_specific(r),
            });
        }
        Ok(Callability {
            min_depth,
            exons_checked: exon_table
                .is_some()
                .then(|| genes.iter().map(|g| g.exons).sum()),
            genes,
            clinical_panel: (!panel.is_empty()).then_some(panel),
            on_exons,
        })
    }

    /// Marks the unread genes of the male-specific part of chrY as having
    /// no Y chromosome to read, for a sample whose sex chromosomes show
    /// none (`super::no_y_chromosome`). They then leave the count. A
    /// gene there that was read says the Y is there after all, so nothing
    /// is marked.
    pub fn without_y(&mut self) {
        let y = |g: &&mut Gene| g.y_specific && g.reading != Reading::NotOnReference;
        if self
            .genes
            .iter_mut()
            .filter(y)
            .any(|g| matches!(g.reading, Reading::Read(_)))
        {
            return;
        }
        for g in self.genes.iter_mut().filter(y) {
            g.reading = Reading::NoY;
            g.worst_exon = None;
        }
    }

    fn to_json(&self) -> Value {
        let not_read = |owned: bool| {
            Value::Array(
                self.genes
                    .iter()
                    .filter(|g| {
                        !matches!(g.reading, Reading::Read(_) | Reading::NoY)
                            && g.owner.is_some() == owned
                    })
                    .map(Gene::unread_row)
                    .collect(),
            )
        };
        let read = self
            .genes
            .iter()
            .filter(|g| matches!(g.reading, Reading::Read(_)))
            .count();
        let no_y: Vec<Value> = self
            .genes
            .iter()
            .filter(|g| g.reading == Reading::NoY)
            .map(|g| Value::Str(g.gene.clone()))
            .collect();
        let mut m = vec![
            ("min_depth", Value::Int(self.min_depth)),
            ("min_mapq", Value::Int(20)),
            ("min_share", Value::Float(CALLABLE_SHARE)),
            (
                "catalog_genes",
                Value::Int((self.genes.len() - no_y.len()) as i128),
            ),
            (
                "catalog_id",
                Value::Str(catalog_id(self.genes.iter().map(|g| g.gene.as_str()))),
            ),
            ("read", Value::Int(read as i128)),
            ("not_read", not_read(false)),
            ("not_read_owned", not_read(true)),
            (
                "not_on_reference",
                Value::Array(
                    self.genes
                        .iter()
                        .filter(|g| g.reading == Reading::NotOnReference)
                        .map(|g| Value::Str(g.gene.clone()))
                        .collect(),
                ),
            ),
        ];
        // Only when step 16b measured exons, so a folder from before keeps its summary.
        if let Some(n) = self.exons_checked {
            m.push(("exons_checked", Value::Int(n as i128)));
        }
        if self.on_exons {
            m.push(("on_exons", Value::Bool(true)));
        }
        // Only for a sample with no Y: the genes left out of the count.
        if !no_y.is_empty() {
            m.push(("no_y_chromosome", Value::Array(no_y)));
        }
        // Read genes of a duplication GRCh38 holds as one copy: the reads of
        // the missing copies map onto it with high mapping quality, so the
        // depth test passes them though it cannot show they were read
        // reliably. Only when there is one, so other summaries keep theirs.
        let collapsed: Vec<Value> = self
            .genes
            .iter()
            .filter(|g| {
                matches!(g.reading, Reading::Read(_))
                    && g.owner.is_none()
                    && g.reasons.iter().any(|r| r == "collapsed")
            })
            .map(|g| Value::Str(g.gene.clone()))
            .collect();
        if !collapsed.is_empty() {
            m.push(("read_collapsed", Value::Array(collapsed)));
        }
        // Apart from the hard-to-read genes, so none of these reads as one. A
        // gene that was read is named with its coding exons: a reader that
        // finds a gene in neither list knows that it was not measured.
        if let Some(panel) = &self.clinical_panel {
            let (read, unread): (Vec<&Gene>, Vec<&Gene>) = panel
                .iter()
                .partition(|g| matches!(g.reading, Reading::Read(_)));
            m.push((
                CLINICAL_PANEL,
                obj([
                    (
                        "read",
                        Value::Array(
                            read.iter()
                                .map(|g| {
                                    obj([
                                        ("gene", Value::Str(g.gene.clone())),
                                        ("exons", Value::Int(g.exons as i128)),
                                    ])
                                })
                                .collect(),
                        ),
                    ),
                    (
                        "not_read",
                        Value::Array(unread.into_iter().map(Gene::unread_row).collect()),
                    ),
                ]),
            ));
        }
        obj(m)
    }
}

/// The pseudoautosomal regions of GRCh38's chrY (assets/par_grch38.bed):
/// a gene in one is read from the X as well.
const PAR_Y: [(u64, u64); 2] = [(10_000, 2_781_479), (56_887_902, 57_217_415)];

/// Whether a catalog gene lies on chrY outside the pseudoautosomal regions.
fn y_specific(r: &CatalogRow) -> bool {
    if !matches!(r.chrom.as_str(), "chrY" | "Y") {
        return false;
    }
    let Ok(start) = r.start.parse::<u64>() else {
        return false;
    };
    !PAR_Y.iter().any(|&(a, b)| (a..b).contains(&start))
}

/// Whether the sample's sex chromosomes show no Y: somalier's chrY depth
/// (step 33) or indexcov's chrY copy number reads no copy, no measure reads
/// one, no read or declared sex is male, and at least one read sex is
/// female. indexcov's number counts only for a whole genome: a slice has
/// no chrY number to read. A female label alone is not enough, and
/// conflicting or missing evidence keeps the chrY genes counted.
pub fn no_y_chromosome(
    qc: Option<&SampleQc>,
    sex: Option<&SexCheck>,
    declared: Option<&str>,
) -> bool {
    let mut copies = Vec::new();
    let mut read_sexes = Vec::new();
    if let Some(q) = qc {
        let get = |k: &str| q.rows.get(k).and_then(|v| v.as_deref());
        // The same floor of chrX sites the karyotype reading needs.
        if let (Some(yr), Some(xs)) = (num(get("y_depth_ratio")), num(get("x_sites")))
            && yr.is_finite()
            && xs.is_finite()
            && xs > 10.0
        {
            copies.push(2.0 * yr);
        }
        read_sexes.push(get("inferred_sex").unwrap_or("unknown"));
    }
    if let Some(s) = sex {
        if s.whole_genome
            && let Ok(cn) = s.cn_chry.parse::<f64>()
            && cn.is_finite()
        {
            copies.push(cn);
        }
        read_sexes.push(s.inferred_sex);
    }
    let male = |v: &str| v.eq_ignore_ascii_case("male");
    !copies.is_empty()
        && copies.iter().all(|&c| (0.0..=KARYOTYPE_TOL).contains(&c))
        && read_sexes.iter().any(|v| v.eq_ignore_ascii_case("female"))
        && !read_sexes.iter().any(|v| male(v))
        && !declared.is_some_and(male)
}

// --- karyotype ---------------------------------------------------------------------

/// How far a copy number may sit from a whole number and still be read as it.
pub const KARYOTYPE_TOL: f64 = 0.3;
/// somalier's chrY sites with reads (`Y_n`: 7 reads or more at each) step 33
/// needs before its chrY depth is read as a copy number: more than 10, the
/// floor somalier's own sex call puts on its chrX sites. A few sites give a
/// mean depth of a few reads, too thin to tell 0 copies from 1.
pub const MIN_Y_SITES: f64 = 11.0;

/// The sex-chromosome aneuploidies named, by (chrX, chrY) copies. Any other
/// pair of whole numbers names nothing: in a run it is far more often depth
/// noise or a broken input than a karyotype.
const KARYOTYPES: [((i64, i64), &str); 9] = [
    ((1, 0), "45,X"),
    ((2, 1), "47,XXY"),
    ((1, 2), "47,XYY"),
    ((3, 0), "47,XXX"),
    ((2, 2), "48,XXYY"),
    ((3, 1), "48,XXXY"),
    ((4, 0), "48,XXXX"),
    ((4, 1), "49,XXXXY"),
    ((5, 0), "49,XXXXX"),
];

/// The karyotype two copy numbers name; `None` for 46,XX and 46,XY, for a
/// missing value, a value between whole numbers, and any other pair.
pub fn karyotype(x: Option<f64>, y: Option<f64>) -> Option<&'static str> {
    let (x, y) = (x?, y?);
    if !(-1.0 < x && x < 10.0 && -1.0 < y && y < 10.0) {
        return None;
    }
    let (rx, ry) = (x.round_ties_even(), y.round_ties_even());
    if !(og_qc::sex_infer::near(x, rx) && og_qc::sex_infer::near(y, ry)) {
        return None;
    }
    KARYOTYPES
        .iter()
        .find(|(k, _)| *k == (rx as i64, ry as i64))
        .map(|(_, n)| *n)
}

// --- sex check (step 16, indexcov) ----------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct SexCheck {
    /// `male`, `female` or `unknown`, from the chrX and chrY copy numbers
    /// (`og_qc::sex_infer`), never from goleft's own `sex` column.
    pub inferred_sex: &'static str,
    /// The BAM is a whole genome with even coverage, so an `unknown` is a
    /// finding: the copy numbers fit neither sex. When false, as for a slice
    /// or a panel, `unknown` says nothing about the person.
    pub assessed: bool,
    /// The copy numbers there are count. True for a whole genome that lacks
    /// one of the two, whose sex is then not assessed.
    pub whole_genome: bool,
    /// Why the sex reads as it does.
    pub reason: String,
    pub cn_chrx: String,
    pub cn_chry: String,
    /// Named only when the sex was assessed.
    pub karyotype: Option<&'static str>,
    /// One chrX and a chrY in part of the cells (`og_qc::sex_infer`).
    pub chry_reduced: bool,
    /// One chrX and about two chrY, called male (`og_qc::sex_infer`).
    pub chry_two: bool,
}

/// goleft's mark for a copy number it does not have.
fn not_given(cn: &str) -> bool {
    cn.trim().parse() == Ok(-9.0)
}

impl SexCheck {
    /// The last sample row of indexcov's ped file.
    pub fn read(path: &str) -> Result<SexCheck, String> {
        Self::read_sample(path, None, &mut super::text::EvidenceRows::default())
    }

    pub(super) fn read_sample(
        path: &str,
        sample: Option<&str>,
        checked: &mut super::text::EvidenceRows,
    ) -> Result<Self, String> {
        let text = std::fs::read(path).map_err(|e| os_note(&crate::os_error(&e, path)))?;
        // Plain text whatever the name, as Python's open() reads it.
        let mut lines = og_io::Lines::new(&text[..], og_io::Utf8::Replace);
        let mut rows: Vec<Vec<String>> = Vec::new();
        let mut l = String::new();
        while lines
            .read_line(&mut l)
            .map_err(|e| py_error("OSError", &e.to_string()))?
        {
            if !pycompat::num::py_strip(&l).is_empty() {
                rows.push(
                    l.trim_end_matches('\n')
                        .split('\t')
                        .map(str::to_owned)
                        .collect(),
                );
            }
        }
        let head: Vec<&str> = rows.first().map_or(Vec::new(), |h| {
            h.iter().map(|c| c.trim_start_matches('#')).collect()
        });
        if !head.contains(&"sex") || rows.len() < 2 {
            return Err(format!(
                "{} has no sex column or no sample row",
                basename(path)
            ));
        }
        let last = if let Some(sample) = sample {
            let count = head.len();
            let copy_columns = ["CNchrX", "CNchrY", "CNX", "CNY"]
                .map(|key| head.iter().position(|name| *name == key));
            let rows = checked.collect(rows.iter().skip(1), |row| {
                if row.len() != count {
                    return Err("an indexcov record has the wrong number of fields");
                }
                for column in copy_columns.into_iter().flatten() {
                    let cn = row[column].as_str();
                    if !matches!(cn, "" | "." | "NA" | "nan" | "NaN")
                        && !not_given(cn)
                        && !cn.parse::<f64>().is_ok_and(|n| n.is_finite() && n >= 0.0)
                    {
                        return Err("an indexcov record has an invalid copy number");
                    }
                }
                Ok(row)
            });
            let column = head
                .iter()
                .position(|&key| key == "sample_id")
                .ok_or("Missing sample identifier")?;
            let mut matching = rows
                .iter()
                .copied()
                .filter(|row| row.get(column).is_some_and(|id| id == sample));
            let row = matching
                .next()
                .ok_or("Sample has no copy-number measurements")?;
            if matching.next().is_some() {
                return Err("Sample has multiple copy-number measurements".into());
            }
            row
        } else {
            rows.last().expect("at least two rows")
        };
        let mut row: IndexMap<&str, &str> = IndexMap::new();
        for (k, v) in head.iter().zip(last) {
            row.insert(k, v);
        }
        let cell = |k: &str| row.get(k).copied();
        let bins = |k: &str| cell(k).and_then(|v| v.trim().parse().ok());
        // The names `og qc infer-sex` reads, so both give one sex.
        // goleft's -9 reads as `NA` from here on, so no reader takes it for a
        // count and no report shows it as one.
        let copies = |k: &str, bare: &str| match cell(k).or_else(|| cell(bare)).unwrap_or("") {
            cn if not_given(cn) => "NA",
            cn => cn,
        };
        let (cn_x, cn_y) = (copies("CNchrX", "CNX"), copies("CNchrY", "CNY"));
        let coverage = og_qc::sex_infer::Coverage {
            cn_x: cn_x.trim().to_owned(),
            cn_y: cn_y.trim().to_owned(),
            bins_in: bins("bins.in"),
            bins_out: bins("bins.out"),
            bins_lo: bins("bins.lo"),
        };
        let call = og_qc::sex_infer::call(&coverage);
        Ok(SexCheck {
            chry_reduced: og_qc::sex_infer::reduced_y(&coverage),
            chry_two: og_qc::sex_infer::two_y(&coverage),
            inferred_sex: call.sex.map_or("unknown", og_qc::sex_loss::Sex::name),
            assessed: call.assessed,
            whole_genome: og_qc::sex_infer::whole_genome(&coverage).is_ok(),
            reason: call.reason,
            cn_chrx: cn_x.to_owned(),
            cn_chry: cn_y.to_owned(),
            karyotype: call
                .assessed
                .then(|| karyotype(num(Some(cn_x)), num(Some(cn_y))))
                .flatten(),
        })
    }

    fn to_json(&self) -> Value {
        let mut o = obj([
            ("inferred_sex", Value::Str(self.inferred_sex.into())),
            ("assessed", Value::Bool(self.assessed)),
            ("reason", Value::Str(self.reason.clone())),
            ("cn_chrX", Value::Str(self.cn_chrx.clone())),
            ("cn_chrY", Value::Str(self.cn_chry.clone())),
            ("karyotype", opt_s(self.karyotype)),
        ]);
        if let Value::Object(m) = &mut o {
            for (key, on) in [
                ("chry_reduced", self.chry_reduced),
                ("chry_two", self.chry_two),
            ] {
                if on {
                    m.insert(key.into(), Value::Bool(true));
                }
            }
        }
        o
    }
}

// --- sample identity and contamination (step 33) ----------------------------------------

/// Step 33's verdict table, row by row, and the karyotype somalier's depth
/// ratios name.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleQc {
    pub rows: IndexMap<String, Option<String>>,
    pub karyotype: Option<&'static str>,
    /// The depth ratios would name a karyotype, but too few of somalier's
    /// chrY sites had reads to read chrY's copy number: nothing is named.
    pub sparse_y: bool,
}

impl SampleQc {
    pub fn read(path: &str, rows: &[DictRow]) -> Result<SampleQc, String> {
        let rows = key_values(rows);
        if !rows.contains_key("inferred_sex") {
            return Err(format!("{} has no inferred_sex row", basename(path)));
        }
        let get = |k: &str| rows.get(k).and_then(|v| v.as_deref());
        // somalier's chrX and chrY depth over the autosomal depth: one copy
        // reads 0.5. Named only from more than 10 chrX sites, the floor
        // somalier's own sex call needs; a thinner ratio is noise. And only
        // from MIN_Y_SITES of somalier's chrY sites with reads: with none,
        // chrY was not measured (a capture or a slice without them), and its
        // depth ratio of 0 is no count of copies, so a man would read 45,X;
        // with a few, the ratio is the depth of those few.
        let (xr, yr, xs, ys) = (
            num(get("x_depth_ratio")),
            num(get("y_depth_ratio")),
            num(get("x_sites")),
            num(get("y_sites")),
        );
        let pattern = match (xr, yr, xs) {
            (Some(xr), Some(yr), Some(xs)) if xs.is_finite() && xs > 10.0 => {
                karyotype(Some(2.0 * xr), Some(2.0 * yr))
            }
            _ => None,
        };
        let y_read = ys.is_some_and(|ys| ys.is_finite() && ys >= MIN_Y_SITES);
        let (karyotype, sparse_y) = match pattern {
            Some(k) if y_read => (Some(k), false),
            Some(_) => (None, true),
            None => (None, false),
        };
        Ok(SampleQc {
            rows,
            karyotype,
            sparse_y,
        })
    }

    /// The table's `declared_sex` row.
    pub fn declared_sex(&self) -> Option<&str> {
        self.rows.get("declared_sex").and_then(|v| v.as_deref())
    }

    fn to_json(&self) -> Value {
        let mut m = kv_json(&self.rows);
        m.insert("karyotype".into(), opt_s(self.karyotype));
        if self.sparse_y {
            m.insert("karyotype_sparse_y".into(), Value::Bool(true));
        }
        Value::Object(m)
    }
}

// --- mosaic loss of chrY or of one chrX (step 33, og qc sex-loss) -------------------------

pub const MOSAIC_CALLS: [&str; 8] = [
    "detected",
    "not_detected",
    "gain",
    "imbalance",
    "inconclusive",
    "regional",
    "extent_unresolved",
    "not_estimated",
];
pub const MOSAIC_NUMBERS: [&str; 9] = [
    "depth_ratio",
    "depth_ratio_expected",
    "loss_depth",
    "loss_depth_low",
    "loss_depth_high",
    "loss_af",
    "loss_af_low",
    "loss_af_high",
    "floor",
];

/// The `mosaic_*` rows of the step 33 table, without the prefix.
#[derive(Debug, Clone, PartialEq)]
pub struct Mosaic {
    /// Every row as written, in table order.
    pub rows: IndexMap<String, String>,
    /// The numbers, finite or `None`, in [`MOSAIC_NUMBERS`] order.
    pub numbers: [Option<f64>; 9],
    pub x_het_sites: Option<i128>,
}

impl Mosaic {
    /// `None` for a table written before the estimate existed.
    pub fn read(path: &str, rows: &[DictRow]) -> Result<Option<Mosaic>, String> {
        let mut m = IndexMap::new();
        for r in rows {
            if let Some(Some(k)) = r.get("key")
                && let Some(rest) = k.strip_prefix("mosaic_")
            {
                m.insert(
                    rest.to_owned(),
                    r.get("value").flatten().unwrap_or("").to_owned(),
                );
            }
        }
        if m.is_empty() {
            return Ok(None);
        }
        if !m
            .get("call")
            .is_some_and(|c| MOSAIC_CALLS.contains(&c.as_str()))
        {
            return Err(format!(
                "{} has no mosaic_call row ({})",
                basename(path),
                MOSAIC_CALLS.join(", ")
            ));
        }
        let numbers =
            MOSAIC_NUMBERS.map(|k| num(m.get(k).map(String::as_str)).filter(|v| v.is_finite()));
        let x_het_sites = match m.get("x_het_sites") {
            Some(v) if pycompat::text::isdigit(v) => {
                Some(int(v).map_err(|e| py_error("ValueError", &e))?)
            }
            _ => None,
        };
        Ok(Some(Mosaic {
            rows: m,
            numbers,
            x_het_sites,
        }))
    }

    fn to_json(&self) -> Value {
        let mut m: IndexMap<String, Value> = self
            .rows
            .iter()
            .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
            .collect();
        for (k, v) in MOSAIC_NUMBERS.iter().zip(self.numbers) {
            m.insert((*k).to_owned(), opt_float(v));
        }
        m.insert(
            "x_het_sites".into(),
            self.x_het_sites.map_or(Value::Null, Value::Int),
        );
        Value::Object(m)
    }
}

// --- read count (step 02) ----------------------------------------------------------------

pub const READ_COUNTS: [&str; 3] = ["input_reads", "primary_records", "missing_reads"];

/// Step 02's read count: the reads that went into the aligner and the
/// primary records of the BAM it wrote.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadCount {
    pub rows: IndexMap<String, Option<String>>,
    /// [`READ_COUNTS`] in order.
    pub counts: [i128; 3],
}

impl ReadCount {
    pub fn read(path: &str) -> Result<ReadCount, String> {
        let rows = key_values(&read_tsv(path)?);
        let mut counts = [0; 3];
        for (i, k) in READ_COUNTS.iter().enumerate() {
            let v = rows.get(*k).and_then(|v| v.as_deref()).unwrap_or("");
            let digits = v.strip_prefix('-').unwrap_or(v);
            if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
                return Err(format!("{} has no whole number for {k}", basename(path)));
            }
            counts[i] = int(v).map_err(|e| py_error("ValueError", &e))?;
        }
        let check = rows.get("read_count_check").and_then(|v| v.as_deref());
        if !matches!(check, Some("ok" | "mismatch")) {
            return Err(format!(
                "{} has no read_count_check row (ok or mismatch)",
                basename(path)
            ));
        }
        Ok(ReadCount { rows, counts })
    }

    fn to_json(&self) -> Value {
        let mut m = kv_json(&self.rows);
        for (k, v) in READ_COUNTS.iter().zip(self.counts) {
            m.insert((*k).to_owned(), Value::Int(v));
        }
        Value::Object(m)
    }
}

// --- variant counts (step 03) --------------------------------------------------------------

/// What wrote the sample VCF the variants card counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum VcfSource {
    /// This pipeline's own calls (step 03, DeepVariant).
    #[default]
    Calls,
    /// A genotyping chip's probes, converted by `chip-to-vcf.sh`: every probe
    /// is a record, most of them matching the reference.
    Array,
    /// A VCF the run started from, or one whose header names another
    /// caller: the vendor's calls, not this pipeline's.
    VendorVcf,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Variants {
    pub total: u64,
    pub pass: u64,
    pub snps: u64,
    pub indels: u64,
    pub source: VcfSource,
    /// Records whose genotype holds an allele other than the reference (or,
    /// without a GT, a real ALT allele): hom-ref probes and no-calls are not.
    pub variant_genotypes: u64,
    /// Whether any record has a FILTER other than `.`: a file nobody
    /// filtered has no PASS count to show.
    pub filtered: bool,
    /// The header names DeepVariant.
    deepvariant: bool,
    /// The header names another caller.
    other_caller: bool,
    /// PASS records whose genotype (the first sample's GT) carries an ALT
    /// allele: the variants the sample has. RefCall (0/0) and filtered
    /// records count in `total`, `snps` and `indels`, never here.
    pub pass_alt_gt: u64,
    /// Whether any record had a GT to read: without one (a sites-only VCF)
    /// `pass_alt_gt` is not counted.
    pub has_gt: bool,
}

impl Variants {
    /// One pass over the sample VCF, BGZF inflated on many cores. A record
    /// counts with seven cells or more; an ALT of `.`, `*` or `<NON_REF>`
    /// is no allele; a record is a SNP when one ALT and the REF are one
    /// base each, an indel when one ALT that is no symbolic allele differs
    /// in length from the REF, whatever its FILTER and genotype. Lengths are
    /// in characters, as Python's are.
    ///
    /// `vcf_input` is the run manifest's `run input vcf` row: the run
    /// started from this VCF. A chip-to-vcf header makes it an array. A
    /// header that names DeepVariant keeps it DeepVariant's calls, even as
    /// an input (run-all.sh's INPUT=auto reruns from the VCF step 03
    /// published); otherwise a run started from a VCF, or a header that
    /// names another caller, makes it a vendor VCF.
    pub fn read(path: &str, vcf_input: bool) -> Result<Variants, String> {
        let fail = |e: std::io::Error| format!("{}: {}", basename(path), gzip_message(&e));
        let mut r = og_io::bgzf::open(path, og_io::bgzf::workers()).map_err(fail)?;
        let mut v = Variants::default();
        let mut buf = Vec::with_capacity(1 << 16);
        loop {
            buf.clear();
            if r.read_until(b'\n', &mut buf).map_err(fail)? == 0 {
                break;
            }
            let line = buf.strip_suffix(b"\n").unwrap_or(&buf);
            if memchr::memchr(b'\r', line).is_none() {
                v.record(line);
            } else {
                // Universal newlines: \r\n and a lone \r end a line too.
                let line = line.strip_suffix(b"\r").unwrap_or(line);
                line.split(|&c| c == b'\r').for_each(|l| v.record(l));
            }
        }
        if v.source != VcfSource::Array && !v.deepvariant && (vcf_input || v.other_caller) {
            v.source = VcfSource::VendorVcf;
        }
        Ok(v)
    }

    /// A `##` header line: the chip-to-vcf mark, and the callers it names
    /// (as `scripts/lib/input-validation.sh` reads them, plus DRAGEN).
    fn header(&mut self, line: &[u8]) {
        let l = String::from_utf8_lossy(line);
        if og_clinvar::array_source(&l) {
            self.source = VcfSource::Array;
        }
        let l = l.to_ascii_lowercase();
        let source_is = |name: &str| {
            l.strip_prefix("##source=")
                .map(|s| s.trim_start_matches('"'))
                .and_then(|s| s.strip_prefix(name))
                .is_some_and(|rest| !rest.starts_with(|c: char| c.is_ascii_lowercase()))
        };
        if l.starts_with("##deepvariant_version=") || source_is("deepvariant") {
            self.deepvariant = true;
        }
        if l.starts_with("##clair3_version=")
            || source_is("clair3")
            || l.starts_with("##gatkcommandline=<id=haplotypecaller,")
            || source_is("haplotypecaller")
            || l.starts_with("##dragencommandline=")
            || l.starts_with("##dragenversion=")
        {
            self.other_caller = true;
        }
    }

    fn record(&mut self, line: &[u8]) {
        if line.starts_with(b"##") {
            self.header(line);
            return;
        }
        if line.first() == Some(&b'#') {
            return;
        }
        let mut cells = line.splitn(8, |&c| c == b'\t');
        let (Some(_), Some(_), Some(_), Some(reference), Some(alt), Some(_), Some(filter)) = (
            cells.next(),
            cells.next(),
            cells.next(),
            cells.next(),
            cells.next(),
            cells.next(),
            cells.next(),
        ) else {
            return;
        };
        // The seventh cell ends at the next tab, which splitn left in the rest.
        let mut rest = filter.split(|&c| c == b'\t');
        let filter = rest.next().unwrap_or(filter);
        self.total += 1;
        if !matches!(filter, b"." | b"") {
            self.filtered = true;
        }
        // INFO, FORMAT and the sample's cell, in what splitn left after FILTER.
        let mut tail = cells
            .next()
            .into_iter()
            .flat_map(|t| t.split(|&c| c == b'\t'));
        let (format, sample) = (tail.nth(1), tail.next());
        let gt = format
            .filter(|f| f.split(|&c| c == b':').next() == Some(b"GT"))
            .and(sample)
            .map(|s| s.split(|&c| c == b':').next().unwrap_or(s));
        self.has_gt |= gt.is_some();
        if filter == b"PASS" {
            self.pass += 1;
            let alt_allele = |a: &[u8]| !a.is_empty() && a != b"." && a.iter().any(|&c| c != b'0');
            if gt.is_some_and(|g| g.split(|&c| c == b'/' || c == b'|').any(alt_allele)) {
                self.pass_alt_gt += 1;
            }
        }
        let non_ref = match gt {
            Some(gt) => gt
                .split(|&c| c == b'/' || c == b'|')
                .any(|a| !matches!(a, b"0" | b"." | b"")),
            None => alt
                .split(|&c| c == b',')
                .any(|a| !matches!(a, b"." | b"*" | b"<NON_REF>" | b"<*>")),
        };
        self.variant_genotypes += u64::from(non_ref);
        let ref_len = chars(reference);
        let (mut snp, mut indel) = (false, false);
        for a in alt.split(|&c| c == b',') {
            if matches!(a, b"." | b"*" | b"<NON_REF>") {
                continue;
            }
            let n = chars(a);
            snp |= n == 1 && ref_len == 1;
            indel |= n != ref_len && a.first() != Some(&b'<');
        }
        self.snps += u64::from(snp);
        self.indels += u64::from(indel);
    }

    /// This pipeline's own calls keep the four counts; an array or a vendor
    /// VCF adds its source, its non-reference genotypes and whether any
    /// record was filtered.
    fn to_json(self) -> Value {
        let mut m = IndexMap::new();
        for (k, v) in [
            ("total", self.total),
            ("pass", self.pass),
            ("snps", self.snps),
            ("indels", self.indels),
        ] {
            m.insert(k.to_owned(), Value::Int(v.into()));
        }
        m.insert(
            "pass_alt_gt".into(),
            if self.has_gt {
                Value::Int(self.pass_alt_gt.into())
            } else {
                Value::Null
            },
        );
        let source = match self.source {
            VcfSource::Calls => return Value::Object(m),
            VcfSource::Array => "array",
            VcfSource::VendorVcf => "vendor_vcf",
        };
        m.insert("source".into(), Value::Str(source.into()));
        m.insert(
            "variant_genotypes".into(),
            Value::Int(self.variant_genotypes.into()),
        );
        m.insert("filtered".into(), Value::Bool(self.filtered));
        Value::Object(m)
    }
}

/// The length Python's `len()` gives a cell read with `errors="replace"`.
fn chars(b: &[u8]) -> usize {
    if b.is_ascii() {
        b.len()
    } else {
        String::from_utf8_lossy(b).chars().count()
    }
}

/// What Python's gzip says for the same fault, where the two are the same
/// fault; otherwise the reader's own words.
pub(crate) fn gzip_message(e: &std::io::Error) -> String {
    if e.kind() == std::io::ErrorKind::UnexpectedEof {
        super::text::GZ_EOF.to_owned()
    } else {
        e.to_string()
    }
}
