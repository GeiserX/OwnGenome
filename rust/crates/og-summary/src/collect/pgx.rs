//! The pharmacogenomics sections: PharmCAT (step 07), the CPIC table (step
//! 27), pypgx (step 32) and Cyrius (step 21), and the summary's `cyp2d6`
//! block, which sets the three CYP2D6 callers side by side by step 36's
//! rule (`og_steps::pgx_rules`).

use super::clinvar::opt_int;
use super::model::{Section, State, obj, opt_s};
use super::scan::FolderIndex;
use super::sections::Data;
use super::text::{self, cell, stripped};
use indexmap::IndexMap;
pub use og_clinvar::{ARRAY_REVIEW, UNKNOWN_SOURCE_REVIEW, call_source_review};
pub use og_steps::pgx_rules::{CYP2D6_GT_DOSAGE_OK, CYP2D6_GT_PRESENT, CYP2D6_GT_VERIFIED};
use og_steps::pgx_rules::{
    CYRIUS_NOT_INSTALLED, Columns, GeneRows, depth_check_table, gene_depth_verdicts, gene_name,
    is_cyp2d6_call, is_gene_call, pypgx_columns, pypgx_gene_rows, pypgx_status_counts,
    pypgx_uncalled_status, same_diplotype,
};
use og_steps::pypgx_summary::{DEPTH_STATUS, LONG_READ, LOW_GQ, NOT_CALLABLE, cyp2d6_phenotype};
use pycompat::csv::DictRow;
use pycompat::json::Value;
use pycompat::text::{lower, strip, upper};
use std::collections::HashSet;
use std::fs::{self, File, Metadata};
use std::io::{self, Read};
use std::os::unix::fs::MetadataExt;

/// The label of pypgx's CYP2D6 call when it is the only usable one.
pub const PROBABLE: &str = "probable (one caller: pypgx)";
/// The rows of the CYP2D6 depth check the reports show.
pub const DEPTH_CHECK_KEYS: [&str; 9] = [
    "status",
    "gene_depth_all",
    "gene_depth_mapq1",
    "flank_depth_all",
    "flank_depth_mapq1",
    "gene_mapq1_share",
    "gene_mapq20_share",
    "body_mapq1_share",
    "body_mapq20_share",
];

fn rows_or_note(path: &str) -> Result<Vec<DictRow>, String> {
    text::rows(path).map_err(|e| e.note())
}

/// `row.get(key, "")`: `""` without the column, `None` for a short row.
fn get_default(r: &DictRow, key: &str) -> Value {
    match r.get(key) {
        None => Value::Str(String::new()),
        Some(v) => opt_s(v),
    }
}

/// Identity and timestamps of the file that supplied an output. Comparing
/// both timestamps, size, and inode catches edits and atomic replacements.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct PgxFileStamp {
    identity: (u64, u64),
    size: u64,
    modified: (i64, i64),
    changed: (i64, i64),
}

impl PgxFileStamp {
    pub(super) fn from_metadata(meta: &Metadata) -> Self {
        Self {
            identity: (meta.dev(), meta.ino()),
            size: meta.len(),
            modified: (meta.mtime(), meta.mtime_nsec()),
            changed: (meta.ctime(), meta.ctime_nsec()),
        }
    }

    pub(super) fn mtime_ns(self) -> i128 {
        i128::from(self.modified.0) * 1_000_000_000 + i128::from(self.modified.1)
    }

    pub(super) fn mtime(self) -> f64 {
        pycompat::mtime::from_parts(self.modified.0, self.modified.1)
    }
}

fn read_stamped<T>(
    path: &str,
    io_note: impl Fn(&io::Error) -> String,
    read: impl FnOnce(&File, PgxFileStamp) -> Result<T, String>,
) -> Result<(T, PgxFileStamp), String> {
    let file = File::open(path).map_err(|e| io_note(&e))?;
    let stamp = || {
        file.metadata()
            .map(|m| PgxFileStamp::from_metadata(&m))
            .map_err(|e| io_note(&e))
    };
    let before = stamp()?;
    let data = read(&file, before)?;
    if stamp()? != before {
        return Err(format!(
            "{} changed while it was being read. Try again.",
            crate::basename(path)
        ));
    }
    Ok((data, before))
}

fn text_open_note(path: &str, error: &io::Error) -> String {
    text::ReadError::Os(crate::os_error(error, path)).note()
}

fn text_reader(path: &str, file: &File) -> Result<Box<dyn io::BufRead>, String> {
    file.try_clone()
        .and_then(og_io::reader)
        .map_err(|e| text_open_note(path, &e))
}

fn rows_from_file(path: &str, file: &File) -> Result<Vec<DictRow>, String> {
    text::rows_from(text_reader(path, file)?).map_err(|e| e.note())
}

fn text_reader_bytes(path: &str, bytes: &[u8]) -> Result<Box<dyn io::BufRead>, String> {
    og_io::reader(io::Cursor::new(bytes.to_vec())).map_err(|e| text_open_note(path, &e))
}

fn rows_from_bytes(path: &str, bytes: &[u8]) -> Result<Vec<DictRow>, String> {
    text::rows_from(text_reader_bytes(path, bytes)?).map_err(|e| e.note())
}

pub(super) fn read_pharmcat_report(path: &str) -> Result<(Vec<u8>, PgxFileStamp), String> {
    let io_note =
        |e: &io::Error| format!("{}: {}", crate::basename(path), crate::os_error(e, path));
    read_stamped(path, io_note, |mut file, _| {
        let mut raw = Vec::new();
        file.read_to_end(&mut raw).map_err(|e| io_note(&e))?;
        Ok(raw)
    })
}

// --- PharmCAT ------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct PharmCat {
    pub version: String,
    pub html_report: bool,
    /// What to say about the calls the report was made from (`og_pgx::origin`).
    pub origin: Option<&'static str>,
    /// True when the selected report JSON passed strict layout-aware validation.
    pub undocumented_checked: bool,
    /// True when at least one gene in the report was flagged undocumented.
    pub undocumented_held: bool,
    /// Canonical genes flagged undocumented in the report (empty when none).
    pub undocumented_genes: Vec<String>,
    /// Verified SHA-256 of the paired same-invocation HTML report (only when
    /// `undocumented_checked && !undocumented_held` and `.report.pair.tsv` matches).
    pub html_report_sha256: Option<String>,
}

/// `json.load` of a file opened as text: universal newlines, and Python's
/// `JSONDecodeError` text (`MSG: line L column C (char N)`, in code points).
fn json_load(raw: &str) -> Result<Value, String> {
    let text = raw.replace("\r\n", "\n").replace('\r', "\n");
    if text.starts_with('\u{feff}') {
        return Err(
            "Unexpected UTF-8 BOM (decode using utf-8-sig): line 1 column 1 (char 0)".into(),
        );
    }
    pycompat::json::loads(&text).map_err(|e| match e {
        pycompat::json::JsonError::Decode(what, at) => {
            let before = &text[..at.min(text.len())];
            let pos = before.chars().count();
            let line = before.matches('\n').count() + 1;
            let col = match before.rfind('\n') {
                Some(i) => before[i + 1..].chars().count() + 1,
                None => pos + 1,
            };
            format!("{what}: line {line} column {col} (char {pos})")
        }
        other => other.to_string(),
    })
}

impl PharmCat {
    pub fn read(path: &str) -> Result<PharmCat, String> {
        let (raw, _) = read_pharmcat_report(path)?;
        Self::from_bytes(path, raw)
    }

    pub(super) fn from_bytes(path: &str, raw: Vec<u8>) -> Result<PharmCat, String> {
        let body = String::from_utf8(raw)
            .map_err(|e| format!("{}: 'utf-8' codec can't decode: {e}", crate::basename(path)))?;
        let data = json_load(&body).map_err(|e| format!("{}: {e}", crate::basename(path)))?;
        let version = match &data {
            Value::Object(m) => match m.get("pharmcatVersion") {
                None => String::new(),
                Some(v) => pycompat::value::py_str(v).map_err(|e| e.to_string())?,
            },
            _ => String::new(),
        };
        let validation = og_pgx::report::validate_pharmcat_report(&data);
        let (undocumented_checked, undocumented_held, undocumented_genes) = match validation {
            Ok(v) => {
                let held = !v.undocumented_genes.is_empty();
                (true, held, v.undocumented_genes)
            }
            Err(_) => (false, false, Vec::new()),
        };
        Ok(PharmCat {
            version,
            html_report: false,
            origin: None,
            undocumented_checked,
            undocumented_held,
            undocumented_genes,
            html_report_sha256: None,
        })
    }

    pub fn to_json(&self) -> Value {
        let mut fields = vec![
            ("version", Value::Str(self.version.clone())),
            ("html_report", Value::Bool(self.html_report)),
        ];
        if let Some(origin) = self.origin {
            fields.push(("origin", Value::Str(origin.to_owned())));
        }
        fields.push((
            "undocumented_checked",
            Value::Bool(self.undocumented_checked),
        ));
        if self.undocumented_checked {
            fields.push(("undocumented_held", Value::Bool(self.undocumented_held)));
            if !self.undocumented_genes.is_empty() {
                fields.push((
                    "undocumented_genes",
                    Value::Array(
                        self.undocumented_genes
                            .iter()
                            .cloned()
                            .map(Value::Str)
                            .collect(),
                    ),
                ));
            }
        }
        if let Some(sha) = &self.html_report_sha256 {
            fields.push(("html_report_sha256", Value::Str(sha.clone())));
        }
        obj(fields)
    }
}

// --- CPIC ----------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct CpicGene {
    pub gene: Value,
    pub diplotype: Value,
    pub phenotype: Value,
    pub status: Value,
    /// Step 27's `Call_source`: `genotyping array`, `unknown`, or empty for
    /// an input VCF not marked as array data.
    pub call_source: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Cpic {
    pub genes: Vec<CpicGene>,
    pub parse_failed: bool,
    pub warnings: Vec<String>,
    pub undocumented_checked: bool,
    pub undocumented_held: bool,
    pub recommendations_sha256: Option<String>,
}

pub(super) type CpicExactRead = (Cpic, PgxFileStamp, Vec<u8>, Option<Vec<u8>>);

impl Cpic {
    /// `sec_cpic`: the phenotype table and, beside it, the recommendation
    /// text's parse failure and warnings.
    pub fn read(path: &str, s: &str) -> Result<Cpic, String> {
        let rows = rows_or_note(path)?;
        let rec = Self::recommendations_path(path, s);
        let lines = if crate::is_file(&rec) {
            text::lines(&rec).map_err(|e| e.note())?
        } else {
            Vec::new()
        };
        Ok(Self::from_outputs(&rows, &lines))
    }

    fn recommendations_path(path: &str, s: &str) -> String {
        crate::join(
            text::dirname(path),
            &format!("{s}_cpic_recommendations.txt"),
        )
    }

    /// Reads `phenotypes.tsv` and `cpic_recommendations.txt` once as exact bytes
    /// through `index.open` so step-27 proof verification hashes the exact bytes
    /// parsed. Returns `(cpic, stamp, pheno_bytes, rec_bytes_opt)`.
    pub(super) fn read_with_index(
        path: &str,
        s: &str,
        index: &FolderIndex,
        report_mtime: Option<i128>,
    ) -> Result<CpicExactRead, String> {
        use std::io::Read as _;
        let check = |stamp: PgxFileStamp| {
            if report_mtime.is_some_and(|report| stamp.mtime_ns() < report) {
                Err(
                    "CPIC output predates the selected PharmCAT report. Run step 27 again."
                        .to_owned(),
                )
            } else {
                Ok(())
            }
        };
        let mut pfile = index.open(path)?;
        let pmeta = pfile.metadata().map_err(|e| crate::os_error(&e, path))?;
        let stamp = PgxFileStamp::from_metadata(&pmeta);
        check(stamp)?;
        let mut pheno_bytes = Vec::new();
        pfile
            .read_to_end(&mut pheno_bytes)
            .map_err(|e| crate::os_error(&e, path))?;
        let rows = rows_from_bytes(path, &pheno_bytes)?;

        let rec = Self::recommendations_path(path, s);
        let (lines, rec_bytes) = if index.is_file(&rec) {
            let mut rfile = index.open(&rec)?;
            let rmeta = rfile.metadata().map_err(|e| crate::os_error(&e, &rec))?;
            check(PgxFileStamp::from_metadata(&rmeta))?;
            let mut bytes = Vec::new();
            rfile
                .read_to_end(&mut bytes)
                .map_err(|e| crate::os_error(&e, &rec))?;
            let lines = text::lines_from(text_reader_bytes(&rec, &bytes)?).map_err(|e| e.note())?;
            (lines, Some(bytes))
        } else {
            (Vec::new(), None)
        };
        Ok((
            Self::from_outputs(&rows, &lines),
            stamp,
            pheno_bytes,
            rec_bytes,
        ))
    }

    /// Extracts the verified in-memory `UGT1A1` row for the repeat post pass
    /// (`None` when unverified or absent).
    pub(super) fn verified_ugt1a1(&self) -> Option<super::group_c::CpicUgt1a1> {
        if !self.undocumented_checked {
            return None;
        }
        let row = self
            .genes
            .iter()
            .find(|g| matches!(&g.gene, Value::Str(name) if name.eq_ignore_ascii_case("UGT1A1")))?;
        let diplotype = match &row.diplotype {
            Value::Str(s) => s.clone(),
            _ => String::new(),
        };
        let phenotype = match &row.phenotype {
            Value::Str(s) => s.as_str(),
            _ => "",
        };
        let status = match &row.status {
            Value::Str(s) => s.clone(),
            _ => String::new(),
        };
        let incomplete =
            status == "incomplete" || phenotype.contains(" [incomplete: positions not read: ");
        let undocumented = phenotype.starts_with(og_pgx::report::UNDOCUMENTED_HOLD_PREFIX);
        Some(super::group_c::CpicUgt1a1 {
            diplotype,
            status,
            incomplete,
            undocumented,
            call_source: row.call_source.clone(),
        })
    }

    fn from_outputs(rows: &[DictRow], recommendations: &[String]) -> Cpic {
        let genes: Vec<CpicGene> = rows
            .iter()
            .map(|r| CpicGene {
                gene: get_default(r, "Gene"),
                diplotype: get_default(r, "Diplotype"),
                phenotype: get_default(r, "Phenotype"),
                status: get_default(r, "Status"),
                // Normalize Call_source so free text in the TSV is never
                // copied verbatim into summary.json; an outside call (from a
                // BAM caller) is unmarked; an empty or unrecognized cell in a
                // table with the column reads as unknown.
                call_source: match r.get("Call_source") {
                    None => String::new(),
                    Some(v) => match v.map(str::trim) {
                        Some(og_clinvar::ARRAY_CALL_SOURCE) => {
                            og_clinvar::ARRAY_CALL_SOURCE.to_owned()
                        }
                        Some(og_clinvar::OUTSIDE_CALL_SOURCE) => String::new(),
                        _ => og_clinvar::UNKNOWN_CALL_SOURCE.to_owned(),
                    },
                },
            })
            .collect();
        let (mut warnings, mut failed) = (Vec::<String>::new(), false);
        // Step 27 writes the drug a warning concerns on the lines indented
        // below it: they belong to that warning.
        let mut open: Option<usize> = None;
        for line in recommendations {
            if line.contains("PARSING FAILED") {
                failed = true;
            }
            let t = strip(line, None);
            let indent = line.len() - line.trim_start().len();
            if let Some(w) = t.strip_prefix("WARNING:") {
                warnings.push(strip(w, None).to_owned());
                open = Some(indent);
            } else if let (Some(at), Some(last)) = (open, warnings.last_mut())
                && !t.is_empty()
                && indent > at
            {
                last.push(' ');
                last.push_str(t);
            } else {
                open = None;
            }
        }
        let parse_failed = failed || genes.is_empty();
        Cpic {
            genes,
            parse_failed,
            warnings,
            undocumented_checked: false,
            undocumented_held: false,
            recommendations_sha256: None,
        }
    }

    fn count(&self, status: &str) -> Value {
        Value::Int(
            self.genes
                .iter()
                .filter(|g| matches!(&g.status, Value::Str(s) if s == status))
                .count() as i128,
        )
    }

    /// The CYP2D6 row, if the table has one.
    pub fn cyp2d6(&self) -> Option<&CpicGene> {
        self.genes
            .iter()
            .find(|g| matches!(&g.gene, Value::Str(s) if s == "CYP2D6"))
    }

    pub fn to_json(&self) -> Value {
        let mut pairs = vec![
            (
                "genes",
                Value::Array(
                    self.genes
                        .iter()
                        .map(|g| {
                            let mut row = vec![
                                ("gene", g.gene.clone()),
                                ("diplotype", g.diplotype.clone()),
                                ("phenotype", g.phenotype.clone()),
                                ("status", g.status.clone()),
                            ];
                            // Written only for array or unknown-source
                            // input, so other summaries stay as they were.
                            if !g.call_source.is_empty() {
                                row.push(("call_source", Value::Str(g.call_source.clone())));
                            }
                            obj(row)
                        })
                        .collect(),
                ),
            ),
            ("non_normal", self.count("non-normal")),
            ("ambiguous", self.count("ambiguous")),
            ("not_called", self.count("not called")),
            ("unclassified", self.count("unclassified")),
        ];
        // The genes whose call rests on positions PharmCAT never read
        // (step 27's `incomplete`). Written only when there is one, so a
        // summary without such a gene stays as it was; a reader takes a
        // missing count as 0.
        let incomplete = self.count("incomplete");
        if incomplete != Value::Int(0) {
            pairs.push(("incomplete", incomplete));
        }
        pairs.extend([
            ("parse_failed", Value::Bool(self.parse_failed)),
            (
                "warnings",
                Value::Array(self.warnings.iter().cloned().map(Value::Str).collect()),
            ),
        ]);
        if self.undocumented_checked {
            pairs.push(("undocumented_checked", Value::Bool(true)));
            pairs.push(("undocumented_held", Value::Bool(self.undocumented_held)));
            if let Some(sha) = &self.recommendations_sha256 {
                pairs.push(("recommendations_sha256", Value::Str(sha.clone())));
            }
        }
        obj(pairs)
    }
}

// --- pypgx ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct Pypgx {
    pub genes_total: usize,
    pub genes_called: usize,
    pub cyp2d6: String,
    /// Gene (as JSON's key text) to the copy-number call or why none.
    pub cnv_call: IndexMap<String, String>,
    pub not_callable: Vec<Value>,
    pub low_gq: Vec<Value>,
    /// phenotype, defining_filter, quality of the CYP2D6 row.
    pub cyp2d6_evidence: Option<[String; 4]>,
    pub depth_check: Option<IndexMap<String, String>>,
    /// Gene to the status of its depth check (`og pgx pypgx-depth`), for
    /// the BAM genes but CYP2D6.
    pub gene_depth_check: Option<IndexMap<String, String>>,
    /// conflicts, one_tool_only, concordant.
    pub comparison: Option<[usize; 3]>,
    pub(super) unresolved_comparisons: usize,
    /// gene, PharmCAT's and pypgx's diplotype of each conflict, and whether
    /// both phenotypes are normal without a copy-number change.
    pub conflict_genes: Vec<([String; 3], bool)>,
}

/// A copy-number cell with a call in it: not empty, not `N/A ...`.
fn has_cnv(v: &str) -> bool {
    !matches!(v, "" | ".") && !v.starts_with("N/A")
}

/// The genes step 32's summary holds a result for: a diplotype that is a
/// call, or a copy-number call. A gene pypgx failed on, cannot call on this
/// reference, or whose depth check failed has none.
pub(super) fn pypgx_called_genes(path: &str) -> Result<HashSet<String>, String> {
    let sample = crate::basename(path).trim_end_matches("_pypgx_summary.tsv");
    let (_, called) =
        Pypgx::from_rows(path, sample, &FolderIndex::default(), &rows_or_note(path)?)?;
    Ok(called)
}

/// Whether the gene depth check is the one the summary was written from.
/// `og pgx pypgx-summary` keeps a BAM gene's row (CYP2D6, failed and
/// not-callable genes aside) only when the check says `ok`, and makes it
/// `no call (depth check)` otherwise. The file name binds the check to the
/// sample, not to the run, so a check whose verdicts disagree with the rows
/// is left from another run and attests nothing.
fn depth_check_matches(
    check: &IndexMap<String, String>,
    columns: &Columns,
    rows: &[DictRow],
) -> bool {
    rows.iter().all(|r| {
        // The gene under its one name, as the check files it.
        let (gene, status) = (
            gene_name(columns.cell(r, "Gene")),
            columns.cell(r, "Status"),
        );
        if upper(columns.cell(r, "Source")) != "BAM"
            || gene == "CYP2D6"
            || status == NOT_CALLABLE
            || lower(status) == "failed"
        {
            return true;
        }
        check.get(&gene).is_some_and(|v| v == "ok") == (status != DEPTH_STATUS)
    })
}

/// What the summary says of the copy number of a gene whose kept row the
/// gene depth check beside it does not confirm ([`kept_without_ok`]).
const DEPTH_CHECK_UNCONFIRMED: &str = "not called: its depth check does not confirm the call";

/// Whether `r` is a row that step 32 kept (it is not `no call (depth
/// check)`) of a gene whose depth check, in the file beside the summary,
/// does not say `ok`: it gives the gene another status, statuses that
/// differ, a damaged row, or no row. Step 32 keeps such a row only after
/// an `ok`, so the row and the file are not of one run, and nothing
/// attests the row's call. The rows of [`depth_check_matches`] are the
/// rows this is asked of.
fn kept_without_ok(check: &IndexMap<String, String>, columns: &Columns, r: &DictRow) -> bool {
    let (gene, status) = (
        gene_name(columns.cell(r, "Gene")),
        columns.cell(r, "Status"),
    );
    upper(columns.cell(r, "Source")) == "BAM"
        && gene != "CYP2D6"
        && status != NOT_CALLABLE
        && lower(status) != "failed"
        && status != DEPTH_STATUS
        && check.get(&gene).is_none_or(|v| v != "ok")
}

/// A JSON object key from a cell that may be `None` (`json.dumps` writes `null`).
fn key_text(v: Option<&str>) -> String {
    v.unwrap_or("null").to_owned()
}

impl Pypgx {
    pub fn read(path: &str, s: &str) -> Result<Pypgx, String> {
        let index = FolderIndex::default();
        let (mut data, _) = Self::from_rows(path, s, &index, &rows_or_note(path)?)?;
        let comp = Self::comparison_path(path, s);
        if index.is_file(&comp) {
            data.count_comparison(&rows_or_note(&comp)?);
        }
        Ok(data)
    }

    fn comparison_path(path: &str, s: &str) -> String {
        crate::join(text::dirname(path), &format!("{s}_pharmcat_comparison.tsv"))
    }

    pub(super) fn read_with_index(
        path: &str,
        s: &str,
        index: &FolderIndex,
        report_mtime: Option<i128>,
    ) -> Result<(Pypgx, PgxFileStamp, Option<Vec<u8>>), String> {
        let (rows, pypgx_stamp) = read_stamped(
            path,
            |e| text_open_note(path, e),
            |file, _| rows_from_file(path, file),
        )?;
        let (mut data, _) = Self::from_rows(path, s, index, &rows)?;
        let comp = Self::comparison_path(path, s);
        let mut comp_bytes: Option<Vec<u8>> = None;
        if let Some(report) = report_mtime
            && index.is_file(&comp)
        {
            use std::io::Read as _;
            let minimum = report.max(pypgx_stamp.mtime_ns());
            // The comparison is optional. A stale or unreadable copy
            // cannot establish agreement and does not hide step 32 itself.
            if let Ok(mut file) = index.open(&comp)
                && let Ok(meta) = file.metadata()
            {
                let stamp = PgxFileStamp::from_metadata(&meta);
                if stamp.mtime_ns() < minimum {
                    // Comparison predates either the selected PharmCAT report or PyPGx.
                } else {
                    let mut bytes = Vec::new();
                    if file.read_to_end(&mut bytes).is_ok()
                        && let Ok(rows) = rows_from_bytes(&comp, &bytes)
                        && fs::metadata(path)
                            .is_ok_and(|meta| PgxFileStamp::from_metadata(&meta) == pypgx_stamp)
                    {
                        data.count_comparison(&rows);
                        comp_bytes = Some(bytes);
                    }
                }
            }
        }
        Ok((data, pypgx_stamp, comp_bytes))
    }

    fn count_comparison(&mut self, rows: &[DictRow]) {
        let (mut conflicts, mut one_tool, mut concordant, mut unresolved) = (0, 0, 0, 0);
        self.conflict_genes.clear();
        for row in rows {
            match cell(row, "Match") {
                Some("No") => {
                    conflicts += 1;
                    let gene = stripped(row, "Gene");
                    let cnv = og_pgx::tables::PypgxCall {
                        cnv: self.cnv_call.get(gene).cloned().unwrap_or_default(),
                        ..Default::default()
                    };
                    let both_normal = og_pgx::sections::both_normal(
                        stripped(row, "PharmCAT_phenotype"),
                        stripped(row, "pypgx_phenotype"),
                        cnv.structural(),
                    );
                    self.conflict_genes.push((
                        ["Gene", "PharmCAT_diplotype", "pypgx_diplotype"]
                            .map(|k| stripped(row, k).to_owned()),
                        both_normal,
                    ));
                }
                Some("pypgx only" | "PharmCAT only") => one_tool += 1,
                Some("Yes") => concordant += 1,
                Some("unresolved") => unresolved += 1,
                _ => {}
            }
        }
        self.comparison = Some([conflicts, one_tool, concordant]);
        self.unresolved_comparisons = unresolved;
    }

    /// Read the summary and the genes with a result for the callability table.
    /// A copy-number call alone counts there, but not in the diplotype count.
    fn from_rows(
        path: &str,
        s: &str,
        index: &FolderIndex,
        rows: &[DictRow],
    ) -> Result<(Pypgx, HashSet<String>), String> {
        // The header as step 36 and step 27 read it
        // (`og_steps::pgx_rules::Columns`): `"Status "` is the column
        // `Status`. A header that names a column twice, or that has no
        // status column and is no earlier layout, gives no cell that can
        // be read, so the table is not read at all.
        // A table with no `Gene` column and no `Status` column was never
        // one of step 32's, and it keeps the note it always had.
        let columns = pypgx_columns(rows).map_err(|why| {
            let names = rows.first().map_or(&[][..], |r| r.names());
            if why.starts_with("has no Status column")
                && Columns::positions(names, "Gene").is_empty()
            {
                format!("KeyError: {}", crate::repr("Gene"))
            } else {
                format!("the header {why}")
            }
        })?;
        // `row["Gene"]`: a `KeyError` note without the column.
        fn gene_of<'a>(columns: &Columns, r: &'a DictRow) -> Result<Option<&'a str>, String> {
            columns
                .get(r, "Gene")
                .ok_or_else(|| format!("KeyError: {}", crate::repr("Gene")))
        }
        // Rows of a gene that differ in any cell are no result of the
        // gene, in either order (`og_steps::pgx_rules::pypgx_gene_rows`).
        let differ = |r: &DictRow| {
            let gene = columns.cell(r, "Gene");
            !gene.is_empty() && matches!(pypgx_gene_rows(&columns, rows, gene), GeneRows::Differ)
        };
        // A called gene is a named gene whose diplotype is a call of the
        // gene by `og_steps::pgx_rules::is_gene_call` (`*1/Indeterminate`,
        // one allele or several diplotypes are not, and neither is a
        // CYP2D6 text that is no diplotype of star alleles), in a row with a status that counts
        // (`og_steps::pgx_rules::pypgx_status_counts`: `called`, and `ok`
        // and `normal` of earlier tables), or in a table from before the
        // status column. A gene whose rows differ is not one. The count is
        // of genes, not of rows: a gene is counted once, under its name in
        // any case, and a row with no gene name is no gene. This is a
        // count for the reader. A call is taken from a row only by the
        // stricter rule below.
        // The total is a count of genes too, by the same name: two rows
        // of one gene are one gene of the table, called or not.
        let dir = text::dirname(path);
        // The gene depth check beside the summary: one status for a gene,
        // read by the reader of step 32
        // (`og_steps::pgx_rules::gene_depth_verdicts`), so rows of a gene
        // that differ, a damaged row and a damaged header are not `ok`.
        let gdc = crate::join(dir, &format!("{s}_pypgx_depth_check.tsv"));
        let gene_check: Option<IndexMap<String, String>> = if index.is_file(&gdc) {
            let lines = text::lines(&gdc).map_err(|e| e.note())?;
            Some(
                gene_depth_verdicts(lines.iter().map(String::as_str))
                    .into_iter()
                    .map(|(gene, status, _)| (gene, status))
                    .collect(),
            )
        } else {
            None
        };
        // The genes of kept rows that this check does not confirm. Such a
        // row is not counted as a call and gives no copy number: a summary
        // that is collected again beside a check that speaks against it
        // must not keep the call. A summary with no check file beside it
        // (a run from before the check) is read as it was.
        let unconfirmed: Vec<String> = gene_check.as_ref().map_or_else(Vec::new, |check| {
            rows.iter()
                .filter(|r| kept_without_ok(check, &columns, r))
                .map(|r| gene_name(columns.cell(r, "Gene")))
                .collect()
        });
        let mut named_genes: Vec<String> = Vec::new();
        let mut called_genes = HashSet::new();
        for r in rows {
            let gene = gene_name(columns.cell(r, "Gene"));
            if !gene.is_empty() && !named_genes.contains(&gene) {
                named_genes.push(gene.clone());
            }
            if !gene.is_empty()
                && !called_genes.contains(&gene)
                && is_gene_call(&gene, columns.cell(r, "Diplotype"))
                && (!columns.has("Status") || pypgx_status_counts(columns.cell(r, "Status")))
                && !differ(r)
                && !unconfirmed.contains(&gene)
            {
                called_genes.insert(gene);
            }
        }
        let called = called_genes.len();
        // Step 32 writes one CYP2D6 row: its diplotype, its evidence, its
        // source and its copy-number call are one result. Rows of the gene
        // that differ are no result, in either order, and no cell of one
        // may stand beside a cell of another. Step 36 reads the rows by the
        // same rule.
        let cyp_rows = pypgx_gene_rows(&columns, rows, "CYP2D6");
        let cyp_differ = matches!(cyp_rows, GeneRows::Differ);
        // The row's diplotype is a call only with the status `called`
        // (`og_steps::pgx_rules::pypgx_uncalled_status`): beside another
        // status, or none, it is shown as no call, with no evidence for it.
        let cyp_no_status = match cyp_rows {
            GeneRows::One(r) => pypgx_uncalled_status(&columns, r).map(|status| match status {
                "" => "not called: its row has a diplotype and no status".to_owned(),
                status => format!("not called: its row has the status {status}, not called"),
            }),
            _ => None,
        };
        let cyp_row = match cyp_rows {
            GeneRows::One(r) if cyp_no_status.is_none() => Some(r),
            _ => None,
        };
        let cyp = match &cyp_no_status {
            Some(why) => why.as_str(),
            None => cyp_row
                .and_then(|r| columns.get(r, "Diplotype").flatten())
                .unwrap_or(""),
        };
        let mut cnv_call = IndexMap::new();
        if cyp_differ {
            cnv_call.insert(
                "CYP2D6".to_owned(),
                "not called: pypgx's summary lists CYP2D6 in more than one row, and the rows differ"
                    .to_owned(),
            );
        }
        for r in rows {
            let status = columns.cell(r, "Status");
            if upper(columns.cell(r, "Source")) != "BAM" || status == NOT_CALLABLE {
                continue;
            }
            // The copy-number call is one cell of the gene's one result.
            // Rows of a gene that differ give none, for every gene pypgx
            // calls from the BAM: with the last row deciding, the order of
            // two rows chose between `Normal` and a duplication.
            if differ(r) {
                let gene = gene_name(columns.cell(r, "Gene"));
                let said = format!(
                    "not called: pypgx's summary lists {gene} in more than one row, and the rows differ"
                );
                cnv_call.entry(gene).or_insert(said);
                continue;
            }
            let v = columns.cell(r, "CNV_call");
            // The call is filed under the gene's one name, so a row of
            // `cyp2d6 ` is found where CYP2D6 is looked up.
            let gene = gene_of(&columns, r)?.map_or_else(|| key_text(None), gene_name);
            // The status is read before the cell: a row that says `failed`
            // or `no call (depth check)` gives no copy number, whatever its
            // `CNV_call` cell holds. Read the other way round, a deletion
            // in the cell of such a row was shown as the gene's call.
            let depth_withheld =
                lower(status).contains("depth check") || lower(v).contains("depth check");
            let call = if unconfirmed.contains(&gene) {
                DEPTH_CHECK_UNCONFIRMED.to_owned()
            } else if status == LONG_READ {
                "not called: long reads (pypgx's copy-number model is for short reads)".to_owned()
            } else if lower(status) == "failed" || upper(columns.cell(r, "Diplotype")) == "FAILED" {
                "not called: pypgx failed".to_owned()
            } else if depth_withheld && gene == "CYP2D6" {
                "not called: the CYP2D6 depth check failed".to_owned()
            } else if depth_withheld {
                "not called: its depth check failed".to_owned()
            } else if has_cnv(v) {
                if !gene.is_empty() && lower(v) != "indeterminate" {
                    called_genes.insert(gene.clone());
                }
                v.to_owned()
            } else {
                "not called: pypgx gave no copy-number call".to_owned()
            };
            cnv_call.insert(gene, call);
        }
        let mut not_callable = Vec::new();
        for r in rows
            .iter()
            .filter(|r| columns.cell(r, "Status") == NOT_CALLABLE)
        {
            not_callable.push(opt_s(gene_of(&columns, r)?));
        }
        let mut low_gq = Vec::new();
        for r in rows.iter().filter(|r| columns.cell(r, "Quality") == LOW_GQ) {
            let gene = opt_s(gene_of(&columns, r)?);
            let min = columns.cell(r, "Min_GQ");
            let min_gq = if pycompat::text::isdigit(min) {
                opt_int(crate::int(min).ok())
            } else {
                Value::Null
            };
            low_gq.push(obj([
                ("gene", gene),
                (
                    "diplotype",
                    Value::Str(columns.cell(r, "Diplotype").to_owned()),
                ),
                ("min_gq", min_gq),
                (
                    "weakest",
                    Value::Str(columns.cell(r, "Weakest_variant").to_owned()),
                ),
            ]));
        }
        let cyp2d6_evidence = cyp_row.map(|r| {
            [
                columns.cell(r, "Phenotype").to_owned(),
                columns.cell(r, "Defining_filter").to_owned(),
                columns.cell(r, "Quality").to_owned(),
                columns.cell(r, "Status").to_owned(),
            ]
        });
        let dc = crate::join(dir, &format!("{s}_cyp2d6_depth_check.tsv"));
        let depth_check = if index.is_file(&dc) {
            // The file is read by the reader of step 36
            // (`og_steps::pgx_rules::depth_check_table`), so the two give
            // one status for one file: status rows that differ are not
            // `ok`, whichever comes last, and neither is a status row with
            // no value or a table whose status key has spaces around it.
            let lines = text::lines(&dc).map_err(|e| e.note())?;
            let check = depth_check_table(lines.iter().map(String::as_str));
            let mut kv: IndexMap<String, String> = check
                .fields
                .iter()
                .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
                .collect();
            if let Some(status) = check.status {
                kv.insert("status".to_owned(), status.to_owned());
            }
            Some(
                DEPTH_CHECK_KEYS
                    .iter()
                    .filter_map(|k| kv.get(*k).map(|v| ((*k).to_owned(), v.clone())))
                    .collect(),
            )
        } else {
            None
        };
        // Only the check this summary was written from attests a gene.
        let gene_depth_check = gene_check.filter(|m| depth_check_matches(m, &columns, rows));
        let summary = Pypgx {
            genes_total: named_genes.len(),
            genes_called: called,
            cyp2d6: if cyp.is_empty() { "not called" } else { cyp }.to_owned(),
            cnv_call,
            not_callable,
            low_gq,
            cyp2d6_evidence,
            depth_check,
            gene_depth_check,
            comparison: None,
            unresolved_comparisons: 0,
            conflict_genes: Vec::new(),
        };
        Ok((summary, called_genes))
    }

    pub fn to_json(&self) -> Value {
        let mut m: IndexMap<String, Value> = IndexMap::new();
        m.insert("genes_total".into(), Value::Int(self.genes_total as i128));
        m.insert("genes_called".into(), Value::Int(self.genes_called as i128));
        m.insert("cyp2d6".into(), Value::Str(self.cyp2d6.clone()));
        m.insert(
            "cnv_call".into(),
            Value::Object(
                self.cnv_call
                    .iter()
                    .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
                    .collect(),
            ),
        );
        m.insert(
            "not_callable".into(),
            Value::Array(self.not_callable.clone()),
        );
        m.insert("low_gq".into(), Value::Array(self.low_gq.clone()));
        if let Some([p, f, q, status]) = &self.cyp2d6_evidence {
            m.insert(
                "cyp2d6_evidence".into(),
                obj([
                    ("phenotype", Value::Str(p.clone())),
                    ("defining_filter", Value::Str(f.clone())),
                    ("quality", Value::Str(q.clone())),
                    ("status", Value::Str(status.clone())),
                ]),
            );
        }
        if let Some(d) = &self.depth_check {
            m.insert(
                "depth_check".into(),
                Value::Object(
                    d.iter()
                        .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
                        .collect(),
                ),
            );
        }
        if let Some(d) = &self.gene_depth_check {
            m.insert(
                "gene_depth_check".into(),
                Value::Object(
                    d.iter()
                        .map(|(k, v)| (k.clone(), Value::Str(v.clone())))
                        .collect(),
                ),
            );
        }
        if let Some([c, o, y]) = self.comparison {
            let mut counts = vec![
                ("conflicts", Value::Int(c as i128)),
                ("one_tool_only", Value::Int(o as i128)),
                ("concordant", Value::Int(y as i128)),
            ];
            if self.unresolved_comparisons > 0 {
                counts.push((
                    "unresolved",
                    Value::Int(self.unresolved_comparisons as i128),
                ));
            }
            // Which genes disagree: a count alone names no gene or drug.
            if !self.conflict_genes.is_empty() {
                counts.push((
                    "conflict_genes",
                    Value::Array(
                        self.conflict_genes
                            .iter()
                            .map(|([gene, pharmcat, pypgx], both_normal)| {
                                let mut c = vec![
                                    ("gene", Value::Str(gene.clone())),
                                    ("pharmcat", Value::Str(pharmcat.clone())),
                                    ("pypgx", Value::Str(pypgx.clone())),
                                ];
                                if *both_normal {
                                    c.push(("both_normal", Value::Bool(true)));
                                }
                                obj(c)
                            })
                            .collect(),
                    ),
                ));
            }
            m.insert("comparison".into(), obj(counts));
        }
        Value::Object(m)
    }
}

// --- Cyrius --------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub struct Cyrius {
    pub genotype: String,
    /// `None` for a row cut short of the column.
    pub filter: Option<String>,
}

impl Cyrius {
    pub fn read(path: &str) -> Result<Cyrius, String> {
        let rows = rows_or_note(path)?;
        let r = rows.first();
        let genotype = r.and_then(|r| cell(r, "Genotype")).unwrap_or("");
        let filter = match r.map(|r| r.get("Filter")) {
            None | Some(None) => Some(String::new()),
            Some(Some(v)) => v.map(str::to_owned),
        };
        Ok(Cyrius {
            genotype: if genotype.is_empty() {
                "none"
            } else {
                genotype
            }
            .to_owned(),
            filter,
        })
    }

    pub fn to_json(&self) -> Value {
        obj([
            ("genotype", Value::Str(self.genotype.clone())),
            ("filter", opt_s(self.filter.as_deref())),
        ])
    }
}

// --- the cyp2d6 block ----------------------------------------------------------------

/// Step 36's CYP2D6 row, as the summary keeps it.
#[derive(Debug, Clone, PartialEq)]
pub struct Consensus {
    pub result: String,
    pub passed_to_pharmcat: bool,
    pub reason: String,
    pub source: Option<String>,
}

/// pypgx's call alone, labelled.
#[derive(Debug, Clone, PartialEq)]
pub struct Probable {
    pub diplotype: String,
    pub phenotype: String,
}

/// The `cyp2d6` block of summary.json.
#[derive(Debug, Clone, PartialEq)]
pub struct Cyp2d6 {
    pub pharmcat: Value,
    pub pypgx: Value,
    pub cyrius: Value,
    pub agree: Option<bool>,
    pub consensus: Option<Consensus>,
    pub probable: Option<Probable>,
}

/// The PyPGx evidence needed to keep a probable, one-caller CYP2D6 call:
/// step 32 gave the row the status `called`, the depth check passed, every
/// defining variant passed, and step 32 verified ALT copies, strict phase,
/// and all CYP2D6 defining sites ([`CYP2D6_GT_VERIFIED`]). Prior tokens
/// ([`CYP2D6_GT_DOSAGE_OK`] and [`CYP2D6_GT_PRESENT`]) are no longer proof:
/// such a run needs step 32 again. A row with the proof and another status,
/// or none, was not written by the step that verifies calls.
pub fn verified_cyp2d6_evidence(
    status: Option<&str>,
    depth_status: Option<&str>,
    defining_filter: Option<&str>,
    quality: Option<&str>,
) -> bool {
    status == Some("called")
        && depth_status == Some("ok")
        && defining_filter == Some("PASS")
        && quality == Some(CYP2D6_GT_VERIFIED)
}

/// [`verified_cyp2d6_evidence`] for `diplotype`, which must be a call the
/// proof can be for: one star allele on each side, with no duplication,
/// tandem, hybrid, structural allele or `*1`
/// ([`cyp2d6_two_copy_call`](og_steps::pypgx_summary::cyp2d6_two_copy_call)),
/// and with `cnv`, pypgx's copy-number call of the gene in the same row, an
/// explicit `Normal`. A saved row that pairs the proof with another kind of
/// call, another copy number or none was not written by the step that
/// counts copies.
pub fn verified_cyp2d6_call(
    diplotype: &str,
    cnv: Option<&str>,
    status: Option<&str>,
    depth_status: Option<&str>,
    defining_filter: Option<&str>,
    quality: Option<&str>,
) -> bool {
    og_steps::pypgx_summary::cyp2d6_two_copy_call(diplotype)
        && cnv.is_some_and(og_steps::pypgx_summary::cyp2d6_cnv_normal)
        && verified_cyp2d6_evidence(status, depth_status, defining_filter, quality)
}

/// Shared saved-summary predicate for both report rendering and facts export:
/// confirms that a saved probable CYP2D6 call matches the saved PyPGx row and
/// carries current verified proof ([`CYP2D6_GT_VERIFIED`]).
#[allow(clippy::too_many_arguments)]
pub fn verified_saved_cyp2d6_probable(
    called: &str,
    phenotype: Option<&str>,
    calls_pypgx: Option<&str>,
    pypgx_cyp2d6: Option<&str>,
    cnv: Option<&str>,
    status: Option<&str>,
    depth_status: Option<&str>,
    defining_filter: Option<&str>,
    quality: Option<&str>,
) -> bool {
    pypgx_cyp2d6.is_some_and(|d| same_diplotype(d, called))
        && calls_pypgx.is_some_and(|d| same_diplotype(d, called))
        && phenotype.is_some()
        && phenotype == cyp2d6_phenotype(called)
        && verified_cyp2d6_call(called, cnv, status, depth_status, defining_filter, quality)
}

/// `probable_cyp2d6`: pypgx's call when it is the only usable one.
fn probable(
    diplotype: &str,
    cnv: Option<&str>,
    evidence: Option<&[String; 4]>,
    cyrius: Option<&Cyrius>,
    depth_status: Option<&str>,
) -> Option<Probable> {
    if !is_cyp2d6_call(diplotype) {
        return None;
    }
    if let Some(c) = cyrius
        && is_cyp2d6_call(&c.genotype)
        && c.filter.as_deref() == Some("PASS")
    {
        return None;
    }
    let [_, filter, quality, status] = evidence?;
    if !verified_cyp2d6_call(
        diplotype,
        cnv,
        Some(status),
        depth_status,
        Some(filter),
        Some(quality),
    ) {
        return None;
    }
    Some(Probable {
        diplotype: strip(diplotype, None).to_owned(),
        phenotype: cyp2d6_phenotype(diplotype)?.to_owned(),
    })
}

/// `read_consensus`: step 36's CYP2D6 row, or `None` when the table is
/// missing, older than a caller's result it was made from, or has no
/// CYP2D6 row.
fn read_consensus(
    found: Option<(String, String)>,
    dir: &str,
    sources: [Option<&str>; 2],
) -> Result<Option<Consensus>, String> {
    let Some((p, rel)) = found else {
        return Ok(None);
    };
    let mtime = |x: &str| pycompat::mtime::mtime(x).map_err(|e| crate::os_error(&e, x));
    let own = mtime(&p)?;
    for src in sources.into_iter().flatten() {
        if mtime(&crate::join(dir, src))? > own {
            return Ok(None);
        }
    }
    // A table that cannot be read as text says so in the words of before.
    text::rows(&p).map_err(|e| e.text())?;
    // The table is read by `og_pgx::tables::parse_consensus` and the gene
    // is judged by `og_pgx::sections::step36_row`: the parser and the rule
    // of step 27, the export and the HLA section. Step 36 writes one whole
    // CYP2D6 row. Rows that differ (in the result, in whether it is passed
    // on, in the reason or in the evidence) are no result, in either order,
    // and a row that is cut short or damaged passes nothing on.
    use og_pgx::sections::{Step36, step36_row, step36_rows_of};
    const UNREADABLE: &str = "step 36's consensus table cannot be read";
    let contents = fs::read_to_string(&p).map_err(|_| UNREADABLE.to_owned())?;
    let rows = og_pgx::tables::parse_consensus(&contents).map_err(|_| UNREADABLE.to_owned())?;
    let mut of_gene = step36_rows_of(&rows, "CYP2D6");
    let Some(row) = of_gene.next() else {
        return Ok(None);
    };
    let no_result = |reason: &str| Consensus {
        result: "unreadable".into(),
        passed_to_pharmcat: false,
        reason: reason.into(),
        source: Some(rel.clone()),
    };
    Ok(Some(match step36_row(&rows, "CYP2D6") {
        Step36::Conflict if row.malformed || of_gene.any(|r| r.malformed) => {
            no_result("step 36's consensus table holds a CYP2D6 row that is cut short or damaged")
        }
        Step36::Conflict => no_result("step 36's consensus table holds CYP2D6 rows that disagree"),
        _ => Consensus {
            result: row.result.clone(),
            passed_to_pharmcat: row.passed,
            reason: row.reason.clone(),
            source: Some(rel),
        },
    }))
}

/// Why Cyrius gave no call, when its Filter says that it did not run.
pub(super) fn cyrius_no_call(filter: Option<&str>) -> Option<String> {
    match filter? {
        "not_run_long_reads" => Some("not called: unsupported platform (long reads)".to_owned()),
        "not_installed" => Some(format!("not called: {CYRIUS_NOT_INSTALLED}")),
        _ => None,
    }
}

impl Cyp2d6 {
    /// `cyp2d6_block` over the three caller sections.
    pub fn new(
        cpic: &Section,
        pypgx: &Section,
        cyrius: &Section,
        consensus_at: Option<(String, String)>,
        dir: &str,
    ) -> Cyp2d6 {
        let pc = match &cpic.data {
            Some(Data::Cpic(c)) => c.cyp2d6(),
            _ => None,
        };
        let pd = match pypgx.state {
            State::Ok => match &pypgx.data {
                Some(Data::Pypgx(p)) => Some(p),
                _ => None,
            },
            State::Missing | State::Failed | State::Stale | State::Unreadable => None,
        };
        let cy = match cyrius.state {
            State::Ok => match &cyrius.data {
                Some(Data::Cyrius(c)) => Some(c),
                _ => None,
            },
            State::Missing | State::Failed | State::Stale | State::Unreadable => None,
        };
        let failed = |s: &Section| {
            (s.state == State::Failed).then(|| Value::Str(format!("failed (step {})", s.spec.step)))
        };
        let pg = pd.map(|p| p.cyp2d6.as_str());
        // A caller's result is a call by step 36's rule for the gene
        // (`og_steps::pgx_rules::is_cyp2d6_call`), so the two agree on no
        // text that step 36 would not pass on (`4/4`, `*4/*?`).
        let pg_ok = pg.is_some_and(is_cyp2d6_call);
        let cy_ok =
            cy.is_some_and(|c| is_cyp2d6_call(&c.genotype) && c.filter.as_deref() == Some("PASS"));
        let cy_txt = cy.map(|c| {
            if let Some(why) = cyrius_no_call(c.filter.as_deref()) {
                return why;
            }
            let mut t = c.genotype.clone();
            if is_cyp2d6_call(&t) && !cy_ok {
                let f = c
                    .filter
                    .as_deref()
                    .filter(|f| !f.is_empty())
                    .unwrap_or("missing");
                t.push_str(&format!(" (not usable: Filter {f})"));
            }
            t
        });
        let pharmcat = match pc {
            Some(g) => {
                let st = &g.status;
                // A call that is not one result, or that rests on positions
                // PharmCAT never read, shows as its status.
                if matches!(st, Value::Str(s) if s == "not called" || s == "ambiguous" || s == "incomplete")
                {
                    st.clone()
                } else {
                    g.diplotype.clone()
                }
            }
            None => failed(cpic).unwrap_or(Value::Null),
        };
        let agree = match (pg_ok && cy_ok, pg, cy) {
            (true, Some(a), Some(c)) => Some(same_diplotype(a, &c.genotype)),
            _ => None,
        };
        let consensus = match read_consensus(
            consensus_at,
            dir,
            [pypgx.source.as_deref(), cyrius.source.as_deref()],
        ) {
            Ok(c) => c,
            Err(e) => Some(Consensus {
                result: "unreadable".into(),
                passed_to_pharmcat: false,
                reason: e,
                source: None,
            }),
        };
        let probable = match (pg_ok, pd) {
            (true, Some(p)) => probable(
                &p.cyp2d6,
                p.cnv_call.get("CYP2D6").map(String::as_str),
                p.cyp2d6_evidence.as_ref(),
                cy,
                // A depth check of an earlier run says nothing of this call.
                p.depth_check
                    .as_ref()
                    .filter(|_| !pypgx.has_older("_depth_check.tsv"))
                    .and_then(|d| d.get("status"))
                    .map(String::as_str),
            ),
            _ => None,
        };
        Cyp2d6 {
            pharmcat,
            pypgx: failed(pypgx).unwrap_or_else(|| opt_s(pg)),
            cyrius: failed(cyrius).unwrap_or_else(|| opt_s(cy_txt.as_deref())),
            agree,
            consensus,
            probable,
        }
    }

    pub fn to_json(&self) -> Value {
        obj([
            (
                "calls",
                obj([
                    ("PharmCAT", self.pharmcat.clone()),
                    ("pypgx", self.pypgx.clone()),
                    ("Cyrius", self.cyrius.clone()),
                ]),
            ),
            ("agree", self.agree.map_or(Value::Null, Value::Bool)),
            (
                "consensus",
                self.consensus.as_ref().map_or(Value::Null, |c| {
                    obj([
                        ("result", Value::Str(c.result.clone())),
                        ("passed_to_pharmcat", Value::Bool(c.passed_to_pharmcat)),
                        ("reason", Value::Str(c.reason.clone())),
                        ("source", opt_s(c.source.as_deref())),
                    ])
                }),
            ),
            (
                "probable",
                self.probable.as_ref().map_or(Value::Null, |p| {
                    obj([
                        ("diplotype", Value::Str(p.diplotype.clone())),
                        ("phenotype", Value::Str(p.phenotype.clone())),
                        ("label", Value::Str(PROBABLE.into())),
                    ])
                }),
            ),
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Step 27 puts what the converted phenotype is not for (the inhibitor
    /// itself) on the warning line, so the summary, which keeps only the
    /// warnings, keeps it with the converted phenotype. The indented lines
    /// under a warning, its drug list too, are part of it.
    #[test]
    fn a_phenoconversion_warning_keeps_its_own_inhibitor_qualification() {
        let note = "Not for paroxetine itself: CPIC's SSRI guideline allows for paroxetine's own CYP2D6 inhibition, so read its guidance with the genotype phenotype.";
        let lines = [
            "Medications and Phenoconversion (CYP2D6, CYP2C19, CYP2C9, CYP3A4, CYP3A5):".to_owned(),
            format!(
                "  WARNING: CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by paroxetine), activity score adjusted to 0. {note}"
            ),
            "    CPIC: a strong CYP2D6 inhibitor".to_owned(),
            "    Drugs affected by CYP2D6: codeine.".to_owned(),
        ];
        let cpic = Cpic::from_outputs(&[], &lines);
        assert_eq!(
            cpic.warnings,
            [format!(
                "CYP2D6 genotype phenotype Normal Metabolizer; phenoconverted phenotype Poor Metabolizer (phenoconverted by paroxetine), activity score adjusted to 0. {note} CPIC: a strong CYP2D6 inhibitor Drugs affected by CYP2D6: codeine."
            )]
        );
    }

    #[test]
    fn json_errors_read_as_python_words_them() {
        assert_eq!(
            json_load("{\"pharmcatVersion\": ").unwrap_err(),
            "Expecting value: line 1 column 21 (char 20)"
        );
        assert_eq!(
            json_load("{\r\n\"é\": x").unwrap_err(),
            "Expecting value: line 2 column 6 (char 7)"
        );
        assert!(
            json_load("\u{feff}{}")
                .unwrap_err()
                .starts_with("Unexpected UTF-8 BOM")
        );
        assert!(json_load("[1]").is_ok());
    }

    /// Step 36 writes one CYP2D6 row. Rows that differ are no result,
    /// whichever comes first: the summary must not keep the first as the
    /// consensus.
    #[test]
    fn consensus_rows_that_disagree_are_no_result_in_either_order() {
        let dir = std::env::temp_dir().join(format!("og-summary-consensus-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let head = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
        let passed = "CYP2D6\t*1/*4\tyes\tpypgx and Cyrius agree\t-\n";
        let withheld = "CYP2D6\tindeterminate\tno\tpypgx and Cyrius disagree\t-\n";
        let other = "CYP2D6\t*1/*5\tyes\tpypgx and Cyrius agree\t-\n";
        let hla = "HLA-B\tnot typed\tno\tHLA typing (step 08) did not run\t-\n";
        let read = |rows: &[&str]| {
            let p = dir.join("consensus.tsv");
            std::fs::write(&p, format!("{head}{}", rows.concat())).unwrap();
            read_consensus(
                Some((
                    p.to_string_lossy().into_owned(),
                    "pgx_consensus/consensus.tsv".to_owned(),
                )),
                dir.to_str().unwrap(),
                [None, None],
            )
            .unwrap()
        };
        for rows in [
            [passed, withheld],
            [withheld, passed],
            [passed, other],
            [other, passed],
        ] {
            let c = read(&rows).unwrap();
            assert_eq!(
                (c.result.as_str(), c.passed_to_pharmcat),
                ("unreadable", false),
                "{rows:?}"
            );
            assert_eq!(
                c.reason,
                "step 36's consensus table holds CYP2D6 rows that disagree"
            );
        }
        // The controls: one row, the same row twice, a row of another gene.
        for rows in [vec![passed], vec![passed, passed], vec![hla, passed]] {
            let c = read(&rows).unwrap();
            assert_eq!(
                (c.result.as_str(), c.passed_to_pharmcat),
                ("*1/*4", true),
                "{rows:?}"
            );
        }
        assert!(read(&[hla]).is_none());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The checks of step 32's probable CYP2D6 call, from
    /// tests/test_pgx_outside_calls.py, which tested the Python rule before
    /// this port replaced it.
    #[test]
    fn pypgx_alone_is_probable_only_on_clean_evidence() {
        let with_status = |filter: &str, quality: &str, status: &str| {
            Some([
                "Ultrarapid Metabolizer".to_owned(),
                filter.to_owned(),
                quality.to_owned(),
                status.to_owned(),
            ])
        };
        let ev = |filter: &str, quality: &str| with_status(filter, quality, "called");
        let cy = |g: &str, f: &str| Cyrius {
            genotype: g.into(),
            filter: Some(f.into()),
        };
        let p = |e: Option<[String; 4]>, c: Option<&Cyrius>, depth: &str| {
            probable("*2/*41", Some("Normal"), e.as_ref(), c, Some(depth))
        };
        assert_eq!(
            p(ev("PASS", CYP2D6_GT_VERIFIED), None, "ok"),
            Some(Probable {
                diplotype: "*2/*41".into(),
                phenotype: "Normal Metabolizer".into()
            })
        );
        // Step 32 writes `called` beside every call: the proof beside
        // another status, or none, is not its proof of a call.
        for status in ["failed", "no call", "", "Called", "no call (depth check)"] {
            assert!(
                p(with_status("PASS", CYP2D6_GT_VERIFIED, status), None, "ok").is_none(),
                "status {status:?}"
            );
        }
        // Prior proofs (dosage-only and presence-only) are no longer accepted.
        for prior in [CYP2D6_GT_DOSAGE_OK, CYP2D6_GT_PRESENT] {
            assert!(
                p(ev("PASS", prior), None, "ok").is_none(),
                "prior proof {prior:?}"
            );
        }
        for structural in [
            "*2x2/*41",
            "*4/*5",
            "*36+*10/*4",
            "*4/*13",
            "*4/*36",
            "*4/*1",
            // Copy counts of CPIC's allele table, written with `≥`.
            "*1x≥3/*4",
            "*2x≥3/*4",
            "*4x≥3/*4",
            "*4/*2x≥3",
            "*4xN/*41",
        ] {
            let e = ev("PASS", CYP2D6_GT_VERIFIED);
            assert!(
                probable(structural, Some("Normal"), e.as_ref(), None, Some("ok")).is_none(),
                "{structural}"
            );
        }
        // pypgx's copy-number call of the same row: only an explicit Normal
        // goes with the proof.
        for cnv in [
            None,
            Some("WholeDup1"),
            Some("N/A"),
            Some("."),
            Some(""),
            Some("not called: pypgx gave no copy-number call"),
        ] {
            let e = ev("PASS", CYP2D6_GT_VERIFIED);
            assert!(
                probable("*2/*41", cnv, e.as_ref(), None, Some("ok")).is_none(),
                "{cnv:?}"
            );
        }
        let none = cy("None", "Not_assigned_to_haplotypes");
        assert!(
            p(ev("PASS", CYP2D6_GT_VERIFIED), Some(&none), "ok").is_some(),
            "Cyrius ran, no call"
        );
        assert!(
            p(ev("PASS", CYP2D6_GT_VERIFIED), None, "unreliable").is_none(),
            "a failed depth check"
        );
        let call = cy("*2/*41", "PASS");
        assert!(
            p(ev("PASS", CYP2D6_GT_VERIFIED), Some(&call), "ok").is_none(),
            "two callers decide"
        );
        for (filter, quality) in [
            ("PASS", "ok"),
            ("none", "N/A"),
            ("PASS", "CYP2D6 reference allele not verified"),
            ("PASS", "low-confidence: check the reads"),
            ("not PASS: chr22:42128945 C>T RefCall", "ok"),
            ("not in pypgx's table: *99", "ok"),
            ("PASS", "GQ not in the VCF: check the reads"),
        ] {
            assert!(
                p(ev(filter, quality), None, "ok").is_none(),
                "{filter} {quality}"
            );
        }
        assert!(
            p(None, None, "ok").is_none(),
            "a summary without the columns"
        );
        let verified = ev("PASS", CYP2D6_GT_VERIFIED);
        let normal = Some("Normal");
        assert!(probable("*2/*41", normal, verified.as_ref(), None, None).is_none());
        assert!(probable("None", normal, verified.as_ref(), None, Some("ok")).is_none());
    }

    /// A step 27 comparison row marked `unresolved` (from a held PyPGx call
    /// beside a differing complete PharmCAT call) stays out of `conflict_genes`,
    /// so PharmCAT stands independently without a disagreement caveat.
    #[test]
    fn unresolved_held_pypgx_comparison_does_not_create_a_conflict() {
        let mut p = Pypgx {
            genes_total: 0,
            genes_called: 0,
            cyp2d6: String::new(),
            cnv_call: IndexMap::new(),
            not_callable: Vec::new(),
            low_gq: Vec::new(),
            cyp2d6_evidence: None,
            depth_check: None,
            gene_depth_check: None,
            comparison: None,
            unresolved_comparisons: 0,
            conflict_genes: Vec::new(),
        };
        let rows: Vec<DictRow> = pycompat::csv::DictReader::new(
            [
                "Gene\tPharmCAT_diplotype\tpypgx_diplotype\tMatch\tCalled_by\n",
                "CYP2B6\t*1/*1\t*1/*6x2\tunresolved\tunresolved\n",
            ]
            .into_iter()
            .map(Ok::<_, std::io::Error>),
            '\t',
            pycompat::csv::Quoting::Minimal,
        )
        .map(Result::unwrap)
        .collect();
        p.count_comparison(&rows);
        assert!(p.conflict_genes.is_empty());
        assert_eq!(p.unresolved_comparisons, 1);
        assert_eq!(p.comparison, Some([0, 0, 0]));
    }

    /// A step 27 warning names its drug on the indented lines below it; the
    /// summary keeps them with the warning, and stops at the next entry.
    #[test]
    fn a_warning_keeps_the_drug_lines_indented_below_it() {
        let rec: Vec<String> = [
            "Single-Position Fallback (not a PharmCAT call):\n",
            "\n",
            "  WARNING: PharmCAT has no result for VKORC1; single-position fallback, not a PharmCAT call: rs9923231 reads C/T, -1639 GA.\n",
            "    Warfarin (CPIC): each A allele lowers the expected dose.\n",
            "    See the CPIC warfarin guideline.\n",
            "  WARNING: PharmCAT has no result for CYP2C19, but pypgx (step 32) called *2/*2 (Poor Metabolizer). The medications above do not cover CYP2C19.\n",
            "    Drugs affected by CYP2C19: clopidogrel, citalopram\n",
            "  CYP3A5 -- not called\n",
            "    an indented line under a non-warning entry\n",
            "\n",
            "    an indented line after a blank line\n",
        ]
        .map(str::to_owned)
        .to_vec();
        let c = Cpic::from_outputs(&[], &rec);
        assert_eq!(
            c.warnings,
            [
                "PharmCAT has no result for VKORC1; single-position fallback, not a PharmCAT call: rs9923231 reads C/T, -1639 GA. Warfarin (CPIC): each A allele lowers the expected dose. See the CPIC warfarin guideline.",
                "PharmCAT has no result for CYP2C19, but pypgx (step 32) called *2/*2 (Poor Metabolizer). The medications above do not cover CYP2C19. Drugs affected by CYP2C19: clopidogrel, citalopram",
            ]
        );
    }

    /// Step 27's phenotypes table with these rows, read as the summary reads
    /// it.
    fn cpic(rows: &str) -> Value {
        let dir = std::env::temp_dir().join(format!(
            "og-summary-pgx-incomplete-{}-{}",
            std::process::id(),
            rows.len()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let tsv = dir.join("S_phenotypes.tsv");
        std::fs::write(&tsv, format!("Gene\tDiplotype\tPhenotype\tStatus\n{rows}")).unwrap();
        let c = Cpic::read(&tsv.to_string_lossy(), "S").unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        c.to_json()
    }

    /// Step 27's phenotypes table, header included, read as the summary
    /// reads it.
    fn cpic_table(table: &str) -> Value {
        let dir = std::env::temp_dir().join(format!(
            "og-summary-pgx-source-{}-{}",
            std::process::id(),
            table.len()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let tsv = dir.join("S_phenotypes.tsv");
        std::fs::write(&tsv, table).unwrap();
        let c = Cpic::read(&tsv.to_string_lossy(), "S").unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        c.to_json()
    }

    /// The `call_source` of each gene of a summary read from this table.
    fn call_sources(table: &str) -> Vec<Option<Value>> {
        let Value::Object(j) = cpic_table(table) else {
            panic!("not an object")
        };
        let Some(Value::Array(genes)) = j.get("genes") else {
            panic!("no genes")
        };
        genes
            .iter()
            .map(|g| match g {
                Value::Object(g) => g.get("call_source").cloned(),
                _ => panic!("not an object"),
            })
            .collect()
    }

    /// Step 27's Call_source column (array or unknown-source input) reaches
    /// every gene of the summary, so a summary rebuilt from the saved table
    /// keeps it; an empty cell reads as unknown; a table without the column
    /// writes no key, as before.
    #[test]
    fn the_call_source_column_reaches_every_gene() {
        let array = call_sources(
            "Gene\tDiplotype\tPhenotype\tStatus\tCall_source\n\
             DPYD\t*1/*2A\tIntermediate Metabolizer\tnon-normal\tgenotyping array\n\
             CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\tgenotyping array\n",
        );
        assert_eq!(
            array,
            vec![Some(Value::Str("genotyping array".into())); 2],
            "array input"
        );
        let unknown = call_sources(
            "Gene\tDiplotype\tPhenotype\tStatus\tCall_source\n\
             DPYD\t*1/*2A\tIntermediate Metabolizer\tnon-normal\tunknown\n\
             CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\t\n",
        );
        assert_eq!(
            unknown,
            vec![Some(Value::Str("unknown".into())); 2],
            "unknown source, and an empty cell read as unknown"
        );
        let plain = call_sources(
            "Gene\tDiplotype\tPhenotype\tStatus\n\
             DPYD\t*1/*2A\tIntermediate Metabolizer\tnon-normal\n",
        );
        assert_eq!(plain, vec![None], "no column, no key");
        let mixed = call_sources(
            "Gene	Diplotype	Phenotype	Status	Call_source
             DPYD	*1/*2A	Intermediate Metabolizer	non-normal	genotyping array
             CYP2D6	*1/*4	Intermediate Metabolizer	non-normal	outside call
             CYP2C19	*1/*2	Intermediate Metabolizer	non-normal	some free text
",
        );
        assert_eq!(
            mixed,
            vec![
                Some(Value::Str("genotyping array".into())),
                None,
                Some(Value::Str("unknown".into())),
            ],
            "outside call is unmarked and unrecognized text normalizes to unknown"
        );
    }

    /// Issue #411, plat-49: a gene step 27 marks `incomplete` (its call rests
    /// on positions PharmCAT never read) is counted apart, never as normal or
    /// unclassified; a table with none writes no count, as before.
    #[test]
    fn a_gene_whose_call_rests_on_unread_positions_is_counted_as_incomplete() {
        let Value::Object(j) = cpic(
            "CYP2C19\t*1/*1\tNormal Metabolizer [incomplete: positions not read: rs4244285]\tincomplete\n\
             CYP2C9\t*1/*2\tIntermediate Metabolizer\tnon-normal\n\
             CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\n",
        ) else {
            panic!("not an object")
        };
        assert_eq!(j.get("incomplete"), Some(&Value::Int(1)), "{j:?}");
        assert_eq!(j.get("non_normal"), Some(&Value::Int(1)));
        assert_eq!(j.get("unclassified"), Some(&Value::Int(0)));
        let Some(Value::Array(genes)) = j.get("genes") else {
            panic!("no genes")
        };
        assert!(
            matches!(&genes[0], Value::Object(g)
                if g.get("status") == Some(&Value::Str("incomplete".into()))),
            "{genes:?}"
        );
        let Value::Object(j) = cpic("CYP3A5\t*1/*1\tNormal Metabolizer\tnormal\n") else {
            panic!("not an object")
        };
        assert!(
            !j.contains_key("incomplete"),
            "no incomplete gene: the summary is as it was: {j:?}"
        );
    }

    #[test]
    fn the_depth_check_keeps_the_mean_depths_beside_the_shares() {
        let dir = std::env::temp_dir().join(format!("og-summary-pgx-depth-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let summary = dir.join("S_pypgx_summary.tsv");
        std::fs::write(
            &summary,
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
             CYP2D6\t*1/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("S_cyp2d6_depth_check.tsv"),
            "status\tok\n\
             message\tsynthetic depth check\n\
             gene_depth_all\t18.53\n\
             gene_depth_mapq1\t16.79\n\
             flank_depth_all\t29.68\n\
             flank_depth_mapq1\t29.67\n\
             gene_mapq1_share\t0.91\n\
             body_depth_all\tnot measured\n",
        )
        .unwrap();

        let pypgx = Pypgx::read(summary.to_str().unwrap(), "S");
        std::fs::remove_dir_all(&dir).unwrap();
        let depth = pypgx.unwrap().depth_check.unwrap();

        for (key, value) in [
            ("status", "ok"),
            ("gene_depth_all", "18.53"),
            ("gene_depth_mapq1", "16.79"),
            ("flank_depth_all", "29.68"),
            ("flank_depth_mapq1", "29.67"),
            ("gene_mapq1_share", "0.91"),
        ] {
            assert_eq!(
                depth.get(key).map(String::as_str),
                Some(value),
                "{key}: {depth:?}"
            );
        }
        assert!(!depth.contains_key("message"));
        assert!(!depth.contains_key("body_depth_all"));
    }

    /// A BAM gene but CYP2D6 that failed its own depth check names that
    /// check, not CYP2D6's, and the summary keeps which genes were checked.
    #[test]
    fn a_gene_that_failed_its_depth_check_says_so_and_the_checked_genes_are_kept() {
        let dir =
            std::env::temp_dir().join(format!("og-summary-pgx-gene-depth-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let summary = dir.join("S_pypgx_summary.tsv");
        std::fs::write(
            &summary,
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
             CYP2D6\t*1/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\n\
             CYP2B6\tIndeterminate\tIndeterminate (depth check)\tN/A (depth check)\tBAM\tno call (depth check)\n\
             GSTM1\t*0/*0\tIndeterminate\tWholeDel2\tBAM\tcalled\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("S_pypgx_depth_check.tsv"),
            "gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1\n\
             CYP2B6\tunreliable\tCYP2B6 copy number unreliable (depth)\t4.00\t3.90\t4.10\t4.00\n\
             GSTM1\tok\tGSTM1 depth is fit for a copy-number call\t0.10\t0.10\t30.00\t29.90\n",
        )
        .unwrap();
        let pypgx = Pypgx::read(summary.to_str().unwrap(), "S");
        std::fs::remove_dir_all(&dir).unwrap();
        let pypgx = pypgx.unwrap();
        assert_eq!(
            pypgx.cnv_call.get("CYP2B6").map(String::as_str),
            Some("not called: its depth check failed")
        );
        assert_eq!(
            pypgx.cnv_call.get("GSTM1").map(String::as_str),
            Some("WholeDel2")
        );
        let checked = pypgx.gene_depth_check.unwrap();
        assert_eq!(
            checked
                .iter()
                .map(|(g, s)| format!("{g}={s}"))
                .collect::<Vec<_>>(),
            ["CYP2B6=unreliable", "GSTM1=ok"]
        );
    }

    /// The gene depth check gives one status for a gene. Two rows of a
    /// gene that say `ok` and something else are not `ok`, whichever comes
    /// last, so the check does not attest the summary's called row.
    #[test]
    fn a_gene_depth_check_with_two_statuses_for_a_gene_attests_nothing_in_either_order() {
        let head = "gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1\n";
        let ok = "GSTM1\tok\tGSTM1 depth is fit for a copy-number call\t0.10\t0.10\t30.00\t29.90\n";
        let unreliable =
            "GSTM1\tunreliable\tGSTM1 copy number unreliable (depth)\t4.00\t3.90\t4.10\t4.00\n";
        let read = |name: &str, check: String| {
            let dir = std::env::temp_dir().join(format!(
                "og-summary-pgx-gene-depth-{name}-{}",
                std::process::id()
            ));
            std::fs::create_dir(&dir).unwrap();
            let summary = dir.join("S_pypgx_summary.tsv");
            std::fs::write(
                &summary,
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
                 GSTM1\t*0/*0\tIndeterminate\tWholeDel2\tBAM\tcalled\n",
            )
            .unwrap();
            std::fs::write(
                dir.join("S_pypgx_depth_check.tsv"),
                format!("{head}{check}"),
            )
            .unwrap();
            let pypgx = Pypgx::read(summary.to_str().unwrap(), "S");
            let called = pypgx_called_genes(summary.to_str().unwrap());
            std::fs::remove_dir_all(&dir).unwrap();
            let checked = pypgx.unwrap().gene_depth_check;
            assert_eq!(
                called.unwrap().contains("GSTM1"),
                checked.is_some(),
                "{name}"
            );
            checked
        };
        assert_eq!(read("two", format!("{unreliable}{ok}")), None);
        assert_eq!(read("two-reversed", format!("{ok}{unreliable}")), None);
        for (name, check) in [("one", ok.to_owned()), ("twice", format!("{ok}{ok}"))] {
            let checked = read(name, check).unwrap();
            assert_eq!(
                checked.get("GSTM1").map(String::as_str),
                Some("ok"),
                "{name}"
            );
        }
    }

    /// A depth check left from an earlier run sits beside the new summary
    /// under the same name. Its verdicts disagree with the summary's rows,
    /// so it attests no gene.
    #[test]
    fn a_depth_check_from_another_run_attests_nothing() {
        let dir = std::env::temp_dir().join(format!(
            "og-summary-pgx-stale-gene-depth-{}",
            std::process::id()
        ));
        std::fs::create_dir(&dir).unwrap();
        let summary = dir.join("S_pypgx_summary.tsv");
        std::fs::write(
            &summary,
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
             CYP2B6\tIndeterminate\tIndeterminate (depth check)\tN/A (depth check)\tBAM\tno call (depth check)\n\
             GSTM1\t*0/*0\tIndeterminate\tWholeDel2\tBAM\tcalled\n",
        )
        .unwrap();
        // The old run's check passed CYP2B6, which this summary did not.
        std::fs::write(
            dir.join("S_pypgx_depth_check.tsv"),
            "gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1\n\
             CYP2B6\tok\tCYP2B6 depth is fit for a copy-number call\t30.00\t29.90\t30.10\t30.00\n\
             GSTM1\tok\tGSTM1 depth is fit for a copy-number call\t0.10\t0.10\t30.00\t29.90\n",
        )
        .unwrap();
        let pypgx = Pypgx::read(summary.to_str().unwrap(), "S");
        std::fs::remove_dir_all(&dir).unwrap();
        let pypgx = pypgx.unwrap();
        assert_eq!(
            pypgx.cnv_call.get("CYP2B6").map(String::as_str),
            Some("not called: its depth check failed")
        );
        assert_eq!(pypgx.gene_depth_check, None);
    }

    /// A long-read run: step 32 types no gene from the BAM, and the summary
    /// says why instead of "pypgx gave no copy-number call".
    #[test]
    fn a_long_read_gene_says_why_it_has_no_copy_number_call() {
        let dir = std::env::temp_dir().join(format!("og-summary-pgx-long-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let summary = dir.join("S_pypgx_summary.tsv");
        std::fs::write(
            &summary,
            format!(
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n\
                 CYP2D6\tN/A\tN/A\tN/A (long reads: pypgx's copy-number model is for short reads)\tBAM\t{LONG_READ}\n"
            ),
        )
        .unwrap();
        let pypgx = Pypgx::read(summary.to_str().unwrap(), "S");
        std::fs::remove_dir_all(&dir).unwrap();
        let pypgx = pypgx.unwrap();
        assert_eq!(
            pypgx.cnv_call.get("CYP2D6").map(String::as_str),
            Some("not called: long reads (pypgx's copy-number model is for short reads)"),
            "{:?}",
            pypgx.cnv_call
        );
    }
}
