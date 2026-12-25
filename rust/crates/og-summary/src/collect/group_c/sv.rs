//! Structural variants: Manta's and Delly's record counts, CNVpytor's
//! calls with the significance and quality filters, step 22's consensus
//! count, and step 05's class 4 and 5 calls with their support from the
//! consensus.

use super::util::{Obj, base, count, int, lines, number, s, strs, table, vcf_lines};
use super::{Ctx, Found, Out};
use crate::collect::scan::FolderIndex;
use crate::collect::two_hits::SAMPLES;
use crate::secondary_findings::{hides, hides_annotsv_span, no_assigned_genes};
use og_steps::sv::postfilter::{
    BENIGN_MATCH, CLINICAL_COMMON, CLINICAL_COMMON_EXACT, ConsensusSupport, Membership,
    REVIEW_STATUS, is_set_aside,
};
use og_steps::sv::{CnvExclusion, Sex, cnvpytor_exclusion, is_y};
use pycompat::csv::DictRow;
use pycompat::csv::between;
use pycompat::json::Value;
use pycompat::value::truthy;
use std::collections::HashMap;

/// A record count and the records that PASS: one per VCF line, not one
/// per SV, so the two mate records of a Manta breakend pair count twice.
fn count_vcf(path: &str) -> Result<(usize, usize), String> {
    let (mut total, mut pass) = (0, 0);
    vcf_lines(path, |l| {
        total += 1;
        if l.split(|&c| c == b'\t').nth(6) == Some(b"PASS") {
            pass += 1;
        }
    })?;
    Ok((total, pass))
}

fn totals(p: Found) -> Out {
    let (t, ps) = count_vcf(&p.path)?;
    Ok(Some((
        p,
        Obj::new()
            .set("total", count(t))
            .set("pass", count(ps))
            .val(),
    )))
}

/// Step 04 (Manta).
pub fn manta(c: &Ctx<'_>) -> Out {
    match c.find(&[
        "manta/results/variants/diploidSV.vcf.gz".to_owned(),
        "manta/*diploidSV.vcf.gz".to_owned(),
        "manta/**/diploidSV.vcf.gz".to_owned(),
    ]) {
        Some(p) => totals(p),
        None => Ok(None),
    }
}

/// Step 19 (Delly).
pub fn delly(c: &Ctx<'_>) -> Out {
    match c.find1(format!("delly/{}_sv.vcf.gz", c.s())) {
        Some(p) => totals(p),
        None => Ok(None),
    }
}

/// Step 22's consensus count.
pub fn sv_consensus(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("sv_merged/{}_sv_consensus.vcf.gz", c.s())) else {
        return Ok(None);
    };
    let (t, _) = count_vcf(&p.path)?;
    Ok(Some((p, Obj::new().set("consensus", count(t)).val())))
}

/// A CNVpytor call is kept in the filtered count when fewer than half of
/// its reads have mapping quality 0 and fewer than half of its bases are N,
/// and it touches no masked band.
const CNV_MAX_Q0: f64 = 0.5;

/// `(\S+):(\d+)-(\d+)` over a whole cell.
fn span(x: &str) -> Option<(&str, i128, i128)> {
    let (c, rest) = x.rsplit_once(':')?;
    let (a, b) = rest.split_once('-')?;
    let digits = |v: &str| !v.is_empty() && v.bytes().all(|d| d.is_ascii_digit());
    if c.is_empty() || c.chars().any(char::is_whitespace) || !digits(a) || !digits(b) {
        return None;
    }
    Some((c, a.parse().ok()?, b.parse().ok()?))
}

/// Step 18 (CNVpytor): the calls, the significant ones (e-value under
/// 0.01), and those kept after the quality and band filters.
pub fn cnvpytor(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("cnvpytor/{}_cnvs.txt", c.s())) else {
        return Ok(None);
    };
    let (mut total, mut dels, mut dups, mut sig, mut kept, mut kept_y) = (0, 0, 0, 0, 0, 0);
    let (mut q0s, mut gaps, mut bands) = (0, 0, 0);
    for line in lines(&p.path)? {
        let c = pycompat::text::split(&line, None, None);
        if c.is_empty() {
            continue;
        }
        total += 1;
        dels += usize::from(c[0] == "deletion");
        dups += usize::from(c[0] == "duplication");
        let m = if c.len() > 4 { span(c[1]) } else { None };
        match c.get(4).map(|v| pycompat::num::parse_float(v)) {
            Some(Ok(e)) if e < 0.01 => {}
            _ => continue,
        }
        sig += 1;
        let (q0, pn) = if c.len() > 9 {
            (number(c[8]), number(c[9]))
        } else {
            (None, None)
        };
        if q0.is_some_and(|q| q >= CNV_MAX_Q0) {
            q0s += 1;
            continue;
        }
        let (chrom, start, end) = m.unwrap_or(("", 0, 0));
        match cnvpytor_exclusion(chrom, start, end, pn, Sex::Unknown) {
            Some(CnvExclusion::Gap) => gaps += 1,
            Some(CnvExclusion::MaskedBand) => bands += 1,
            _ => {
                kept += 1;
                kept_y += usize::from(is_y(chrom));
            }
        }
    }
    let data = Obj::new()
        .set("total", count(total))
        .set("deletions", count(dels))
        .set("duplications", count(dups))
        .set("significant", count(sig))
        .set("significant_filtered", count(kept))
        .set("filtered_chry", count(kept_y))
        .set(
            "dropped",
            Obj::new()
                .set("q0", count(q0s))
                .set("gap", count(gaps))
                .set("band", count(bands))
                .val(),
        );
    Ok(Some((p, data.val())))
}

/// Takes the chrY calls out of the filtered count of a declared female;
/// with no declared sex they stay, and the data says so.
pub fn cnvpytor_sex_filter(v: &mut Value, declared_sex: Option<&str>) {
    let Value::Object(m) = v else { return };
    let (Some(Value::Int(kept)), Some(Value::Int(y))) = (
        m.get("significant_filtered").cloned(),
        m.get("filtered_chry").cloned(),
    ) else {
        return;
    };
    let declared = declared_sex.filter(|x| !x.is_empty());
    m.insert("declared_sex".into(), declared.map_or(Value::Null, s));
    if declared == Some("female") {
        if let Some(Value::Object(d)) = m.get_mut("dropped") {
            d.insert("chry_female".into(), Value::Int(y));
        }
        m.insert("significant_filtered".into(), Value::Int(kept - y));
    }
}

// --- step 05, AnnotSV class 4 and 5 ---------------------------------------------

/// How many bases of a deletion or duplication another voter's call may
/// leave out before its vote counts for the region only: an SV is 50 bp or
/// more, and a coding exon is about that size or larger.
const SUPPORT_SPAN_BP: i64 = 50;

/// For a deletion or duplication in an event, which other voters' calls
/// leave out `SUPPORT_SPAN_BP` or more of the row's span, and by how many
/// bases. The 50% overlap rule of step 22 groups such calls, but they may
/// not remove (or add) the same exons. `None` when every voter covers the
/// row, or a voter's span is not known.
fn support_note(row: &DictRow, consensus: &ConsensusSupport) -> Option<String> {
    let cell = |key| meta(row, key).flatten().unwrap_or_default();
    let kind = cell("SV_type").to_ascii_uppercase();
    let what = if kind == "DEL" {
        "delete"
    } else if kind.starts_with("DUP") {
        "duplicate"
    } else {
        return None;
    };
    let (start, end) = (number(cell("SV_start"))?, number(cell("SV_end"))?);
    let (start, end) = (start.min(end) as i64, start.max(end) as i64);
    let own = cell("Caller");
    let voters = consensus.voter_spans(cell("SV_chrom"), cell("SV_type"), own, cell("ID"))?;
    let mut short = Vec::new();
    for (caller, span) in voters.iter().filter(|(c, _)| c != own) {
        let (a, b) = span.map(|(a, b)| (a.min(b), a.max(b)))?;
        let left_out = ((a - start).max(0) + (end - b).max(0)).min(end - start);
        if left_out >= SUPPORT_SPAN_BP {
            short.push(format!(
                "{caller}'s call leaves out {left_out} bp of this one"
            ));
        }
    }
    let they = if short.len() == 1 { "it" } else { "they" };
    (!short.is_empty()).then(|| {
        format!(
            "support for the region only: {}, so {they} may not {what} the same exons",
            short.join(", ")
        )
    })
}

/// Support and callers from the SURVIVOR event containing the source call,
/// and [`support_note`]. A row in no event has its own caller alone. Support
/// and callers are null when the membership is not known
/// ([`Membership::Unknown`]) and without a consensus file.
fn consensus_support(
    rows: &[DictRow],
    path: Option<&str>,
) -> Result<Vec<(Value, Value, Option<String>)>, String> {
    let Some(path) = path.filter(|p| crate::is_file(p)) else {
        return Ok(rows
            .iter()
            .map(|_| (Value::Null, Value::Null, None))
            .collect());
    };
    let mut consensus = ConsensusSupport::default();
    for line in lines(path)? {
        consensus.add_line(&line);
    }
    Ok(rows
        .iter()
        .map(|row| {
            let cell = |key| meta(row, key).flatten().unwrap_or_default();
            match consensus.membership(
                cell("SV_chrom"),
                cell("SV_type"),
                cell("Caller"),
                cell("ID"),
            ) {
                Membership::Member(callers) => (
                    count(callers.len()),
                    s(&callers.join(",")),
                    support_note(row, &consensus),
                ),
                Membership::NotMember => (int(1), s(&meta_or(row, "Caller", ".")), None),
                Membership::Unknown => (Value::Null, Value::Null, None),
            }
        })
        .collect())
}

/// `{FORMAT key: value}` of the sample column (the column after FORMAT,
/// unless it is `Annotation_mode`).
fn sample_format(r: &DictRow) -> HashMap<String, String> {
    // By position: a sample named like an earlier column is still read.
    let samples = between(r.names(), SAMPLES.0, SAMPLES.1);
    if samples.is_empty() {
        return HashMap::new();
    }
    let i = samples.start;
    let cell = |c: usize| r.cells().get(c).map_or("", String::as_str);
    let (fmt, val) = (cell(i - 1), cell(i));
    fmt.split(':')
        .zip(val.split(':'))
        .map(|(k, v)| (k.to_owned(), v.to_owned()))
        .collect()
}

/// `row.get(key)` over step 05's columns, on both sides of the sample
/// columns: a sample column of the same name holds a genotype and never
/// stands in for one.
fn meta<'a>(row: &'a DictRow, key: &str) -> Option<Option<&'a str>> {
    row.get_outside(key, SAMPLES.0, SAMPLES.1)
}

/// `row[key]` over step 05's columns ([`meta`]).
fn meta_at<'a>(row: &'a DictRow, key: &str) -> Result<Option<&'a str>, String> {
    meta(row, key).ok_or_else(|| super::util::key_error(key))
}

/// `row.get(key) or default` over step 05's columns ([`meta`]).
fn meta_or(row: &DictRow, key: &str, default: &str) -> String {
    match meta(row, key).flatten() {
        Some(v) if !v.is_empty() => v.to_owned(),
        _ => default.to_owned(),
    }
}

fn projected_deletion(row: &DictRow) -> Option<bool> {
    match meta(row, "OG_Projected_deletion").flatten() {
        Some("yes") => Some(true),
        Some("no") => Some(false),
        _ => None,
    }
}

/// Older deletion rows may have either start convention. Treat their first
/// base as affected to keep an ambiguous boundary out of an opted-out result.
fn deletion_start_is_inclusive(projected: Option<bool>, kind: &str) -> bool {
    projected.unwrap_or_else(|| kind.eq_ignore_ascii_case("DEL"))
}

/// `n` SVs, counted.
fn svs(n: i128) -> String {
    format!("{n} {}", if n == 1 { "SV" } else { "SVs" })
}

/// What AnnotSV classes: its README ranks only gains and losses of a known
/// type, with `NA` for the rest, and leaves out a call under `-SVminSize`
/// (50 bp unless set, and step 05 does not set it). An insertion, an
/// inversion, a breakend or a small call has no class on a good run too.
pub const CLASS_SCOPE: &str =
    "AnnotSV gives a class only to deletions and duplications of 50 bp or more";

/// How many of the `input` SVs have no class, when there are any: those
/// AnnotSV left `unannotated` and, when the status counts the `classified`
/// ones, those it annotated without a class (ACMG_class NA). The reports,
/// the live site, the chart and the checks that read the deletions all say
/// it in these words.
fn unclassified_text(input: i128, unannotated: i128, classified: Option<i128>) -> Option<String> {
    let total = svs(input);
    let Some(classified) = classified else {
        return (unannotated > 0)
            .then(|| format!("AnnotSV left {unannotated} of {total} unannotated, with no class"));
    };
    let none = input - classified;
    (none > 0).then(|| {
        let unranked = (none - unannotated).max(0);
        format!(
            "AnnotSV gave no class to {none} of {total} ({unranked} annotated without a class, \
             {unannotated} unannotated)"
        )
    })
}

/// `unclassified_text` of an AnnotSV section's data. With a `table_note`
/// the counts are of a run the table may not belong to: the note stands
/// instead.
pub fn annotsv_unclassified(data: &Value) -> Option<String> {
    if field(data, "table_note").is_some_and(truthy) {
        return None;
    }
    let n = |key: &str| match field(data, key) {
        Some(Value::Int(n)) => Some(*n),
        _ => None,
    };
    unclassified_text(
        n("input_svs")?,
        n("unannotated_svs").unwrap_or(0),
        n("classified_svs"),
    )
}

/// Why a saved summary's class 4-5 count of 0 is no screen: it was saved
/// before the collector kept AnnotSV's status.
pub const SAVED_WITHOUT_STATUS: &str = "this summary was saved before AnnotSV's classification \
status was kept, so its 0 cannot tell no class 4-5 SV from no classification: collect the summary \
again (og summary collect)";

/// Why an AnnotSV section has no class 4-5 count, when it has none. A
/// summary saved before the collector kept AnnotSV's status (no
/// `annotsv_status`, no `unavailable`) with a count of 0, no row and no SV
/// moved out of class 4 or 5 has none either: the collector of that time
/// wrote 0 for a run AnnotSV never classified ([`SAVED_WITHOUT_STATUS`]).
pub fn annotsv_unavailable(data: &Value) -> Option<String> {
    if let Some(Value::Str(why)) = field(data, "unavailable").filter(|v| truthy(v)) {
        return Some(why.clone());
    }
    let empty = |key| field(data, key).is_none_or(|v| !truthy(v));
    (field(data, "annotsv_status").is_none_or(|v| *v == Value::Null)
        && field(data, "count") == Some(&Value::Int(0))
        && empty("rows")
        && empty("downgraded"))
    .then(|| SAVED_WITHOUT_STATUS.to_owned())
}

fn field<'a>(data: &'a Value, key: &str) -> Option<&'a Value> {
    match data {
        Value::Object(m) => m.get(key),
        _ => None,
    }
}

/// Step 05's `<sample>_annotsv_status.tsv` (`bin/annotsv-status`): whether
/// AnnotSV classified its input, and the SV counts.
#[derive(Default)]
pub struct AnnotsvStatus {
    pub status: String,
    pub input_svs: Option<i128>,
    pub unannotated_svs: Option<i128>,
    /// The full rows with a class 1 to 5; `None` in a status file written
    /// before the column existed.
    pub classified_svs: Option<i128>,
}

impl AnnotsvStatus {
    /// A status that gives no counts.
    fn only(status: &str) -> Self {
        AnnotsvStatus {
            status: status.to_owned(),
            ..Self::default()
        }
    }

    /// AnnotSV classified the SVs, or had none to classify: an empty
    /// class 4 and 5 table is then a real zero.
    pub fn classified(&self) -> bool {
        matches!(self.status.as_str(), "classified" | "no_input")
    }

    /// The input SVs a run that classified others gave no class
    /// (`unclassified_text`).
    pub fn unclassified(&self) -> Option<String> {
        unclassified_text(
            self.input_svs?,
            self.unannotated_svs.unwrap_or(0),
            self.classified_svs,
        )
    }

    /// Why there is no class 4 and 5 count. It gives the numbers and what
    /// AnnotSV classes, and does not call the run failed: an input that
    /// holds only SVs AnnotSV does not class reads the same.
    pub fn why_unavailable(&self) -> String {
        let Some(n) = self.input_svs else {
            return NO_TABLE.to_owned();
        };
        let without = match self.unannotated_svs {
            Some(left) if left < n => {
                format!(
                    " ({} annotated without a class, {left} unannotated)",
                    n - left
                )
            }
            _ => String::new(),
        };
        format!(
            "AnnotSV gave a class to 0 of {}{without}; {CLASS_SCOPE}",
            svs(n)
        )
    }
}

/// Reads step 05's AnnotSV status table.
pub fn annotsv_status(path: &str) -> Result<AnnotsvStatus, String> {
    let text = std::fs::read_to_string(path).map_err(|e| crate::os_error(&e, path))?;
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let row: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    let cell = |name: &str| {
        head.iter()
            .position(|h| *h == name)
            .and_then(|i| row.get(i).copied())
            .filter(|v| !v.is_empty())
    };
    let number = |name: &str| cell(name).and_then(|v| pycompat::num::parse_int(v).ok());
    let Some(status) = cell("status") else {
        return Err(format!("{} has no status", base(path)));
    };
    Ok(AnnotsvStatus {
        status: status.to_owned(),
        input_svs: number("input_svs"),
        unannotated_svs: number("unannotated_svs"),
        classified_svs: number("classified_svs"),
    })
}

/// What a run from before step 05 wrote a status file shows, from the
/// AnnotSV input and table it kept.
enum Kept {
    /// The status `bin/annotsv-status` would give.
    Status(AnnotsvStatus),
    /// The input of this many SVs is there, and no table.
    NoTable(i128),
    /// The table is older than the input, so it may be an earlier run's:
    /// step 05 did not yet delete it before AnnotSV ran. It may also be this
    /// run's, in a folder copied without its file times.
    OlderTable,
}

/// Whether the ANNOTSV task of the Nextflow pipeline published the folder
/// `dir`: it left its `versions.yml` there, which step 05 never writes, and
/// no `run-all.sh` ran on the sample. One task wrote the input and the table
/// together, so they belong to one run whatever their times: v1.0.0 and
/// v1.0.1 published copies without the files' times, the table first.
fn nextflow_published(dir: &str, index: &FolderIndex) -> bool {
    let sample = dir.rsplit_once('/').map_or(".", |x| x.0);
    companion(&crate::join(dir, "versions.yml"), index).is_some_and(|text| {
        text.lines().any(|l| {
            l.trim_end()
                .trim_end_matches([':', '"'])
                .ends_with("ANNOTSV")
        })
    }) && !index.is_file(crate::join(sample, "logs/run_status.tsv"))
}

/// The text of a file beside the checked table, `None` when it cannot be
/// read. One that `index` refuses counts as absent: a link to another
/// sample's file says nothing of this one.
fn companion(path: &str, index: &FolderIndex) -> Option<String> {
    index
        .is_file(path)
        .then(|| std::fs::read_to_string(path).ok())?
}

/// [`Kept`] of the AnnotSV folder `dir`; `None` without the input.
fn annotsv_kept(dir: &str, sample: &str, index: &FolderIndex) -> Option<Kept> {
    let input = crate::join(dir, &format!("{sample}_annotsv_input.vcf"));
    let time = |path: &str| std::fs::metadata(path).ok()?.modified().ok();
    let input_svs = companion(&input, index)?
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .count();
    let n = |v: usize| i128::try_from(v).ok();
    if input_svs == 0 {
        return Some(Kept::Status(AnnotsvStatus {
            status: "no_input".to_owned(),
            input_svs: Some(0),
            unannotated_svs: Some(0),
            classified_svs: Some(0),
        }));
    }
    let table = crate::join(dir, &format!("{sample}_sv_annotated.tsv"));
    let text = companion(&table, index).unwrap_or_default();
    if text.is_empty() {
        return Some(Kept::NoTable(n(input_svs)?));
    }
    if time(&table)
        .zip(time(&input))
        .is_some_and(|(table, input)| table < input)
        && !nextflow_published(dir, index)
    {
        return Some(Kept::OlderTable);
    }
    let mut lines = text.lines();
    let head: Vec<String> = (lines.next().unwrap_or_default().split('\t'))
        .map(str::to_owned)
        .collect();
    // A sample can have the name of a column.
    let samples = between(&head, SAMPLES.0, SAMPLES.1);
    let column = |name: &str| (0..head.len()).find(|i| !samples.contains(i) && head[*i] == name);
    let (mode, class) = (column("Annotation_mode"), column("ACMG_class"));
    let (mut annotated, mut classified) = (0, 0);
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        if mode.and_then(|i| cells.get(i)) == Some(&"full") {
            annotated += 1;
            let value = class
                .and_then(|i| cells.get(i))
                .copied()
                .unwrap_or_default();
            if matches!(value, "1" | "2" | "3" | "4" | "5") {
                classified += 1;
            }
        }
    }
    let status = if classified == 0 {
        "unavailable"
    } else {
        "classified"
    };
    Some(Kept::Status(AnnotsvStatus {
        status: status.to_owned(),
        input_svs: n(input_svs),
        unannotated_svs: n(input_svs.saturating_sub(annotated)),
        classified_svs: n(classified),
    }))
}

/// How step 05's checked class 4 and 5 table reads.
#[derive(Default)]
pub struct AnnotsvScreen {
    /// AnnotSV's status. `unverified`, with the counts the folder gives,
    /// when what the folder holds does not fit the table.
    pub status: Option<AnnotsvStatus>,
    /// Why an empty table is no class 4 and 5 screen.
    pub unavailable: Option<String>,
    /// Why the rows of the table may be from an earlier run. They are shown
    /// all the same: a class 4 or 5 SV is never hidden for a file's time.
    pub doubt: Option<String>,
}

/// What every [`AnnotsvScreen::doubt`] ends with.
pub const EARLIER_RUN: &str = "may be from an earlier run";

// Why the folder does not vouch for the rows of its class 4 and 5 table.
const OLDER_TABLE: &str = "AnnotSV's table is older than its input";
const NO_ANNOTSV_TABLE: &str = "This run kept AnnotSV's input but no table from AnnotSV";
const NO_SV_IN: &str = "AnnotSV's input holds no SV";
const STATUS_NO_CLASS: &str = "AnnotSV's status says that no SV got a class";
const TABLE_NO_CLASS: &str = "AnnotSV's table gives no SV a class";

/// Reads how the checked class 4 and 5 table at `checked` stands: AnnotSV's
/// status comes from the status file beside it or, for a run from before
/// that file, from the run's AnnotSV input and table. A table with rows is
/// always shown, with a doubt when the status does not fit it. A table with
/// no row is a zero only when AnnotSV classified the SVs or had none: og sv
/// postfilter wrote its header alone when AnnotSV wrote no table.
///
/// Without `secondary_findings` the rows the opt-out withholds do not count:
/// the table reads as it does without them, so nothing tells that one was
/// there.
///
/// A file beside the table that `index` refuses counts as absent.
pub fn annotsv_screen(
    checked: &str,
    sample: &str,
    index: &FolderIndex,
    secondary_findings: bool,
) -> Result<AnnotsvScreen, String> {
    let dir = checked.rsplit_once('/').map_or("", |x| x.0);
    let blank = std::fs::metadata(checked).map_or(0, |m| m.len()) == 0;
    let has_rows = !blank
        && table(checked, false)?
            .rows
            .iter()
            .any(|row| secondary_findings || !annotsv_row_is_withheld(row));
    let file = crate::join(dir, &format!("{sample}_annotsv_status.tsv"));
    let from_file = index.is_file(&file);
    let kept = if from_file {
        Some(Kept::Status(annotsv_status(&file)?))
    } else {
        annotsv_kept(dir, sample, index)
    };
    let (status, against) = match kept {
        None => (None, None),
        Some(Kept::OlderTable) => (Some(AnnotsvStatus::only("unverified")), Some(OLDER_TABLE)),
        Some(Kept::NoTable(n)) => (
            Some(AnnotsvStatus {
                input_svs: Some(n),
                unannotated_svs: Some(n),
                classified_svs: Some(0),
                ..AnnotsvStatus::only("unavailable")
            }),
            Some(NO_ANNOTSV_TABLE),
        ),
        Some(Kept::Status(st)) => {
            let against = match st.status.as_str() {
                "classified" => None,
                "no_input" => Some(NO_SV_IN),
                _ if from_file => Some(STATUS_NO_CLASS),
                _ => Some(TABLE_NO_CLASS),
            };
            (Some(st), against)
        }
    };
    if !has_rows {
        return Ok(AnnotsvScreen::without_rows(status, against, blank));
    }
    Ok(match against {
        Some(why) => AnnotsvScreen {
            status: status.map(|st| AnnotsvStatus {
                status: "unverified".to_owned(),
                ..st
            }),
            unavailable: None,
            doubt: Some(format!("{why}{SO_EARLIER}{EARLIER_RUN}")),
        },
        // Without a status the rows show that AnnotSV gave classes.
        None => AnnotsvScreen {
            status: status.or_else(|| Some(AnnotsvStatus::only("classified"))),
            ..Default::default()
        },
    })
}

/// The fields of the AnnotSV section that say how the table reads.
const SCREEN_FIELDS: [&str; 6] = [
    "annotsv_status",
    "input_svs",
    "unannotated_svs",
    "classified_svs",
    "unavailable",
    "table_note",
];

/// Joins what speaks against the rows and [`EARLIER_RUN`].
const SO_EARLIER: &str = ", so the class 4-5 table ";

impl AnnotsvScreen {
    /// A class 4 and 5 table without a row to show, beside the folder's
    /// `status` and what it has `against` the table; `blank` when the file
    /// is empty (0 bytes).
    fn without_rows(status: Option<AnnotsvStatus>, against: Option<&str>, blank: bool) -> Self {
        let unavailable = match (&status, against) {
            (None, _) => Some(if blank { NO_TABLE } else { NO_STATUS }.to_owned()),
            (_, Some(OLDER_TABLE)) => Some(format!(
                "AnnotSV's classification cannot be checked: {OLDER_TABLE}, so it {EARLIER_RUN}, \
                 and the class 4-5 table holds no row"
            )),
            (Some(st), Some(NO_ANNOTSV_TABLE)) => Some(format!(
                "AnnotSV's classification cannot be checked: this run kept AnnotSV's input ({}) \
                 but no table from AnnotSV",
                svs(st.input_svs.unwrap_or(0))
            )),
            (Some(st), _) => (!st.classified()).then(|| st.why_unavailable()),
        };
        AnnotsvScreen {
            status,
            unavailable,
            doubt: None,
        }
    }

    /// The [`SCREEN_FIELDS`] of the AnnotSV section.
    fn fields(&self) -> Vec<(String, Value)> {
        let n = |v: Option<i128>| v.map_or(Value::Null, int);
        let mut out = Vec::new();
        if let Some(st) = &self.status {
            out.push(("annotsv_status".to_owned(), s(&st.status)));
            out.push(("input_svs".to_owned(), n(st.input_svs)));
            out.push(("unannotated_svs".to_owned(), n(st.unannotated_svs)));
            out.push(("classified_svs".to_owned(), n(st.classified_svs)));
        }
        if let Some(why) = &self.unavailable {
            out.push(("unavailable".to_owned(), s(why)));
        }
        if let Some(why) = &self.doubt {
            out.push(("table_note".to_owned(), s(why)));
        }
        out
    }
}

/// Whether the opt-out from secondary findings withholds this row of step
/// 05's class 4 and 5 table.
pub(in crate::collect) fn annotsv_row_is_withheld(row: &DictRow) -> bool {
    let cell = |key| meta(row, key).flatten().unwrap_or_default();
    let genes = cell("Gene_name");
    hides(genes)
        || (no_assigned_genes(genes)
            && hides_annotsv_span(
                cell("SV_chrom"),
                cell("SV_start"),
                cell("SV_end"),
                deletion_start_is_inclusive(projected_deletion(row), cell("SV_type")),
            ))
}

/// Why an empty (0-byte) class 4 and 5 table without a status is no screen.
const NO_TABLE: &str = "AnnotSV produced no classification table";

/// Why a header-only class 4 and 5 table without a status is no screen.
pub const NO_STATUS: &str = "AnnotSV's classification cannot be checked: this run kept no AnnotSV status, input or table, and its class 4-5 table holds only a header";

/// Step 05's class 4 and 5 SVs, each with the callers that support it from
/// step 22's consensus; a call step 05's rules set aside listed apart.
/// When AnnotSV produced no classification, or none can be shown
/// ([`annotsv_screen`]), the count is `null` and `unavailable` says why: an
/// absent result is not a screen that found no class 4 or 5 SV. Rows that
/// may be from an earlier run are shown, and `table_note` says so.
pub fn annotsv(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("annotsv/{}_sv_class4_5_checked.tsv", c.s())) else {
        return Ok(None);
    };
    let size = std::fs::metadata(&p.path).map_or(0, |m| m.len());
    let screen = annotsv_screen(&p.path, c.sample, c.index, c.secondary_findings)?;
    let unavailable = screen.unavailable.is_some();
    let mut t = if size > 0 && !unavailable {
        table(&p.path, false)?
    } else {
        super::util::Table {
            head: Vec::new(),
            rows: Vec::new(),
        }
    };
    // Before anything is read off the rows: a withheld one leaves no trace.
    if !c.secondary_findings {
        t.rows.retain(|row| !annotsv_row_is_withheld(row));
    }
    let need = [
        "SV_chrom",
        "SV_start",
        "SV_end",
        "SV_type",
        "ACMG_class",
        "Caller",
        "Exon_edge",
        "Population_AF",
        "Common",
    ];
    let samples = between(&t.head, SAMPLES.0, SAMPLES.1);
    let has = |k: &str| (0..t.head.len()).any(|c| !samples.contains(&c) && t.head[c] == k);
    if !t.rows.is_empty() && !need.iter().all(|k| has(k)) {
        let mut sorted = need.to_vec();
        sorted.sort_unstable();
        return Err(format!(
            "{} lacks a column of [{}]",
            base(&p.path),
            sorted
                .iter()
                .map(|k| crate::repr(k))
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }
    let mut cons = c.find1(format!("sv_merged/{}_sv_consensus.vcf.gz", c.s()));
    let mut cons_note = Value::Null;
    let support = match consensus_support(&t.rows, cons.as_ref().map(|f| f.path.as_str())) {
        Ok(x) => x,
        Err(e) => {
            let f = cons.take().map(|f| f.path).unwrap_or_default();
            let why = e.split_once(": ").map_or(e.as_str(), |x| x.1);
            cons_note = s(&format!("{} could not be read: {why}", base(&f)));
            consensus_support(&t.rows, None)?
        }
    };
    // Evidence columns belong to the metadata before FORMAT.
    let evidence_column = |name| {
        t.head
            .iter()
            .take_while(|key| *key != "FORMAT")
            .position(|key| key == name)
    };
    let benign_match = evidence_column(BENIGN_MATCH);
    let clinical_common = evidence_column(CLINICAL_COMMON);
    let clinical_common_exact = evidence_column(CLINICAL_COMMON_EXACT);
    let mut keep = Vec::new();
    let mut moved = Vec::new();
    for (r, (sp, callers, note)) in t.rows.iter().zip(support) {
        // A row cut short reads None there, as Python's DictReader gives it.
        let cell =
            |k: &str| -> Result<String, String> { Ok(meta_at(r, k)?.unwrap_or("None").to_owned()) };
        let cellv = |k: &str| -> Result<Value, String> { Ok(super::util::opt_s(meta_at(r, k)?)) };
        let af = match meta_at(r, "Population_AF")? {
            None | Some("") => Value::Null,
            Some(v) => pycompat::num::parse_float(v).map_or(Value::Null, Value::Float),
        };
        let genes: Vec<String> = meta_or(r, "Gene_name", "")
            .split(';')
            .filter(|g| !g.is_empty())
            .map(str::to_owned)
            .collect();
        let fmt = sample_format(r);
        let fmt_get = |k: &str| {
            fmt.get(k)
                .filter(|v| !v.is_empty())
                .map_or(Value::Null, |v| s(v))
        };
        let acmg = cell("ACMG_class")?;
        let support_callers = match &callers {
            Value::Str(x) if !x.is_empty() => strs(x.split(',')),
            _ => Value::Array(Vec::new()),
        };
        let row = Obj::new()
            .set(
                "sv",
                s(&format!(
                    "{}:{}-{}",
                    cell("SV_chrom")?,
                    cell("SV_start")?,
                    cell("SV_end")?
                )),
            )
            .set("type", cellv("SV_type")?)
            .set("gt", fmt_get("GT"))
            .set("ps", fmt_get("PS"))
            .set("length", s(&meta_or(r, "SV_length", "")))
            .set("acmg_class", cellv("ACMG_class")?)
            .set("genes", strs(&genes))
            .set("caller", cellv("Caller")?)
            .set("support", sp)
            .set("support_callers", support_callers)
            .set("exon_edge", cellv("Exon_edge")?)
            .set("exon_edge_detail", s(&meta_or(r, "Exon_edge_detail", "")))
            .set("population_af", af)
            .set("population_source", s(&meta_or(r, "Population_source", "")))
            .set("common", Value::Bool(meta_at(r, "Common")? == Some("yes")));
        let row = if let Some(projected) = projected_deletion(r) {
            row.set("projected_deletion", Value::Bool(projected))
        } else {
            row
        };
        let row = if let Some(note) = &note {
            row.set("support_note", s(note))
        } else {
            row
        };
        let evidence_value = |index| super::util::opt_s(r.cells().get(index).map(String::as_str));
        let row = if let Some(index) = benign_match {
            row.set("benign_match", evidence_value(index))
        } else {
            row
        };
        let row = if let Some(index) = clinical_common {
            row.set("clinical_common", evidence_value(index))
        } else {
            row
        };
        let row = if let Some(index) = clinical_common_exact {
            row.set("clinical_common_exact", evidence_value(index))
        } else {
            row
        };
        let row = row
            .set(
                "annotsv_class",
                match meta(r, "AnnotSV_class").flatten().filter(|v| !v.is_empty()) {
                    Some(v) => s(v),
                    None => cellv("ACMG_class")?,
                },
            )
            .set("rule", s(&meta_or(r, "Rule", "")))
            .set("rule_detail", s(&meta_or(r, "Rule_detail", "")));
        // A call step 05's rules set aside keeps its class 4 or 5 but is
        // listed apart, not counted.
        let set_aside = is_set_aside(
            meta(r, REVIEW_STATUS).map(|v| v.unwrap_or_default()),
            &acmg,
            meta(r, "AnnotSV_class").flatten(),
        );
        if matches!(acmg.as_str(), "4" | "5") && !set_aside {
            keep.push(row.val());
        } else {
            moved.push(row.val());
        }
    }
    let counts = annotsv_counts(&keep);
    let mut data = Obj::new()
        .set(
            "count",
            if unavailable {
                Value::Null
            } else {
                count(keep.len())
            },
        )
        .set("rows", Value::Array(keep))
        .set("downgraded", Value::Array(moved))
        .set("consensus", cons.map_or(Value::Null, |f| s(&f.rel)))
        .set("consensus_note", cons_note);
    data.0
        .extend(counts.map(|(key, value)| (key.to_owned(), value)));
    data.0.extend(screen.fields());
    Ok(Some((p, data.val())))
}

fn annotsv_counts(rows: &[Value]) -> [(&'static str, Value); 4] {
    let has = |row: &Value, key, value: &Value| matches!(row, Value::Object(fields) if fields.get(key) == Some(value));
    let single = rows.iter().filter(|r| has(r, "support", &int(1))).count();
    let edge = rows
        .iter()
        .filter(|r| has(r, "exon_edge", &s("yes")))
        .count();
    let edge_checked = !rows.iter().any(|r| has(r, "exon_edge", &s("not checked")));
    let common = rows
        .iter()
        .filter(|r| has(r, "common", &Value::Bool(true)))
        .count();
    [
        ("single_caller", count(single)),
        ("exon_edge", count(edge)),
        ("exon_edge_checked", Value::Bool(edge_checked)),
        ("common", count(common)),
    ]
}

fn saved_annotsv_is_withheld(row: &Value) -> bool {
    let Value::Object(fields) = row else {
        return false;
    };
    if let Some(Value::Array(genes)) = fields.get("genes")
        && genes
            .iter()
            .any(|v| matches!(v, Value::Str(gene) if hides(gene)))
    {
        return true;
    }
    let unnamed = match fields.get("genes") {
        None | Some(Value::Null) => true,
        Some(Value::Array(genes)) => genes
            .iter()
            .all(|v| matches!(v, Value::Str(gene) if no_assigned_genes(gene))),
        _ => false,
    };
    let Some(Value::Str(locus)) = fields.get("sv") else {
        return false;
    };
    let projected = match fields.get("projected_deletion") {
        Some(Value::Bool(value)) => Some(*value),
        _ => None,
    };
    let kind = match fields.get("type") {
        Some(Value::Str(value)) => value.as_str(),
        _ => "",
    };
    let inclusive = deletion_start_is_inclusive(projected, kind);
    unnamed
        && locus
            .rsplit_once(':')
            .and_then(|(chrom, range)| {
                range
                    .split_once('-')
                    .map(|(start, end)| (chrom, start, end))
            })
            .is_some_and(|(chrom, start, end)| hides_annotsv_span(chrom, start, end, inclusive))
}

/// Whether a report generated from this summary can show a secondary
/// AnnotSV row that the current guard would withhold.
pub fn saved_annotsv_has_withheld_spans(summary: &Value) -> bool {
    let data = ["sections", "annotsv", "data"]
        .into_iter()
        .try_fold(summary, field);
    data.is_some_and(|data| {
        ["rows", "downgraded"].into_iter().any(|key| {
            matches!(field(data, key), Some(Value::Array(rows)) if rows.iter().any(saved_annotsv_is_withheld))
        })
    })
}

/// Withhold secondary AnnotSV rows when the caller has no applicable opt-in.
/// Older summaries can carry the opt-out marker without the coordinate guard.
/// A section left without a row reads as the one collected without it
/// (`without_withheld_rows`).
pub fn prune_saved_annotsv(summary: &mut Value) {
    let Value::Object(root) = summary else {
        return;
    };
    let mut unavailable = false;
    if let Some(Value::Object(sections)) = root.get_mut("sections")
        && let Some(Value::Object(annotsv)) = sections.get_mut("annotsv")
        && let Some(Value::Object(data)) = annotsv.get_mut("data")
    {
        let mut withheld = false;
        if let Some(Value::Array(rows)) = data.get_mut("rows") {
            let before = rows.len();
            rows.retain(|row| !saved_annotsv_is_withheld(row));
            if rows.len() != before {
                withheld = true;
                let total = count(rows.len());
                let counts = annotsv_counts(rows);
                data.insert("count".into(), total);
                for (key, value) in counts {
                    if let Some(field) = data.get_mut(key) {
                        *field = value;
                    }
                }
            }
        }
        if let Some(Value::Array(rows)) = data.get_mut("downgraded") {
            let before = rows.len();
            rows.retain(|row| !saved_annotsv_is_withheld(row));
            withheld |= rows.len() != before;
        }
        let left = |key: &str| data.get(key).is_some_and(truthy);
        if withheld
            && !left("rows")
            && !left("downgraded")
            && let Some(screen) = without_withheld_rows(data)
        {
            for key in SCREEN_FIELDS {
                data.shift_remove(key);
            }
            unavailable = screen.unavailable.is_some();
            if unavailable {
                data.insert("count".into(), Value::Null);
            }
            data.extend(screen.fields());
        }
    }
    if unavailable && let Some(Value::Array(list)) = root.get_mut("not_assessed") {
        crate::collect::post::add_annotsv_not_assessed(list);
    }
}

/// How a saved AnnotSV section reads once its last row is withheld, when it
/// rested on that row: a status only the rows gave, or a `table_note`.
/// `None` when it stands without rows: AnnotSV's own counts, or a summary
/// from before the status was kept ([`SAVED_WITHOUT_STATUS`]).
fn without_withheld_rows(data: &indexmap::IndexMap<String, Value>) -> Option<AnnotsvScreen> {
    let n = |key: &str| match data.get(key) {
        Some(Value::Int(n)) => Some(*n),
        _ => None,
    };
    let Some(Value::Str(status)) = data.get("annotsv_status") else {
        return None;
    };
    let Some(Value::Str(note)) = data.get("table_note") else {
        return (status == "classified" && n("input_svs").is_none())
            .then(|| AnnotsvScreen::without_rows(None, None, false));
    };
    let against = note.split(SO_EARLIER).next();
    let status = match against {
        Some(OLDER_TABLE) => "unverified",
        Some(NO_SV_IN) => "no_input",
        _ => "unavailable",
    };
    let status = AnnotsvStatus {
        status: status.to_owned(),
        input_svs: n("input_svs"),
        unannotated_svs: n("unannotated_svs"),
        classified_svs: n("classified_svs"),
    };
    Some(AnnotsvScreen::without_rows(Some(status), against, false))
}

#[cfg(test)]
mod tests {
    use super::*;

    const REPORT_HEADER: &str = "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tExon_edge_detail\tPopulation_AF\tPopulation_source\tCommon\tAnnotSV_class\tRule\tRule_detail\n";
    const REPORT_ROWS: &str = concat!(
        "MantaDEL:1:0\t20\t1000\t5000\tDEL\t5\tmanta\tG1;G2;G3;G4;G5\tno\t\t\t\tno\t5\t\t\n",
        "NEARBY\t20\t3000\t7000\tDEL\t4\tmanta\tFIXG1\tyes\texon 1 and exon 3 edges\t0.05\tfixture\tyes\t4\t\t\n",
        "OTHER\t20\t3100\t7100\tDEL\t4\tmanta\tG9\tno\t\t\t\tno\t4\t\t\n",
    );
    const REPORT_LAST: &str = "RULE\t20\t50000\t55000\tDEL\t4\tmanta\tRULEG\tno\t\t\t\tno\t4\t\t\n";
    const REPORT_MOVED: &str = "RULE\t20\t50000\t55000\tDEL\t3\tmanta\tRULEG\tno\t\t\t\tno\t4\tig_tr_locus\tinside the IG locus\n";
    const REPORT_CONSENSUS: &str = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\n",
        "chr20\t3000\tCLUSTER\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=7000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:MantaDEL_1_0\t0/1:DEL:D1\n",
    );

    fn report_field<'a>(value: &'a Value, key: &str) -> &'a Value {
        let Value::Object(fields) = value else {
            panic!("expected an object for {key}: {value:?}");
        };
        &fields[key]
    }

    /// The AnnotSV section without `file_date`, the minute the table was
    /// written: two calls compared whole must not differ by the clock.
    fn undated_annotsv(summary: &Value) -> Value {
        let mut section = report_field(report_field(summary, "sections"), "annotsv").clone();
        let Value::Object(fields) = &mut section else {
            panic!("expected an object for annotsv: {section:?}");
        };
        assert!(fields.shift_remove("file_date").is_some());
        section
    }

    fn report_rows<'a>(data: &'a Value, key: &str) -> &'a [Value] {
        let Value::Array(rows) = report_field(data, key) else {
            panic!("expected rows in {key}");
        };
        rows
    }

    fn report_counts(data: &Value) -> [&Value; 4] {
        ["count", "single_caller", "exon_edge", "common"].map(|key| report_field(data, key))
    }

    #[test]
    fn annotsv_projected_deletion_withholds_last_base_of_secondary_gene() {
        use crate::collect::{Group, Input, collect};
        use crate::secondary_findings::{PREFERENCE, can_mark_annotsv_spans_filtered};
        use crate::testutil::Dir;

        let dir = Dir::new("annotsv-projected-opt-out");
        dir.put(
            "S/annotsv/S_sv_class4_5_checked.tsv",
            concat!(
                "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\tOG_Projected_deletion\n",
                "PROJECTED\tchr12\t51923361\t51923461\tDEL\t4\tmanta\t\tno\t\tno\tyes\n",
                "ANCHOR\t12\t51923361\t51923461\tDEL\t4\tmanta\t\tno\t\tno\tno\n",
            ),
        );
        let collect_summary = |opted_in| {
            dir.put(
                &format!("S/{PREFERENCE}"),
                if opted_in { "true\n" } else { "false\n" },
            );
            collect(&Input {
                sample: "S".into(),
                sample_dir: dir.path("S"),
                declared_sex: None,
                assets: dir.path("assets"),
                group: Group::C,
                tables: dir.path("bin"),
            })
            .unwrap()
            .to_json()
        };
        let check_rows = |summary: &Value, expected| {
            let section = report_field(report_field(summary, "sections"), "annotsv");
            assert_eq!(report_field(section, "state"), &s("ok"));
            let rows = report_rows(report_field(section, "data"), "rows");
            assert_eq!(rows.len(), expected);
            assert_eq!(
                report_field(rows.last().unwrap(), "sv"),
                &s("12:51923361-51923461")
            );
        };
        check_rows(&collect_summary(true), 2);
        let filtered = collect_summary(false);
        check_rows(&filtered, 1);
        assert!(can_mark_annotsv_spans_filtered(&filtered));
    }

    #[test]
    fn saved_annotsv_ambiguous_deletion_cannot_attest_span_filtering() {
        use crate::secondary_findings::can_mark_annotsv_spans_filtered;

        let mut saved = pycompat::json::loads(
            r#"{"secondary_findings":false,"sections":{
            "annotsv":{"state":"ok","data":{"count":3,"rows":[
                {"type":"DEL","sv":"chr12:51923361-51923461","genes":[]},
                {"type":"DEL","sv":"12:51923361-51923461","genes":[],"projected_deletion":true},
                {"type":"DEL","sv":"12:51923361-51923461","genes":[],"projected_deletion":false}
            ]}}
        }}"#,
        )
        .unwrap();
        assert!(!can_mark_annotsv_spans_filtered(&saved));
        prune_saved_annotsv(&mut saved);
        let annotsv = report_field(report_field(&saved, "sections"), "annotsv");
        let data = report_field(annotsv, "data");
        assert_eq!(report_field(data, "count"), &int(1));
        let [anchor] = report_rows(data, "rows") else {
            panic!("expected the unprojected anchor only");
        };
        assert_eq!(
            report_field(anchor, "projected_deletion"),
            &Value::Bool(false)
        );
        assert!(can_mark_annotsv_spans_filtered(&saved));
    }

    #[test]
    fn annotsv_report_payload_tracks_membership_and_rule_downgrades() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        let dir = Dir::new("annotsv-report-support");
        dir.put_gz("S/sv_merged/S_sv_consensus.vcf.gz", REPORT_CONSENSUS);
        let paired = |last: &str| {
            dir.put(
                "S/annotsv/S_sv_class4_5_checked.tsv",
                format!("{REPORT_HEADER}{REPORT_ROWS}{last}"),
            );
            let summary = collect(&Input {
                sample: "S".into(),
                sample_dir: dir.path("S"),
                declared_sex: None,
                assets: dir.path("assets"),
                group: Group::C,
                tables: dir.path("bin"),
            })
            .unwrap()
            .to_json();
            let section = report_field(report_field(&summary, "sections"), "annotsv");
            assert_eq!(report_field(section, "state"), &s("ok"));
            report_field(section, "data").clone()
        };
        let full = paired(REPORT_LAST);
        let moved = paired(REPORT_MOVED);
        let rows = report_rows(&full, "rows");
        let member = &rows[0];
        let nearby = &rows[1];
        let two_callers = report_field(member, "support") == &int(2)
            && report_field(member, "support_callers") == &strs(["manta", "delly"]);
        let one_caller = report_field(nearby, "support") == &int(1)
            && report_field(nearby, "support_callers") == &strs(["manta"]);
        let [total, single, edge, common] = report_counts(&full);
        let [after_total, after_single, after_edge, after_common] = report_counts(&moved);
        let downgraded = &report_rows(&moved, "downgraded")[0];

        // These checks read summary.json fields only; the text and HTML reports
        // render them, and og-render's own tests cover the labels. Keep every
        // migrated assertion visible in the control, even when several fail.
        let checks = [
            (
                "summary support and support_callers of a member",
                two_callers,
            ),
            (
                "summary single_caller, exon_edge and common counts",
                (single, edge, common) == (&int(3), &int(1), &int(1)),
            ),
            (
                "summary count with the single_caller, exon_edge and common counts",
                (total, single, edge, common) == (&int(4), &int(3), &int(1), &int(1)),
            ),
            (
                "summary sv, type, acmg_class and genes of the two-caller deletion",
                two_callers
                    && report_field(member, "sv") == &s("20:1000-5000")
                    && report_field(member, "type") == &s("DEL")
                    && report_field(member, "acmg_class") == &s("5")
                    && report_field(member, "genes") == &strs(["G1", "G2", "G3", "G4", "G5"]),
            ),
            (
                "summary support of a member and of a nearby non-member, with its caller",
                two_callers && one_caller && report_field(nearby, "caller") == &s("manta"),
            ),
            (
                "summary counts with exon_edge_checked",
                (total, single, edge, common) == (&int(4), &int(3), &int(1), &int(1))
                    && report_field(&full, "exon_edge_checked") == &Value::Bool(true),
            ),
            (
                "summary counts after excluding a downgraded call",
                (after_single, after_edge, after_common) == (&int(2), &int(1), &int(1)),
            ),
            (
                "summary counts and the downgraded row after a rule moved it",
                (after_total, after_single, after_edge, after_common)
                    == (&int(3), &int(2), &int(1), &int(1))
                    && report_field(downgraded, "sv") == &s("20:50000-55000")
                    && report_field(downgraded, "annotsv_class") == &s("4")
                    && report_field(downgraded, "acmg_class") == &s("3")
                    && report_field(downgraded, "rule") == &s("ig_tr_locus")
                    && report_rows(&moved, "rows")
                        .iter()
                        .all(|row| report_field(row, "sv") != &s("20:50000-55000")),
            ),
            (
                "summary exon_edge_detail, population and common fields of a row",
                report_field(nearby, "exon_edge_detail") == &s("exon 1 and exon 3 edges")
                    && report_field(nearby, "population_af") == &Value::Float(0.05)
                    && report_field(nearby, "population_source") == &s("fixture")
                    && report_field(nearby, "common") == &Value::Bool(true),
            ),
        ];
        let failed: Vec<&str> = checks
            .into_iter()
            .filter_map(|(name, passed)| (!passed).then_some(name))
            .collect();
        assert!(failed.is_empty(), "failed report checks: {failed:#?}");
    }

    /// Step 05 now keeps AnnotSV's class and says `set aside: <rule>` in
    /// `Review_status`: such a row stays out of the count, listed apart
    /// with its own class; the same row with an empty status is counted.
    #[test]
    fn a_set_aside_call_keeps_its_class_and_stays_out_of_the_count() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        let dir = Dir::new("annotsv-review-status");
        let header = REPORT_HEADER.replace('\n', "\tReview_status\n");
        let rows: String = REPORT_ROWS
            .lines()
            .map(|line| format!("{line}\t\n"))
            .collect();
        let data = |status: &str| {
            dir.put(
                "S/annotsv/S_sv_class4_5_checked.tsv",
                format!(
                    "{header}{rows}RULE\t20\t50000\t55000\tDEL\t4\tmanta\tRULEG\tno\t\t\t\tno\t4\tig_tr_locus\tinside the IG locus\t{status}\n"
                ),
            );
            let summary = collect(&Input {
                sample: "S".into(),
                sample_dir: dir.path("S"),
                declared_sex: None,
                assets: dir.path("assets"),
                group: Group::C,
                tables: dir.path("bin"),
            })
            .unwrap()
            .to_json();
            report_field(
                report_field(report_field(&summary, "sections"), "annotsv"),
                "data",
            )
            .clone()
        };
        let aside = data("set aside: ig_tr_locus");
        assert_eq!(report_field(&aside, "count"), &int(3));
        let listed = report_rows(&aside, "downgraded");
        assert_eq!(listed.len(), 1);
        assert_eq!(report_field(&listed[0], "sv"), &s("20:50000-55000"));
        assert_eq!(report_field(&listed[0], "acmg_class"), &s("4"));
        assert_eq!(report_field(&listed[0], "annotsv_class"), &s("4"));
        assert_eq!(report_field(&listed[0], "rule"), &s("ig_tr_locus"));

        let kept = data("");
        assert_eq!(report_field(&kept, "count"), &int(4));
        assert!(report_rows(&kept, "downgraded").is_empty());
    }

    #[test]
    fn support_from_a_call_that_leaves_out_part_of_the_row_is_for_the_region_only() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        // Two 1 kb deletions offset by 400 bp share 600 bp: step 22 groups
        // them (overlap >= half the longer call), but Delly's call leaves
        // out the first 400 bp of Manta's, where an exon can lie. A Delly
        // call within a few bases of Manta's is support for the same loss.
        let dir = Dir::new("annotsv-support-region-only");
        dir.put_gz(
            "S/sv_merged/S_sv_consensus.vcf.gz",
            concat!(
                "##fileformat=VCFv4.2\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\n",
                "chr20\t1000\tE1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SUPP=2;SUPP_VEC=11\tGT:TY:ID:CO\t0/1:DEL:OFFSET:chr20_1000-chr20_2000\t0/1:DEL:D1:chr20_1400-chr20_2400\n",
                "chr20\t10000\tE2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=11000;SUPP=2;SUPP_VEC=11\tGT:TY:ID:CO\t0/1:DEL:SAME:chr20_10000-chr20_11000\t0/1:DEL:D2:chr20_10010-chr20_10995\n",
            ),
        );
        dir.put(
            "S/annotsv/S_sv_class4_5_checked.tsv",
            format!(
                "{REPORT_HEADER}{}{}",
                "OFFSET\t20\t1000\t2000\tDEL\t5\tmanta\tG1\tno\t\t\t\tno\t5\t\t\n",
                "SAME\t20\t10000\t11000\tDEL\t5\tmanta\tG2\tno\t\t\t\tno\t5\t\t\n",
            ),
        );
        let summary = collect(&Input {
            sample: "S".into(),
            sample_dir: dir.path("S"),
            declared_sex: None,
            assets: dir.path("assets"),
            group: Group::C,
            tables: dir.path("bin"),
        })
        .unwrap()
        .to_json();
        let section = report_field(report_field(&summary, "sections"), "annotsv");
        let rows = report_rows(report_field(section, "data"), "rows");
        let row = |sv: &str| {
            rows.iter()
                .find(|r| report_field(r, "sv") == &s(sv))
                .unwrap_or_else(|| panic!("no row {sv}"))
        };
        let offset = row("20:1000-2000");
        assert_eq!(report_field(offset, "support"), &int(2));
        assert_eq!(
            report_field(offset, "support_note"),
            &s(
                "support for the region only: delly's call leaves out 400 bp of this one, so it may not delete the same exons"
            )
        );
        let Value::Object(same) = row("20:10000-11000") else {
            panic!("a row is an object")
        };
        assert_eq!(same["support"], int(2));
        assert!(!same.contains_key("support_note"), "{same:?}");
    }

    #[test]
    fn the_benign_match_reaches_the_summary_only_when_step_05_wrote_it() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        let dir = Dir::new("annotsv-benign-match");
        let rows = |table: String| {
            dir.put("S/annotsv/S_sv_class4_5_checked.tsv", table);
            let summary = collect(&Input {
                sample: "S".into(),
                sample_dir: dir.path("S"),
                declared_sex: None,
                assets: dir.path("assets"),
                group: Group::C,
                tables: dir.path("bin"),
            })
            .unwrap()
            .to_json();
            let section = report_field(report_field(&summary, "sections"), "annotsv");
            report_rows(report_field(section, "data"), "rows").to_vec()
        };
        let head = REPORT_HEADER.replace("Common\t", "Common\tBenign_match\t");
        let with = rows(format!(
            "{head}{}{}",
            "NESTED\t20\t3000\t3500\tDEL\t4\tmanta\tG1\tno\t\t0.05\tgnomAD-SV_v4\tyes\tcontained\t4\t\t\n",
            "BLANK\t20\t9000\t9500\tDEL\t4\tmanta\tG2\tno\t\t\tno frequency data\tno\tnone\t4\t\t\n",
        ));
        let field = |r: &Value, k: &str| report_field(r, k).clone();
        assert_eq!(
            (field(&with[0], "benign_match"), field(&with[0], "common")),
            (s("contained"), Value::Bool(true)),
            "Common keeps its meaning beside the match"
        );
        assert_eq!(
            (
                field(&with[1], "population_af"),
                field(&with[1], "population_source"),
                field(&with[1], "benign_match")
            ),
            (Value::Null, s("no frequency data"), s("none"))
        );
        let without = rows(format!("{REPORT_HEADER}{REPORT_LAST}"));
        let Value::Object(m) = &without[0] else {
            panic!("a row is an object")
        };
        assert!(!m.contains_key("benign_match"), "{m:?}");
    }

    #[test]
    fn summary_reviews_similar_structural_events_and_excludes_only_exact_common_events() {
        use crate::collect::{Group, Input, post};
        use crate::testutil::Dir;

        let d = Dir::new("annotsv-clinical-common");
        d.put(
            "S/annotsv/S_sv_class4_5_checked.tsv",
            concat!(
                "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tPopulation_source\tCommon\tBenign_match\tClinical_common\tClinical_common_exact\tSource_filter\tDisrupted_genes\tFORMAT\tS\n",
                "MIXED\t20\t1000\t9000\tDEL\t4\tmanta\tLDLR\tno\t0.05\tfixture\tyes\tsame\tunknown\tunknown\tPASS\tLDLR\tGT\t0/1\n",
                "SHIFTED\t20\t41000\t49000\tDEL\t4\tmanta\tLDLR\tno\t\tno frequency data\tno\tnone\tyes\tno\tPASS\tLDLR\tGT\t0/1\n",
                "EXACT\t20\t51000\t59000\tDEL\t4\tmanta\tLDLR\tno\t\tfixture\tno\tsame\tyes\tyes\tPASS\tLDLR\tGT\t0/1\n",
                "NO_MATCH\t20\t61000\t69000\tDEL\t4\tmanta\tLDLR\tno\t\tfixture\tno\tnone\tno\tno\tPASS\tLDLR\tGT\t0/1\n",
            ),
        );
        d.put(
            "assets/acmg_sf.tsv",
            "gene\tinheritance\treport_if\tsv_cn\tsv_regions\tvariants\tseverity\ttable_text\tnote\nLDLR\tSD\tany\tyes\t.\t.\t.\tAll P and LP\t.\n",
        );
        d.put(
            "S/clinvar/S_clinvar_hits.vcf",
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        );
        let summary = post::collect(&Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: d.path("assets"),
            group: Group::All,
            tables: d.path("bin"),
        })
        .unwrap();
        let sections = report_field(&summary, "sections");
        let sf = report_field(report_field(sections, "acmg_sf"), "data");
        let variants: Vec<_> = report_rows(sf, "structural")
            .iter()
            .map(|row| report_field(row, "variant"))
            .collect();
        assert_eq!(variants, [&s("DEL chr20:61000-69000")]);
        let review = report_rows(sf, "not_reported");
        let review_variants: Vec<_> = review
            .iter()
            .map(|row| report_field(row, "variant"))
            .collect();
        assert_eq!(
            review_variants,
            [&s("DEL chr20:1000-9000"), &s("DEL chr20:41000-49000")]
        );
        assert!(format!("{:?}", report_field(&review[0], "reason")).contains("incomplete"));
        assert!(
            format!("{:?}", report_field(&review[1], "reason"))
                .contains("similar common structural variant")
        );
        let annotsv = report_field(report_field(sections, "annotsv"), "data");
        let rows = report_rows(annotsv, "rows");
        assert_eq!(report_field(annotsv, "common"), &int(1));
        assert_eq!(report_field(&rows[0], "population_af"), &Value::Float(0.05));
        assert_eq!(report_field(&rows[0], "common"), &Value::Bool(true));
        assert_eq!(report_field(&rows[0], "clinical_common"), &s("unknown"));
        assert_eq!(report_field(&rows[1], "clinical_common"), &s("yes"));
    }

    #[test]
    fn legacy_annotsv_samples_named_like_evidence_keep_the_common_gate() {
        use crate::collect::{Group, Input, post};
        use crate::testutil::Dir;

        let d = Dir::new("annotsv-legacy-evidence-name");
        d.put(
            "assets/acmg_sf.tsv",
            "gene\tinheritance\treport_if\tsv_cn\tsv_regions\tvariants\tseverity\ttable_text\tnote\nLDLR\tSD\tany\tyes\t.\t.\t.\tAll P and LP\t.\n",
        );
        d.put(
            "S/clinvar/S_clinvar_hits.vcf",
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        );
        let mut failures = Vec::new();
        for sample_column in ["Clinical_common", "Benign_match"] {
            d.put(
                "S/annotsv/S_sv_class4_5_checked.tsv",
                format!(
                    "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tPopulation_source\tCommon\tFORMAT\t{sample_column}\n{}",
                    concat!(
                        "OLD1\t20\t1000\t9000\tDEL\t4\tmanta\tLDLR\tno\t0.05\tfixture\tyes\tGT\t0/1\n",
                        "OLD2\t20\t11000\t19000\tDEL\t4\tmanta\tLDLR\tno\t0.05\tfixture\tyes\tGT\t0/1\n",
                        "OLD3\t20\t21000\t29000\tDEL\t4\tmanta\tLDLR\tno\t0.05\tfixture\tyes\tGT\t0/1\n",
                    ),
                ),
            );
            let summary = post::collect(&Input {
                sample: "S".into(),
                sample_dir: d.path("S"),
                declared_sex: None,
                assets: d.path("assets"),
                group: Group::All,
                tables: d.path("bin"),
            })
            .unwrap();
            let sections = report_field(&summary, "sections");
            let sf = report_field(report_field(sections, "acmg_sf"), "data");
            let findings = report_rows(sf, "structural").len();
            if findings != 0 {
                failures.push(format!(
                    "{sample_column}: {findings} ACMG SV findings, expected 0"
                ));
            }
            let annotsv = report_field(report_field(sections, "annotsv"), "data");
            let rows = report_rows(annotsv, "rows");
            assert_eq!(rows.len(), 3);
            for row in rows {
                assert_eq!(report_field(row, "common"), &Value::Bool(true));
                assert_eq!(report_field(row, "gt"), &s("0/1"));
                let Value::Object(fields) = row else {
                    panic!("an AnnotSV row is an object");
                };
                if fields.contains_key("clinical_common") || fields.contains_key("benign_match") {
                    failures.push(format!("{sample_column}: sample was copied into evidence"));
                }
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    }

    /// `table` with a sample column: after its last column, where step 05
    /// writes it (`end`), or in AnnotSV's own order, between FORMAT and
    /// Annotation_mode with most of step 05's columns after them.
    fn with_sample(table: &str, sample: &str, end: bool) -> String {
        table
            .lines()
            .enumerate()
            .map(|(i, l)| {
                let (format, gt, mode) = match i {
                    0 => ("FORMAT", sample, "Annotation_mode"),
                    _ => ("GT", "0/1", "full"),
                };
                let mut cells: Vec<&str> = l.split('\t').collect();
                if end {
                    cells.extend([format, gt]);
                } else {
                    cells.splice(5..5, [format, gt, mode]);
                }
                cells.join("\t") + "\n"
            })
            .collect()
    }

    /// The table step 05's own tool wrote (its frozen output, synthetic
    /// calls), read whole: as it is, in AnnotSV's column order, and with the
    /// sample named like step 05's last column.
    #[test]
    fn step_05s_own_table_is_read_whole_whatever_the_sample_is_called() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        let table = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/parity/golden/sv-postfilter/rules/out.tsv"
        ));
        let head = table.lines().next().unwrap();
        let bare = head.strip_suffix("\tReview_status\tFORMAT\tS1").unwrap();
        assert!(bare.ends_with("\tRule\tRule_detail"), "{bare}");
        let dir = Dir::new("annotsv-step-05-table");
        let section = |text: String| {
            dir.put("S/annotsv/S_sv_class4_5_checked.tsv", text);
            let summary = collect(&Input {
                sample: "S".into(),
                sample_dir: dir.path("S"),
                declared_sex: None,
                assets: dir.path("assets"),
                group: Group::C,
                tables: dir.path("bin"),
            })
            .unwrap()
            .to_json();
            undated_annotsv(&summary)
        };
        let want = section(table.to_owned());
        assert_eq!(report_field(&want, "state"), &s("ok"), "{want:?}");
        let data = report_field(&want, "data");
        assert_eq!(
            (
                report_rows(data, "rows").len(),
                report_rows(data, "downgraded").len()
            ),
            (10, 8)
        );
        // The same rows without FORMAT and the sample, to place them again.
        let plain: String = table
            .lines()
            .map(|l| {
                let cells: Vec<&str> = l.split('\t').collect();
                cells[..cells.len() - 2].join("\t") + "\n"
            })
            .collect();
        let renamed = table.replacen("\tFORMAT\tS1\n", "\tFORMAT\tReview_status\n", 1);
        let mut failures = Vec::new();
        if section(renamed) != want {
            failures.push("step 05's order, sample Review_status".to_owned());
        }
        // `with_sample` writes one genotype for all rows, so its two orders
        // are compared with each other.
        let end = section(with_sample(&plain, "S1", true));
        assert_eq!(report_field(&end, "state"), &s("ok"));
        for sample in ["S1", "Review_status"] {
            if section(with_sample(&plain, sample, false)) != end {
                failures.push(format!("AnnotSV's order, sample {sample}"));
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    }

    /// A sample column after FORMAT holds a genotype. One named
    /// `Review_status` or `AnnotSV_class` never sets a class 4 or 5 call
    /// aside, with or without step 05's own column of that name.
    #[test]
    fn a_sample_named_like_a_set_aside_column_does_not_set_a_call_aside() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        let dir = Dir::new("annotsv-sample-review-status");
        let head = "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tPopulation_source\tCommon";
        let row = "KEEP\t20\t50000\t55000\tDEL\t4\tmanta\tKEEPG\tno\t\t\tno";
        let mut failures = Vec::new();
        for (meta_head, meta_row, sample) in [
            ("", "", "Review_status"),
            ("\tReview_status", "\t", "Review_status"),
            ("", "", "AnnotSV_class"),
            ("\tAnnotSV_class", "\t4", "AnnotSV_class"),
        ] {
            let text = format!("{head}{meta_head}\n{row}{meta_row}\n");
            for end in [true, false] {
                dir.put(
                    "S/annotsv/S_sv_class4_5_checked.tsv",
                    with_sample(&text, sample, end),
                );
                let summary = collect(&Input {
                    sample: "S".into(),
                    sample_dir: dir.path("S"),
                    declared_sex: None,
                    assets: dir.path("assets"),
                    group: Group::C,
                    tables: dir.path("bin"),
                })
                .unwrap()
                .to_json();
                let data = report_field(
                    report_field(report_field(&summary, "sections"), "annotsv"),
                    "data",
                );
                let kept = report_rows(data, "rows").len();
                let aside = report_rows(data, "downgraded").len();
                if report_field(data, "count") != &int(1) || (kept, aside) != (1, 0) {
                    failures.push(format!(
                    "metadata {meta_head:?}, sample {sample}, at the end {end}: count {:?}, {kept} kept, {aside} set aside",
                    report_field(data, "count")
                ));
                }
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    }

    /// Every column step 05 wrote is read outside the sample columns, in both
    /// places the table can hold them. A sample named like
    /// any of them, or like an optional column the table lacks, leaves the
    /// section as a sample of another name does; one named like a needed
    /// column the table lacks does not stand in for it.
    #[test]
    fn a_sample_named_like_any_step_05_column_changes_nothing() {
        use crate::collect::{Group, Input, collect};
        use crate::testutil::Dir;

        // OFFSET's second voter leaves out 400 bp of it (a support note), and
        // HIDDEN is a call the opt-out of secondary findings drops.
        let dir = Dir::new("annotsv-sample-shadow");
        dir.put(
            &format!("S/{}", crate::secondary_findings::PREFERENCE),
            "false\n",
        );
        dir.put_gz(
            "S/sv_merged/S_sv_consensus.vcf.gz",
            &format!("{REPORT_CONSENSUS}chr20\t1000\tE1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SUPP=2;SUPP_VEC=11\tGT:TY:ID:CO\t0/1:DEL:OFFSET:chr20_1000-chr20_2000\t0/1:DEL:D2:chr20_1400-chr20_2400\n"),
        );
        let section = |head: &str, rows: &str, sample: &str, end: bool| {
            dir.put(
                "S/annotsv/S_sv_class4_5_checked.tsv",
                with_sample(&format!("{head}{rows}"), sample, end),
            );
            let summary = collect(&Input {
                sample: "S".into(),
                sample_dir: dir.path("S"),
                declared_sex: None,
                assets: dir.path("assets"),
                group: Group::C,
                tables: dir.path("bin"),
            })
            .unwrap()
            .to_json();
            undated_annotsv(&summary)
        };
        let plain_rows = format!(
            "{REPORT_ROWS}{REPORT_LAST}{}{}",
            "OFFSET\t20\t1000\t2000\tDEL\t5\tmanta\tG1\tno\t\t\t\tno\t5\t\t\n",
            "HIDDEN\t12\t51923361\t51923461\tDEL\t4\tmanta\t\tno\t\t\t\tno\t4\t\t\n",
        );
        let full_head =
            REPORT_HEADER.replace('\n', "\tSV_length\tReview_status\tOG_Projected_deletion\n");
        let full_rows: String = plain_rows
            .lines()
            .map(|l| format!("{l}\t4000\t\tyes\n"))
            .collect();
        let mut failures = Vec::new();
        for (head, rows) in [
            (&full_head, &full_rows),
            (&REPORT_HEADER.to_owned(), &plain_rows),
        ] {
            for end in [true, false] {
                let want = section(head, rows, "SAMPLE", end);
                assert_eq!(report_field(&want, "state"), &s("ok"));
                let kept = report_rows(report_field(&want, "data"), "rows");
                assert_eq!(kept.len(), 5, "HIDDEN is dropped: {kept:?}");
                let Value::Object(offset) = &kept[4] else {
                    panic!("a row is an object")
                };
                assert!(offset.contains_key("support_note"), "{offset:?}");
                // A sample at the end cannot be told from a table without one when
                // it has the name of the column that ends the sample columns.
                let own = (!end).then_some("Annotation_mode");
                for name in full_head.trim_end().split('\t').chain(own) {
                    if section(head, rows, name, end) != want {
                        failures.push(format!(
                            "{} columns, sample {name}, at the end {end}",
                            head.split('\t').count()
                        ));
                    }
                }
            }
        }
        let no_common = REPORT_HEADER.replace("\tCommon", "");
        let no_common_rows: String = plain_rows
            .lines()
            .map(|l| {
                let mut cells: Vec<&str> = l.split('\t').collect();
                cells.remove(12);
                format!("{}\n", cells.join("\t"))
            })
            .collect();
        for end in [true, false] {
            let refused = section(&no_common, &no_common_rows, "Common", end);
            if !format!("{refused:?}").contains("lacks a column of") {
                failures.push("a sample named Common stood in for the missing column".to_owned());
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    }

    #[test]
    fn annotsv_summary_schema_declares_optional_evidence_enums() {
        let schema = pycompat::json::loads(include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/schema/summary.schema.json"
        )))
        .unwrap();
        let sections = report_field(report_field(&schema, "properties"), "sections");
        let annotsv = report_field(report_field(sections, "properties"), "annotsv");
        let section = &report_rows(annotsv, "allOf")[1];
        let data = report_field(report_field(section, "properties"), "data");
        let rows = report_field(report_field(data, "properties"), "rows");
        let row = report_field(rows, "items");
        let properties = report_field(row, "properties");
        let required = report_rows(row, "required");
        for (field, allowed) in [
            ("clinical_common", &["yes", "no", "unknown"][..]),
            ("clinical_common_exact", &["yes", "no", "unknown"][..]),
            (
                "benign_match",
                &["same", "contained", "none", ".", "not checked"][..],
            ),
        ] {
            assert!(!required.contains(&s(field)), "{field} must be optional");
            let values = report_rows(report_field(properties, field), "enum");
            assert!(!values.contains(&int(42)), "{field} must reject a number");
            assert_eq!(Value::Array(values.to_vec()), strs(allowed.iter().copied()));
        }
    }

    #[test]
    fn reports_and_two_hit_rules_use_the_original_member_id() {
        use crate::testutil::Dir;
        let d = Dir::new("sv-support");
        let checked = d.path("checked.tsv");
        let consensus = d.path("consensus.vcf");
        std::fs::write(
            &checked,
            concat!(
                "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n",
                "MantaDEL:1:0\t20\t1000\t5000\tDEL\t4\tmanta\tno\t\tno\n",
                "UNLISTED\t20\t2000\t6000\tDEL\t4\tmanta\tno\t\tno\n",
                ".\t20\t2000\t6000\tDEL\t4\tmanta\tno\t\tno\n",
            ),
        )
        .unwrap();
        std::fs::write(
            &consensus,
            concat!(
                "##fileformat=VCFv4.2\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\n",
                "chr20\t2000\tCLUSTER\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=6000;SUPP=2;SUPP_VEC=11\tGT:TY:ID\t0/1:DEL:MantaDEL_1_0\t0/1:DEL:D1\n",
            ),
        )
        .unwrap();
        let rows = table(&checked, false).unwrap().rows;
        let report = consensus_support(&rows, Some(&consensus)).unwrap();
        let two_hits = crate::collect::two_hits::read_annotsv(
            Some((checked, "checked.tsv".to_owned())),
            Some(consensus),
        )
        .unwrap()
        .unwrap();
        // A row with ID `.` cannot be matched to a member: its support is
        // not known (null), as without a consensus, never single caller.
        assert_eq!(
            (
                &report[..],
                two_hits[0].support,
                two_hits[1].support,
                two_hits[2].support
            ),
            (
                &[
                    (int(2), s("manta,delly"), None),
                    (int(1), s("manta"), None),
                    (Value::Null, Value::Null, None)
                ][..],
                Some(2),
                Some(1),
                None
            ),
        );
    }
}
