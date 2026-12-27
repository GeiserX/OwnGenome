//! The tables `cpic-report` reads beside the report: pypgx's summary, step
//! 36's consensus, the medication list, the inhibitor and contraindication
//! tables, and step 06's ClinVar hits. Each is read as Python's
//! `csv.DictReader(open(path), delimiter="\t")` reads it; a failure is the
//! exception Python would have raised, which the report quotes.

use crate::pyio::{PyErr, csv_error, lines, read_text, repr, universal_newlines};
use og_clinvar::{ARRAY_REVIEW, CallFloor, array_source, unverified_call};
use og_vcf::Gt;
use pycompat::csv::{DictReader, DictRow, Quoting};
use pycompat::text::{lower, split, strip};
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// The header (`None` for an empty input) and rows of a TSV text.
fn dict_rows(text: &str) -> Result<(Option<Vec<String>>, Vec<DictRow>), PyErr> {
    let mut reader = DictReader::new(lines(text), '\t', Quoting::Minimal);
    let header = reader
        .header()
        .map_err(|e| csv_error(&e))?
        .map(|h| h.names().to_vec());
    let rows = reader
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| csv_error(&e))?;
    Ok((header, rows))
}

/// The text of `path` without the lines that start with `#`.
fn uncommented(path: &str) -> Result<String, PyErr> {
    let text = read_text(path)?;
    Ok(text
        .split_inclusive('\n')
        .filter(|l| !l.starts_with('#'))
        .collect())
}

/// `row.get(key)`: `None` for a missing column or a short row.
pub fn cell<'a>(row: &'a DictRow, key: &str) -> Option<&'a str> {
    row.get(key).flatten()
}

/// `str(row.get(key, default))`: `default` for a missing column, `None` for
/// a short row.
pub fn cell_or(row: &DictRow, key: &str, default: &str) -> String {
    match row.get(key) {
        None => default.to_owned(),
        Some(None) => "None".to_owned(),
        Some(Some(c)) => c.to_owned(),
    }
}

/// `repr()` of a list of strings.
fn repr_list<S: AsRef<str>>(items: &[S]) -> String {
    let parts: Vec<String> = items.iter().map(|s| repr(s.as_ref())).collect();
    format!("[{}]", parts.join(", "))
}

/// `repr()` of a row's dict, extra cells under the key `None`.
fn repr_row(row: &DictRow) -> String {
    let mut parts: Vec<String> = row
        .iter()
        .map(|(k, v)| format!("{}: {}", repr(k), v.map_or_else(|| "None".to_owned(), repr)))
        .collect();
    if let Some(extra) = row.extra() {
        parts.push(format!("None: {}", repr_list(extra)));
    }
    format!("{{{}}}", parts.join(", "))
}

// --- pypgx ---------------------------------------------------------------

/// pypgx's call of a gene: diplotype, phenotype and copy-number call.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PypgxCall {
    pub diplotype: String,
    pub phenotype: String,
    /// The `CNV_call` column: pypgx's structural call of a BAM gene
    /// (`Normal`, `WholeDel1`, `Tandem2C`, ...), `N/A` or empty elsewhere.
    pub cnv: String,
}

impl PypgxCall {
    /// pypgx's copy-number call when it is one and not `Normal`: a deletion,
    /// duplication or hybrid the phenotype strings need not show.
    pub fn structural(&self) -> Option<&str> {
        let c = strip(&self.cnv, None);
        let none = c.is_empty()
            || c == "."
            || lower(c) == "normal"
            || lower(c).starts_with("n/a")
            || lower(c).starts_with("not called")
            || lower(c) == "indeterminate";
        (!none).then_some(c)
    }
}

/// `{gene: call}` from step 32's / PYPGX's summary TSV.
pub fn read_pypgx(path: &str) -> Result<HashMap<String, PypgxCall>, PyErr> {
    read_pypgx_with_marker(path).map(|(calls, _)| calls)
}

/// How the diplotype of a gene starts when pypgx's summary gives no result
/// for it that can be used: the reason follows, up to `)`. The comparison
/// reads such a gene as unresolved.
pub const PYPGX_NO_RESULT: &str = "not called (";

/// The diplotype of a gene that pypgx's summary lists in rows that differ:
/// no call.
pub const PYPGX_ROWS_DIFFER: &str = "not called (the rows of the gene differ)";

/// The same table, with the verified rs4244285-A dosage step 32 recorded
/// for CYP2C19.
///
/// The dosage is the `Core_dosage` column: exactly `0`, `1` or `2`, and
/// blank (or anything else) when step 32 verified none. `Defining_variants`
/// is display text; it is read only for a saved summary that predates the
/// `Core_dosage` column.
///
/// The header and the rows of a gene are read by the rules of
/// `og_steps::pgx_rules`, the ones step 36 and the summary use, so the
/// three readers give one answer for one table. A gene has no result
/// (a diplotype that starts with [`PYPGX_NO_RESULT`], and no cell of any
/// of its rows) when its rows differ in any column, whatever their order,
/// when its row holds a diplotype beside another status than `called`, and
/// when the header names a column twice. For CYP2C19 the review of its
/// core marker is then needed and no dosage is verified, so a row that
/// asks for the review is never dropped for another row.
pub(crate) fn read_pypgx_with_marker(
    path: &str,
) -> Result<(HashMap<String, PypgxCall>, Option<usize>), PyErr> {
    use og_steps::pgx_rules::Columns;
    use og_steps::pgx_rules::{GeneRows, pypgx_columns, pypgx_gene_rows, pypgx_uncalled_status};
    let (_, rows) = dict_rows(&read_text(path)?)?;
    let no_result = |gene: &str, why: &str| PypgxCall {
        diplotype: format!("{PYPGX_NO_RESULT}{why})"),
        phenotype: if gene == "CYP2C19" {
            crate::report::CYP2C19_REVIEW.to_owned()
        } else {
            String::new()
        },
        cnv: String::new(),
    };
    let mut out = HashMap::new();
    let mut core_dosage = None;
    let columns = match pypgx_columns(&rows) {
        Ok(columns) => columns,
        Err(why) => {
            // No cell can be read as a result. The genes the table names
            // are the cells under every column the header calls `Gene`,
            // wherever it stands: each of them has no result.
            let why = format!("the summary {why}");
            let names = rows.first().map_or(&[][..], |r| r.names());
            for r in &rows {
                for col in Columns::positions(names, "Gene") {
                    let gene = pypgx_gene(r.cells().get(col).map_or("", String::as_str));
                    if !gene.is_empty() {
                        out.insert(gene.clone(), no_result(&gene, &why));
                    }
                }
            }
            return Ok((out, None));
        }
    };
    let structured = columns.has("Core_dosage");
    for r in &rows {
        // The gene under its one name ([`pypgx_gene`]): the rows of
        // `cyp2c19` and `CYP2C19` are rows of one gene, and the result is
        // filed under the name every reader of the map asks for.
        let gene = pypgx_gene(columns.cell(r, "Gene"));
        if gene.is_empty() || out.contains_key(&gene) {
            continue;
        }
        let gene = gene.as_str();
        let row = match pypgx_gene_rows(&columns, &rows, gene) {
            GeneRows::One(row) => row,
            _ => {
                out.insert(
                    gene.to_owned(),
                    no_result(gene, "the rows of the gene differ"),
                );
                continue;
            }
        };
        if let Some(status) = pypgx_uncalled_status(&columns, row) {
            let why = if status.is_empty() {
                "its row has a diplotype and no status".to_owned()
            } else {
                format!("its row has the status {status}")
            };
            out.insert(gene.to_owned(), no_result(gene, &why));
            continue;
        }
        let get = |k| columns.cell(row, k);
        let phenotype = get("Phenotype");
        if gene == "CYP2C19" {
            core_dosage = if structured {
                match get("Core_dosage") {
                    "0" => Some(0),
                    "1" => Some(1),
                    "2" => Some(2),
                    _ => None,
                }
            } else if phenotype == crate::report::CYP2C19_REVIEW {
                match get("Defining_variants") {
                    "rs4244285-A observed (1 copy)" => Some(1),
                    "rs4244285-A observed (2 copies)" => Some(2),
                    _ => None,
                }
            } else {
                None
            };
        }
        out.insert(
            gene.to_owned(),
            PypgxCall {
                diplotype: get("Diplotype").to_owned(),
                phenotype: phenotype.to_owned(),
                cnv: get("CNV_call").to_owned(),
            },
        );
    }
    Ok((out, core_dosage))
}

/// The name of a gene as the map of pypgx's calls files it: without the
/// spaces around it and in upper case, as PharmCAT and step 32 write a
/// gene. `cyp2c19` is CYP2C19: the map has one entry for the two.
pub fn pypgx_gene(name: &str) -> String {
    og_steps::pgx_rules::gene_name(name)
}

/// pypgx's call of `gene` in the map of [`read_pypgx`], whatever the case
/// of `gene`.
pub fn pypgx_call<'a>(calls: &'a HashMap<String, PypgxCall>, gene: &str) -> Option<&'a PypgxCall> {
    calls.get(&pypgx_gene(gene))
}

/// A diplotype pypgx actually called. `Indeterminate` is no call, in any
/// case and in any form: pypgx writes it for a gene it could not call,
/// step 32 writes it for CYP2D6 when the depth check fails, and a
/// diplotype with an Indeterminate allele (`*1/Indeterminate`) names no
/// diplotype either. The rule is [`og_steps::pgx_rules::is_gene_call`],
/// the one summary.json counts with: two alleles, neither a no-call text
/// of [`og_steps::pgx_rules::NO_CALL`], and one diplotype, not pypgx's
/// `;`-joined list of possible ones. A CYP2D6 diplotype must also be one
/// of star alleles, as step 36 asks of it: `*4/*?` and `4/4` are no call
/// of pypgx to compare PharmCAT's with.
pub fn pypgx_called(gene: &str, diplotype: &str) -> bool {
    og_steps::pgx_rules::is_gene_call(gene, diplotype)
}

// --- step 36 -------------------------------------------------------------

/// One row of the consensus table `og pgx outside-calls` writes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConsensusRow {
    pub gene: String,
    pub result: String,
    /// Passed to PharmCAT as an outside call.
    pub passed: bool,
    pub reason: String,
    /// `None` when the table has no Evidence column.
    pub evidence: Option<String>,
    /// The row is not one step 36 writes: it is cut short (it has no cell
    /// under a column of the header), it holds no result or another
    /// outside-call value than `yes` or `no`, in a table that has the
    /// column, it passes on a result that is no call of its gene
    /// ([`og_steps::pgx_rules::is_passed_call`]), or the header names a
    /// column twice. It says nothing of its
    /// gene. A row with an empty reason is whole: its reader says that no
    /// reason was given.
    pub malformed: bool,
}

/// The columns of step 36's consensus table, in step 36's spelling.
const CONSENSUS_COLUMNS: [&str; 5] = ["Gene", "Result", "Outside_call", "Reason", "Evidence"];

/// The rows of step 36's consensus table that name a gene.
pub fn read_consensus(path: &str) -> Result<Vec<ConsensusRow>, PyErr> {
    parse_consensus(&read_text(path)?)
}

/// Parses the consensus from a snapshot of the table's contents.
///
/// The header is read as `og_steps::pgx_rules::Columns` reads it (a name
/// without the spaces around it, in any case), so `"Outside_call "` is the
/// column. A quoted gene name is the gene: the table is read as CSV.
pub fn parse_consensus(contents: &str) -> Result<Vec<ConsensusRow>, PyErr> {
    use og_steps::pgx_rules::Columns;
    let (_, rows) = dict_rows(&universal_newlines(contents))?;
    let columns = Columns::of(&rows, &CONSENSUS_COLUMNS);
    let twice = columns.is_err();
    let columns = columns.unwrap_or_default();
    let gene_cols = Columns::positions(rows.first().map_or(&[][..], |r| r.names()), "Gene");
    Ok(rows
        .iter()
        .flat_map(|r| {
            // The gene's name without the spaces around it, as every reader
            // of the table groups its rows: a row of `CYP2D6 ` is a row of
            // CYP2D6, and must not hide beside another one. Under a header
            // that names a column twice no cell is read as a result. Such a
            // row is a damaged row of every gene it names, under every
            // column the header calls `Gene`, wherever each stands: with
            // only the first one read, the order of two `Gene` columns
            // chose the gene, and an empty first cell dropped the row.
            let mut genes: Vec<&str> = Vec::new();
            if twice {
                for col in &gene_cols {
                    let gene = strip(r.cells().get(*col).map_or("", String::as_str), None);
                    if !gene.is_empty() && !genes.contains(&gene) {
                        genes.push(gene);
                    }
                }
            } else {
                let gene = columns.cell(r, "Gene");
                if !gene.is_empty() {
                    genes.push(gene);
                }
            }
            // The result, the reason and the evidence are read once, here,
            // without the spaces around them: every reader compares them,
            // stores them and looks at how a reason starts, and all must
            // see one text. `yes` is exactly `yes`.
            let raw = |key: &str| columns.get(r, key).flatten().unwrap_or("");
            let trimmed = |key: &str| columns.cell(r, key).to_owned();
            let outside = raw("Outside_call");
            let result = trimmed("Result");
            let blank = |key: &str| columns.has(key) && columns.cell(r, key).is_empty();
            // A row that ends before a column of the header.
            let short = CONSENSUS_COLUMNS
                .iter()
                .any(|key| columns.get(r, key) == Some(None));
            let row = ConsensusRow {
                gene: String::new(),
                passed: outside == "yes",
                reason: trimmed("Reason"),
                evidence: columns.has("Evidence").then(|| trimmed("Evidence")),
                malformed: twice
                    || short
                    || blank("Result")
                    || (columns.has("Outside_call") && !matches!(outside, "yes" | "no")),
                result,
            };
            genes
                .into_iter()
                .map(|gene| ConsensusRow {
                    gene: gene.to_owned(),
                    // A row that passes a call on names the call, a call
                    // of its gene: `yes` with no result (also in a table
                    // with no `Result` column), with a no-call text
                    // (`indeterminate`, `.`, `N/A`) or with an allele
                    // that is one (`*4/Indeterminate`) is no row step 36
                    // writes, and confirms no call.
                    malformed: row.malformed
                        || (row.passed && !og_steps::pgx_rules::is_passed_call(gene, &row.result)),
                    ..row.clone()
                })
                .collect::<Vec<_>>()
        })
        .collect())
}

/// The columns of step 36's table that the header of `contents` does not
/// have, read as [`parse_consensus`] reads the header. A table with no row
/// under its header has none of them: nothing in it can be read. None is
/// reported for a table that cannot be parsed or names a column twice,
/// which [`parse_consensus`] answers for.
pub fn consensus_missing_columns(contents: &str) -> Vec<&'static str> {
    let Ok((_, rows)) = dict_rows(&universal_newlines(contents)) else {
        return Vec::new();
    };
    match og_steps::pgx_rules::Columns::of(&rows, &CONSENSUS_COLUMNS) {
        Ok(columns) => CONSENSUS_COLUMNS
            .into_iter()
            .filter(|key| !columns.has(key))
            .collect(),
        Err(_) => Vec::new(),
    }
}

// --- medications and inhibitors ------------------------------------------

/// A strength and CPIC's activity-score factor for it, when it has one.
#[derive(Debug, Clone, PartialEq)]
pub struct Inhibition {
    pub strength: String,
    pub factor: Option<f64>,
}

/// `{(drug, gene): inhibition}` of the inhibitor table.
pub type Inhibitors = HashMap<(String, String), Inhibition>;

/// A drug name as the tables compare it: lower case, whitespace collapsed.
pub fn norm_drug(name: &str) -> String {
    split(&lower(name), None, None).join(" ")
}

/// A number from a cell, when it is a finite one.
fn finite(s: &str) -> Option<f64> {
    pycompat::num::parse_float(s).ok().filter(|x| x.is_finite())
}

/// The inhibitor table (`assets/pgx_inhibitors.tsv`); lines starting with
/// `#` are comments. A row without a drug, a gene or a strength, a factor
/// that is not a number, and a CYP2D6 row without a factor from 0 to 1 are
/// errors: CYP2D6 rows feed CPIC's activity-score rule.
pub fn read_inhibitors(path: &str) -> Result<Inhibitors, PyErr> {
    let (_, rows) = dict_rows(&uncommented(path)?)?;
    let mut out = HashMap::new();
    for r in &rows {
        let text = |k| strip(cell(r, k).unwrap_or(""), None);
        if ["Drug", "Gene", "Strength"]
            .iter()
            .any(|k| text(k).is_empty())
        {
            return Err(PyErr::value(format!(
                "{path}: a row has an empty or missing Drug, Gene or Strength cell"
            )));
        }
        let (drug, gene) = (text("Drug"), text("Gene"));
        let fac = text("Activity_score_factor");
        let factor = if matches!(fac, "" | "-") {
            None
        } else {
            finite(fac)
        };
        if !matches!(fac, "" | "-") && factor.is_none() {
            return Err(PyErr::value(format!(
                "{path}: {} has a factor that is not a number: {}",
                repr(drug),
                repr(fac)
            )));
        }
        if gene == "CYP2D6" && !factor.is_some_and(|f| (0.0..=1.0).contains(&f)) {
            return Err(PyErr::value(format!(
                "{path}: CYP2D6 row {} needs a factor from 0 to 1",
                repr(drug)
            )));
        }
        out.insert(
            (norm_drug(cell(r, "Drug").unwrap_or("")), gene.to_owned()),
            Inhibition {
                strength: text("Strength").to_owned(),
                factor,
            },
        );
    }
    Ok(out)
}

/// One line of a medication list: as written, and every drug name in it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Medication {
    pub text: String,
    /// The words of the line that can name a drug, lower case, in order,
    /// each once. Never empty.
    pub names: Vec<String>,
}

/// Words of a medication line that name no drug: units, dose forms and how
/// often it is taken.
const DOSE_WORDS: &[&str] = &[
    "mg", "mcg", "µg", "ug", "g", "kg", "ml", "l", "iu", "unit", "units", "%", "tablet", "tablets",
    "tab", "tabs", "capsule", "capsules", "cap", "caps", "er", "xr", "sr", "xl", "daily", "once",
    "twice", "a", "day", "per", "weekly", "morning", "evening", "night",
];

/// A word that is a dose, a unit or a frequency, not a drug: it starts with
/// a digit or a point (`20`, `400mg`, `.5`), or it is one of the dose words.
fn dose_word(w: &str) -> bool {
    w.starts_with(|c: char| c.is_ascii_digit() || c == '.') || DOSE_WORDS.contains(&w)
}

/// The parts of a hyphenated word that can name a drug, in order: each part
/// that starts with a letter, has three or more characters and is no dose
/// word. `olanzapine-fluoxetine` gives olanzapine and fluoxetine; the `co`
/// of `co-trimoxazole`, the `l` of `l-dopa` and the `5` of `5-htp` are
/// never drugs, so they give nothing. A word without a hyphen has no parts.
fn hyphen_parts(w: &str) -> impl Iterator<Item = &str> {
    w.split('-').filter(move |p| {
        *p != w && p.chars().count() >= 3 && p.starts_with(char::is_alphabetic) && !dose_word(p)
    })
}

/// The lines of a medication list, one product per line; `#` starts a
/// comment and blank lines are skipped. Every word of a line can name a
/// drug, so each drug of a combination product is checked: whitespace,
/// commas, semicolons, `/`, `+` and brackets split the line, punctuation at
/// a word's ends is dropped (`paroxetine.` is paroxetine), and the word
/// `and` is dropped (`olanzapine/fluoxetine`, `naltrexone/bupropion 8/90 mg`
/// and `lopinavir and ritonavir` each name two drugs; `Contrave
/// (naltrexone/bupropion)` names three words). Doses, units and frequencies
/// (`20`, `mg`, `daily`) are dropped too. A hyphenated word names itself
/// first, so a hyphenated name of a table still matches whole, then its
/// parts (`hyphen_parts`), so `olanzapine-fluoxetine` is checked for
/// fluoxetine. A part is only a name: it hits only when it is itself a name
/// of a table, and no table name is a part of another one (a test checks
/// the shipped tables). A line of nothing but those keeps
/// its first word, so it is still listed as not checked; a line of only
/// separators and punctuation is skipped.
pub fn read_medications(path: &str) -> Result<Vec<Medication>, PyErr> {
    let text = read_text(path)?;
    let mut out = Vec::new();
    for line in text.split_inclusive('\n') {
        let t = strip(line.split('#').next().unwrap_or(""), None);
        if t.is_empty() {
            continue;
        }
        let words: Vec<String> = t
            .split(|c: char| pycompat::text::is_space(c) || ",;/+()[]".contains(c))
            .map(|w| w.trim_matches(|c: char| !c.is_alphanumeric()))
            .filter(|w| !w.is_empty())
            .map(lower)
            .collect();
        let mut names: Vec<String> = Vec::new();
        for w in &words {
            if w == "and" || dose_word(w) {
                continue;
            }
            for n in std::iter::once(w.as_str()).chain(hyphen_parts(w)) {
                if !names.iter().any(|m| m == n) {
                    names.push(n.to_owned());
                }
            }
        }
        if names.is_empty()
            && let Some(first) = words.first()
        {
            names.push(first.clone());
        }
        if !names.is_empty() {
            out.push(Medication {
                text: t.to_owned(),
                names,
            });
        }
    }
    Ok(out)
}

// --- contraindications ---------------------------------------------------

/// The columns of `assets/pgx_contraindications.tsv`, in order.
pub const CONTRA_COLUMNS: [&str; 8] = [
    "Gene",
    "Drug",
    "Names",
    "CPIC_level",
    "Note",
    "Pair_source",
    "Label_source",
    "Report_if",
];

/// When a pathogenic hit in a row's gene gives a WARNING (the table's
/// `Report_if` column, in the words of `assets/acmg_sf.tsv`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReportIf {
    /// One variant is enough (`any`).
    Any,
    /// The disorder is recessive: both copies changed, or two variants in
    /// the gene (`biallelic`). One heterozygous variant is a carrier.
    Biallelic,
    /// The observed variant is called on every copy of this X-linked gene.
    HemiOrHomozygous,
}

/// One rule of the contraindication table: a disease gene PharmCAT does not
/// call, and a drug a pathogenic variant in it makes risky.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contraindication {
    pub gene: String,
    pub drug: String,
    /// The drug's names, comma separated, lower case.
    pub names: String,
    pub cpic_level: String,
    pub note: String,
    pub pair_source: String,
    pub label_source: String,
    pub report_if: ReportIf,
}

/// The rows of the contraindication table; lines starting with `#` are
/// comments. A missing column, an empty cell or a `Report_if` other than
/// `any`, `biallelic`, or `hemi_or_homozygous` is an error.
pub fn read_contraindications(path: &str) -> Result<Vec<Contraindication>, PyErr> {
    let (header, rows) = dict_rows(&uncommented(path)?)?;
    if header.as_deref() != Some(&CONTRA_COLUMNS.map(str::to_owned)[..]) {
        let got = header
            .as_deref()
            .map_or_else(|| "None".to_owned(), repr_list);
        return Err(PyErr::value(format!(
            "{path}: the header is {got}, not {}",
            repr_list(&CONTRA_COLUMNS)
        )));
    }
    rows.iter()
        .map(|r| {
            let cells: Vec<&str> = CONTRA_COLUMNS
                .iter()
                .map(|k| strip(cell(r, k).unwrap_or(""), None))
                .collect();
            if cells.iter().any(|c| c.is_empty()) {
                return Err(PyErr::value(format!(
                    "{path}: a row has an empty or missing cell: {}",
                    repr_row(r)
                )));
            }
            let report_if = match cells[7] {
                "any" => ReportIf::Any,
                "biallelic" => ReportIf::Biallelic,
                "hemi_or_homozygous" => ReportIf::HemiOrHomozygous,
                other => {
                    return Err(PyErr::value(format!(
                        "{path}: unsupported Report_if value {}: {}",
                        repr(other),
                        repr_row(r)
                    )));
                }
            };
            let own = |i: usize| cells[i].to_owned();
            Ok(Contraindication {
                gene: own(0),
                drug: own(1),
                names: own(2),
                cpic_level: own(3),
                note: own(4),
                pair_source: own(5),
                label_source: own(6),
                report_if,
            })
        })
        .collect()
}

/// The columns of step 06's hits table this step reads.
const HIT_COLUMNS: [&str; 7] = [
    "chrom", "pos", "ref", "alt", "genotype", "geneinfo", "clnsig",
];

/// One row of step 06's / CLINVAR_SCREEN's hits table. A cell of a short
/// row reads as `None`, as Python formats it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClinvarHit {
    pub chrom: String,
    pub pos: String,
    pub ref_: String,
    pub alt: String,
    pub genotype: String,
    pub geneinfo: Option<String>,
    pub clnsig: Option<String>,
    /// Step 06's `PGP_PART_OF`: the combined records (`CHROM:POS:REF:ALT`,
    /// joined by `|`) this hit is a part of. Present in the hits VCF and in
    /// step 06's hits table (`part_of`).
    pub part_of: Option<String>,
}

fn clinvar_tsv(path: &str, text: &str) -> Result<Vec<(ClinvarHit, bool)>, PyErr> {
    let (header, rows) = dict_rows(text)?;
    let names: HashSet<&str> = header.iter().flatten().map(String::as_str).collect();
    let mut missing: Vec<&str> = HIT_COLUMNS
        .iter()
        .copied()
        .filter(|c| !names.contains(c))
        .collect();
    if !missing.is_empty() {
        missing.sort_unstable();
        return Err(PyErr::value(format!(
            "{path}: no column {}",
            missing.join(", ")
        )));
    }
    let has_low_confidence = names.contains("low_confidence");
    let has_confirmation = names.contains("confirmation");
    let has_part_of = names.contains("part_of");
    Ok(rows
        .iter()
        .map(|r| {
            let numeric = |key| cell(r, key).is_some_and(|value| value.parse::<u64>().is_ok());
            // Honor step 06's serialized confidence mark. A legacy table without
            // the `low_confidence` column cannot tell an array call or a custom
            // floor from a sequenced call over the default floor, so every row of
            // it is held for confirmation (fail-closed), never warned on.
            let low = !has_low_confidence
                || !cell(r, "low_confidence")
                    .is_some_and(|value| value.trim().eq_ignore_ascii_case("no"));
            let needs_confirmation = has_confirmation
                && !cell(r, "confirmation").is_some_and(|value| matches!(value.trim(), "" | "."));
            let part_of = cell(r, "part_of")
                .map(str::trim)
                .filter(|value| !value.is_empty() && *value != ".")
                .map(str::to_owned);
            // Without machine-readable part_of, hold rows carrying combined-allele
            // prose so a combined hit and its parts cannot be double-counted.
            let unparsed_combined = !has_part_of
                && cell(r, "combined_allele")
                    .is_some_and(|value| !matches!(value.trim(), "" | "."));
            let alt = cell_or(r, "alt", "");
            let usable = !alt.contains(',')
                && (numeric("gq") || numeric("dp"))
                && !low
                && !needs_confirmation
                && !unparsed_combined;
            let hit = ClinvarHit {
                chrom: cell_or(r, "chrom", ""),
                pos: cell_or(r, "pos", ""),
                ref_: cell_or(r, "ref", ""),
                alt,
                genotype: cell_or(r, "genotype", ""),
                geneinfo: cell(r, "geneinfo").map(str::to_owned),
                clnsig: cell(r, "clnsig").map(str::to_owned),
                part_of,
            };
            (hit, usable)
        })
        .collect())
}

/// Whether a hits table marks a row as a genotyping-array call
/// (`confirmation` is [`ARRAY_REVIEW`]).
fn tsv_array_source(text: &str) -> bool {
    dict_rows(text).is_ok_and(|(_, rows)| {
        rows.iter()
            .any(|r| cell(r, "confirmation").is_some_and(|v| v.trim() == ARRAY_REVIEW))
    })
}

/// The VCF retains the source and sample quality lost in the legacy
/// nine-column TSV. The TSV remains readable for confirmation review.
/// Returns the usable hits, the held ones, and whether the VCF came from a
/// genotyping array.
pub(crate) fn clinical_clinvar_hits(
    path: &str,
    sample: &str,
) -> Result<(Vec<ClinvarHit>, Vec<ClinvarHit>, bool), PyErr> {
    let text = read_text(path)?;
    let mut array = false;
    let (hits, held): (Vec<_>, Vec<_>) = if text.starts_with("##fileformat=VCF") {
        let mut lines = text.lines();
        let mut floor = CallFloor::default();
        let header = loop {
            match lines.next() {
                Some(line) if line.starts_with("##PGP_CALL_FLOOR=") => {
                    floor.read_line(line.as_bytes())
                }
                Some(line) if line.starts_with("##") => array |= array_source(line),
                Some(line) if line.starts_with("#CHROM\t") => break line,
                _ => return Err(PyErr::value(format!("{path}: no VCF column header"))),
            }
        };
        let samples: Vec<_> = header.split('\t').skip(9).collect();
        let mut matches = samples
            .iter()
            .enumerate()
            .filter(|(_, name)| **name == sample);
        let column = matches.next().map(|(i, _)| 9 + i);
        if matches.next().is_some() {
            return Err(PyErr::value(format!(
                "{path}: sample {sample:?} appears more than once in the VCF header"
            )));
        }
        let column = column
            .or_else(|| {
                // Step 06 and Nextflow use the pipeline label in the filename
                // and preserve the caller's sample name. The exact basename
                // identifies a legacy alias only for a sole nonempty sample.
                let [only] = samples.as_slice() else {
                    return None;
                };
                let basename = Path::new(path).file_name().and_then(|name| name.to_str());
                let expected = format!("{sample}_clinvar_hits.vcf");
                (!only.is_empty() && basename == Some(expected.as_str())).then_some(9)
            })
            .ok_or_else(|| {
                PyErr::value(format!(
                    "{path}: sample {sample:?} is absent from the VCF header"
                ))
            })?;
        lines
            .filter_map(|line| {
                let f: Vec<_> = line.split('\t').collect();
                let [chrom, pos, _, ref_, alt, _, _, info, format, ..] = f.as_slice() else {
                    return None;
                };
                let selected = f.get(column)?;
                let field = |key| {
                    format
                        .split(':')
                        .zip(selected.split(':'))
                        .find_map(|(k, v)| (k == key).then_some(v))
                };
                // The hit file can contain an allele carried only by another sample.
                let genotype = field("GT")?;
                let gt = Gt::parse(genotype.as_bytes())?;
                let highest = gt.alleles.iter().copied().flatten().max()?;
                if highest == 0 || highest as usize > alt.split(',').count() {
                    return None;
                }
                let info = |key| {
                    info.split(';').find_map(|item| {
                        let (k, v) = item.split_once('=')?;
                        (k == key).then(|| v.to_owned())
                    })
                };
                let numeric = |key| field(key).is_some_and(|value| value.parse::<u64>().is_ok());
                // A call below step 06's floor, or one whose sample filter
                // failed, needs confirmation before it can warn about a drug.
                let low = floor.low(
                    field("GQ").map(str::as_bytes),
                    field("DP").map(str::as_bytes),
                );
                let failed = field("FT").is_some_and(|ft| !matches!(ft, "" | "." | "PASS"));
                // Step 06 emits biallelic hits. On unsplit records, the ClinVar
                // significance cannot be assigned to the ALT the sample carries.
                let usable = !alt.contains(',')
                    && !low
                    && !failed
                    && unverified_call(array, numeric("GQ"), numeric("DP")).is_none();
                Some((
                    ClinvarHit {
                        chrom: (*chrom).to_owned(),
                        pos: (*pos).to_owned(),
                        ref_: (*ref_).to_owned(),
                        alt: (*alt).to_owned(),
                        genotype: genotype.to_owned(),
                        geneinfo: info("GENEINFO"),
                        clnsig: info("CLNSIG"),
                        part_of: info("PGP_PART_OF"),
                    },
                    usable,
                ))
            })
            .partition(|(_, usable)| *usable)
    } else {
        let rows = clinvar_tsv(path, &text)?;
        // The table keeps no header line of the VCF, but step 06 writes
        // ARRAY_REVIEW as the `confirmation` of every array call. A table
        // without that mark (an older one, or one with no hit) leaves the
        // source unknown, and no array notice is given.
        array = tsv_array_source(&text);
        rows.into_iter().partition(|(_, usable)| *usable)
    };
    Ok((
        hits.into_iter().map(|(hit, _)| hit).collect(),
        held.into_iter().map(|(hit, _)| hit).collect(),
        array,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str, body: &str) -> String {
        let dir = std::env::temp_dir().join(format!("og-pgx-tables-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(name);
        std::fs::write(&p, body).unwrap();
        p.to_str().unwrap().to_owned()
    }

    /// A row of `CYP2D6 ` is a row of CYP2D6: a name with spaces around it
    /// must not make a second gene that hides beside the first.
    #[test]
    fn the_gene_of_a_consensus_row_is_read_without_the_spaces_around_it() {
        let rows = parse_consensus(
            "Gene\tResult\tOutside_call\tReason\tEvidence\n\
             CYP2D6\t*4/*4\tyes\tagree\tpypgx, Cyrius\n\
             CYP2D6 \tindeterminate\tno\tdisagree\tpypgx, Cyrius\n\
             \u{20}HLA-B\u{20}\t*15:02/*07:02\tyes\tT1K\tT1K\n\
             \u{20}\tx\tyes\tno gene\tnone\n",
        )
        .unwrap();
        let genes: Vec<(&str, bool)> = rows.iter().map(|r| (r.gene.as_str(), r.passed)).collect();
        assert_eq!(
            genes,
            [("CYP2D6", true), ("CYP2D6", false), ("HLA-B", true)]
        );
    }

    /// A row of the consensus that step 36 did not write whole is marked:
    /// one cut short, one with no result, one with another outside-call
    /// value than `yes` or `no`, and every row under a header that names a
    /// column twice. A whole row is not, also with an empty reason, with a
    /// spaced or lower-case header, or with its gene in quotes.
    #[test]
    fn a_consensus_row_that_step_36_did_not_write_whole_is_marked() {
        let head = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
        let marked = |table: &str| -> Vec<(String, bool)> {
            parse_consensus(table)
                .unwrap()
                .into_iter()
                .map(|r| (r.gene, r.malformed))
                .collect()
        };
        let one = |table: String| marked(&table);
        let whole = [("HLA-B".to_owned(), false)];
        let damaged = [("HLA-B".to_owned(), true)];
        for row in [
            "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K\n",
            "HLA-B\tindeterminate\tno\t\t\n",
            "\"HLA-B\"\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K\n",
        ] {
            assert_eq!(one(format!("{head}{row}")), whole, "{row:?}");
        }
        for row in [
            "HLA-B\tindeterminate\tno\n",
            "HLA-B\tindeterminate\n",
            "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\n",
            "HLA-B\t\tno\tT1K and OptiType disagree at two fields\tT1K\n",
            "HLA-B\tindeterminate\tNo\tT1K and OptiType disagree at two fields\tT1K\n",
            "HLA-B\tindeterminate\t\tT1K and OptiType disagree at two fields\tT1K\n",
        ] {
            assert_eq!(one(format!("{head}{row}")), damaged, "{row:?}");
        }
        let row = "HLA-B\t*07:02/*08:01\tyes\tT1K (step 08)\tT1K\n";
        let spelled = "gene \tRESULT\t outside_call\tReason\tEvidence\n";
        let rows = parse_consensus(&format!("{spelled}{row}")).unwrap();
        assert!(rows[0].passed && !rows[0].malformed, "{rows:?}");
        assert_eq!(rows[0].result, "*07:02/*08:01");
        let twice = "Gene\tResult\tOutside_call\tOutside_call\tReason\n";
        assert_eq!(
            one(format!(
                "{twice}HLA-B\t*07:02/*08:01\tno\tyes\tT1K (step 08)\n"
            )),
            damaged
        );
        // A table from before the Evidence column is whole without it.
        let earlier = "Gene\tResult\tOutside_call\tReason\n";
        assert_eq!(
            one(format!(
                "{earlier}HLA-B\t*07:02/*08:01\tyes\tT1K (step 08)\n"
            )),
            whole
        );
        assert!(consensus_missing_columns(&format!("{earlier}{row}")) == ["Evidence"]);
    }

    #[test]
    fn medication_lines_name_every_drug() {
        let p = tmp(
            "meds.txt",
            "Paroxetine 20 mg daily\n, paroxetine\n;\n# a comment\n\nlopinavir/ritonavir 400/100 mg\r\nValproate  # evening\nnaltrexone/bupropion 8/90 mg\nOlanzapine + fluoxetine; olanzapine\nlopinavir and ritonavir\n20 mg\nContrave (naltrexone/bupropion) 8/90 mg\nEpilim (sodium valproate) 500 mg\nDepakote(divalproex sodium) [delayed-release]\nparoxetine.\nolanzapine-fluoxetine 6/25 mg\nCo-trimoxazole 960 mg\nL-dopa 100 mg\n5-HTP 100 mg\n( )\n",
        );
        let got: Vec<(String, Vec<String>)> = read_medications(&p)
            .unwrap()
            .into_iter()
            .map(|m| (m.text, m.names))
            .collect();
        let want: [(&str, &[&str]); 16] = [
            ("Paroxetine 20 mg daily", &["paroxetine"]),
            (", paroxetine", &["paroxetine"]),
            (
                "lopinavir/ritonavir 400/100 mg",
                &["lopinavir", "ritonavir"],
            ),
            ("Valproate", &["valproate"]),
            ("naltrexone/bupropion 8/90 mg", &["naltrexone", "bupropion"]),
            (
                "Olanzapine + fluoxetine; olanzapine",
                &["olanzapine", "fluoxetine"],
            ),
            ("lopinavir and ritonavir", &["lopinavir", "ritonavir"]),
            ("20 mg", &["20"]),
            // Brackets split a line, and punctuation at a word's ends is
            // dropped, so a brand name with its generic in brackets names
            // both, and a line of only brackets names nothing.
            (
                "Contrave (naltrexone/bupropion) 8/90 mg",
                &["contrave", "naltrexone", "bupropion"],
            ),
            (
                "Epilim (sodium valproate) 500 mg",
                &["epilim", "sodium", "valproate"],
            ),
            (
                "Depakote(divalproex sodium) [delayed-release]",
                &[
                    "depakote",
                    "divalproex",
                    "sodium",
                    "delayed-release",
                    "delayed",
                    "release",
                ],
            ),
            ("paroxetine.", &["paroxetine"]),
            // A hyphenated word names itself, then each part that can name
            // a drug: never a prefix, a lone letter or a number.
            (
                "olanzapine-fluoxetine 6/25 mg",
                &["olanzapine-fluoxetine", "olanzapine", "fluoxetine"],
            ),
            ("Co-trimoxazole 960 mg", &["co-trimoxazole", "trimoxazole"]),
            ("L-dopa 100 mg", &["l-dopa", "dopa"]),
            ("5-HTP 100 mg", &["5-htp"]),
        ];
        let want: Vec<(String, Vec<String>)> = want
            .iter()
            .map(|(t, n)| ((*t).to_owned(), n.iter().map(|s| (*s).to_owned()).collect()))
            .collect();
        assert_eq!(got, want);
    }

    /// The names of `names` that are a hyphen part of another of them.
    fn part_clashes(names: &[String]) -> Vec<String> {
        names
            .iter()
            .flat_map(|n| hyphen_parts(n).filter(|p| names.iter().any(|m| m == p)))
            .map(str::to_owned)
            .collect()
    }

    #[test]
    fn no_table_name_is_a_hyphen_part_of_another() {
        // A hyphen part of a medication word is checked even when the whole
        // word is a table name; that adds no hit only while no name of the
        // tables is a part of another one.
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets/");
        let inh = read_inhibitors(&format!("{root}pgx_inhibitors.tsv")).unwrap();
        let contra = read_contraindications(&format!("{root}pgx_contraindications.tsv")).unwrap();
        let mut names: Vec<String> = inh.keys().map(|(d, _)| d.clone()).collect();
        for r in &contra {
            names.extend(r.names.split(',').map(norm_drug).filter(|n| !n.is_empty()));
        }
        assert!(names.len() > 40, "{names:?}");
        assert_eq!(part_clashes(&names), Vec::<String>::new());
        // Control: a planted clash is found.
        let planted = ["co-trimoxazole".to_owned(), "trimoxazole".to_owned()];
        assert_eq!(part_clashes(&planted), ["trimoxazole"]);
    }

    #[test]
    fn indeterminate_is_no_pypgx_call() {
        for d in ["*1/*4", " *1/*1 ", "Reference/rs9923231"] {
            assert!(pypgx_called("CYP2C19", d), "{d}");
        }
        for d in [
            "",
            "FAILED",
            "N/A",
            "Not called",
            "Indeterminate",
            "indeterminate",
            " INDETERMINATE ",
            "*1/Indeterminate",
            "Indeterminate/Indeterminate",
            // The shapes summary.json's count refuses, refused here too.
            "failed",
            "none",
            "unknown",
            ".",
            "*1",
            "*1/",
            "*1/.",
            "*1/*2;*1/*3",
        ] {
            assert!(!pypgx_called("CYP2C19", d), "{d}");
        }
    }

    /// Step 32 writes one row for a gene. Rows of a gene that differ are no
    /// result, whatever their order: the last one must not stand for the
    /// gene. For CYP2C19 the review of its core marker is then needed and
    /// no dosage is verified, so a row that asks for the review is never
    /// dropped for a called row after it.
    #[test]
    fn rows_of_a_gene_that_differ_are_no_call_and_keep_the_cyp2c19_review() {
        const REVIEW: &str = crate::report::CYP2C19_REVIEW;
        let head = "Gene\tDiplotype\tPhenotype\tDefining_variants\tCore_dosage\n";
        let review =
            format!("CYP2C19\tIndeterminate\t{REVIEW}\trs4244285-A needs verification\t1\n");
        let called = "CYP2C19\t*2/*2\tPoor Metabolizer\t\t\n".to_owned();
        let dosed = "CYP2C19\t*2/*2\tPoor Metabolizer\t\t2\n".to_owned();
        let normal = "CYP2C19\t*1/*1\tNormal Metabolizer\t\t0\n".to_owned();
        let spaced = "CYP2C19 \t *2/*2\tPoor Metabolizer \t\t 2\n".to_owned();
        let read = |name: &str, rows: &[&String]| {
            let rows: String = rows.iter().map(|r| r.as_str()).collect();
            read_pypgx_with_marker(&tmp(name, &format!("{head}{rows}"))).unwrap()
        };
        for (i, rows) in [
            [&review, &called],
            [&called, &review],
            [&review, &dosed],
            [&dosed, &review],
            [&called, &dosed],
            [&dosed, &called],
            [&normal, &dosed],
            [&dosed, &normal],
        ]
        .iter()
        .enumerate()
        {
            let (calls, dosage) = read(&format!("differ-{i}.tsv"), rows);
            assert_eq!(dosage, None, "{i}");
            let c = &calls["CYP2C19"];
            assert_eq!(
                (c.diplotype.as_str(), c.phenotype.as_str(), c.cnv.as_str()),
                (PYPGX_ROWS_DIFFER, REVIEW, ""),
                "{i}"
            );
            assert!(!pypgx_called("CYP2C19", &c.diplotype), "{i}");
        }
        // A third row that repeats the first does not undo the difference.
        let (calls, dosage) = read("differ-three.tsv", &[&dosed, &review, &dosed]);
        assert_eq!(dosage, None);
        assert_eq!(calls["CYP2C19"].phenotype, REVIEW);
        // Another gene has no review to keep: no call, and CYP2C19's own
        // row keeps its dosage.
        let d6 = "CYP2D6\t*1/*1\tNormal Metabolizer\t\t\n".to_owned();
        let d6_other = "CYP2D6\t*4/*4\tPoor Metabolizer\t\t\n".to_owned();
        for (i, rows) in [[&d6, &dosed, &d6_other], [&d6_other, &dosed, &d6]]
            .iter()
            .enumerate()
        {
            let (calls, dosage) = read(&format!("differ-other-{i}.tsv"), rows);
            assert_eq!(dosage, Some(2), "{i}");
            let c = &calls["CYP2D6"];
            assert_eq!(
                (c.diplotype.as_str(), c.phenotype.as_str()),
                (PYPGX_ROWS_DIFFER, ""),
                "{i}"
            );
            assert_eq!(calls["CYP2C19"].diplotype, "*2/*2", "{i}");
        }
        // The control: one row, and rows that say the same.
        for (i, rows) in [vec![&dosed], vec![&dosed, &dosed], vec![&dosed, &spaced]]
            .iter()
            .enumerate()
        {
            let (calls, dosage) = read(&format!("same-{i}.tsv"), rows);
            assert_eq!(dosage, Some(2), "{i}");
            let c = &calls["CYP2C19"];
            assert_eq!(
                (c.diplotype.as_str(), c.phenotype.as_str()),
                ("*2/*2", "Poor Metabolizer"),
                "{i}"
            );
        }
    }

    #[test]
    fn the_core_dosage_column_is_the_only_dosage_when_present() {
        const REVIEW: &str = crate::report::CYP2C19_REVIEW;
        let dosage = |name: &str, body: &str| read_pypgx_with_marker(&tmp(name, body)).unwrap().1;
        let structured = |cell: &str, evidence: &str| {
            format!(
                "Gene\tDiplotype\tPhenotype\tDefining_variants\tCore_dosage\nCYP2D6\t*1/*1\tNormal Metabolizer\t\t\nCYP2C19\tIndeterminate\t{REVIEW}\t{evidence}\t{cell}\n"
            )
        };
        for (i, (cell, want)) in [
            ("0", Some(0)),
            ("1", Some(1)),
            ("2", Some(2)),
            (" 1 ", Some(1)),
        ]
        .into_iter()
        .enumerate()
        {
            let body = structured(cell, "rs4244285-A needs verification");
            assert_eq!(dosage(&format!("dose-{i}.tsv"), &body), want, "{cell:?}");
        }
        // Blank is no verified dosage, and any other text is none either:
        // the evidence wording never stands in for the column.
        for (i, cell) in ["", "3", "01", "+1", "1.0", "one", "-1"]
            .into_iter()
            .enumerate()
        {
            let body = structured(cell, "rs4244285-A observed (1 copy)");
            assert_eq!(dosage(&format!("nodose-{i}.tsv"), &body), None, "{cell:?}");
        }
        // The column wins over a different wording of the evidence.
        let body = structured("1", "rs4244285-A observed (2 copies)");
        assert_eq!(dosage("column-wins.tsv", &body), Some(1));
        // A short row has no dosage.
        let short = format!(
            "Gene\tDiplotype\tPhenotype\tDefining_variants\tCore_dosage\nCYP2C19\tIndeterminate\t{REVIEW}\n"
        );
        assert_eq!(dosage("short-row.tsv", &short), None);
        // Structured dosage also applies to called rows. Legacy evidence
        // wording is still interpreted only for a row held for review.
        let called = "Gene\tDiplotype\tPhenotype\tDefining_variants\tCore_dosage\nCYP2C19\t*1/*2\tIntermediate Metabolizer\t\t1\n";
        assert_eq!(dosage("called.tsv", called), Some(1));
        let legacy_called = "Gene\tDiplotype\tPhenotype\tDefining_variants\nCYP2C19\t*1/*2\tIntermediate Metabolizer\trs4244285-A observed (1 copy)\n";
        assert_eq!(dosage("legacy-called.tsv", legacy_called), None);
        // A saved summary without the column keeps the old reading.
        for (i, (evidence, want)) in [
            ("rs4244285-A observed (1 copy)", Some(1)),
            ("rs4244285-A observed (2 copies)", Some(2)),
            ("rs4244285-A needs verification", None),
        ]
        .into_iter()
        .enumerate()
        {
            let body = format!(
                "Gene\tDiplotype\tPhenotype\tDefining_variants\nCYP2C19\tIndeterminate\t{REVIEW}\t{evidence}\n"
            );
            assert_eq!(
                dosage(&format!("legacy-{i}.tsv"), &body),
                want,
                "{evidence}"
            );
        }
        // The calls themselves read the same either way.
        let (calls, _) = read_pypgx_with_marker(&tmp("calls.tsv", &structured("1", ""))).unwrap();
        assert_eq!(calls["CYP2C19"].phenotype, REVIEW);
        assert_eq!(calls["CYP2D6"].diplotype, "*1/*1");
    }

    #[test]
    fn the_shipped_tables_read() {
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets/");
        let inh = read_inhibitors(&format!("{root}pgx_inhibitors.tsv")).unwrap();
        assert_eq!(
            inh[&("paroxetine".to_owned(), "CYP2D6".to_owned())].factor,
            Some(0.0)
        );
        let contra = read_contraindications(&format!("{root}pgx_contraindications.tsv")).unwrap();
        assert!(contra.iter().any(|c| c.gene == "POLG"
            && c.drug == "valproic acid"
            && c.report_if == ReportIf::Any));
        assert!(
            contra
                .iter()
                .any(|c| c.gene == "ASS1" && c.report_if == ReportIf::Biallelic)
        );
        assert!(contra.iter().any(|c| c.gene == "HPRT1"
            && c.drug == "mycophenolic acid"
            && c.report_if == ReportIf::HemiOrHomozygous));
    }

    #[test]
    fn bad_tables_say_what_is_wrong() {
        let p = tmp(
            "short.tsv",
            "Drug\tGene\tStrength\tActivity_score_factor\nparoxetine\n",
        );
        assert_eq!(
            read_inhibitors(&p).unwrap_err().to_string(),
            format!("ValueError: {p}: a row has an empty or missing Drug, Gene or Strength cell")
        );
        let p = tmp(
            "nofactor.tsv",
            "Drug\tGene\tStrength\tActivity_score_factor\nparoxetine\tCYP2D6\tstrong\t\n",
        );
        assert_eq!(
            read_inhibitors(&p).unwrap_err().to_string(),
            format!("ValueError: {p}: CYP2D6 row 'paroxetine' needs a factor from 0 to 1")
        );
        let p = tmp(
            "nan.tsv",
            "Drug\tGene\tStrength\tActivity_score_factor\nx\tCYP2C9\tstrong\tlots\n",
        );
        assert_eq!(
            read_inhibitors(&p).unwrap_err().to_string(),
            format!("ValueError: {p}: 'x' has a factor that is not a number: 'lots'")
        );
        let p = tmp("contra.tsv", "Gene\tDrug\n");
        assert_eq!(
            read_contraindications(&p).unwrap_err().to_string(),
            format!(
                "ValueError: {p}: the header is ['Gene', 'Drug'], not ['Gene', 'Drug', 'Names', 'CPIC_level', 'Note', 'Pair_source', 'Label_source', 'Report_if']"
            )
        );
        let p = tmp(
            "contra2.tsv",
            "Gene\tDrug\tNames\tCPIC_level\tNote\tPair_source\tLabel_source\tReport_if\nPOLG\tx\ty\n",
        );
        assert_eq!(
            read_contraindications(&p).unwrap_err().to_string(),
            format!(
                "ValueError: {p}: a row has an empty or missing cell: {{'Gene': 'POLG', 'Drug': 'x', 'Names': 'y', 'CPIC_level': None, 'Note': None, 'Pair_source': None, 'Label_source': None, 'Report_if': None}}"
            )
        );
        let p = tmp(
            "contra3.tsv",
            "Gene\tDrug\tNames\tCPIC_level\tNote\tPair_source\tLabel_source\tReport_if\nASL\tv\tv\tB\tn\tp\tl\trecessive\n",
        );
        assert_eq!(
            read_contraindications(&p).unwrap_err().to_string(),
            format!(
                "ValueError: {p}: unsupported Report_if value 'recessive': {{'Gene': 'ASL', 'Drug': 'v', 'Names': 'v', 'CPIC_level': 'B', 'Note': 'n', 'Pair_source': 'p', 'Label_source': 'l', 'Report_if': 'recessive'}}"
            )
        );
        let p = tmp("hits.tsv", "nothing\there\n");
        assert_eq!(
            clinvar_tsv(&p, &read_text(&p).unwrap())
                .unwrap_err()
                .to_string(),
            format!("ValueError: {p}: no column alt, chrom, clnsig, geneinfo, genotype, pos, ref")
        );
    }
}

#[cfg(test)]
mod tsv_provenance_tests {
    use super::*;

    fn table(name: &str, confirmation: Option<&str>) -> String {
        let dir = std::env::temp_dir().join(format!("og-pgx-provenance-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(name);
        let (head, cell) = match confirmation {
            Some(c) => ("\tconfirmation", format!("\t{c}")),
            None => ("", String::new()),
        };
        std::fs::write(
            &p,
            format!(
                "chrom\tpos\tref\talt\tgenotype\tgeneinfo\tclnsig\tdp\tgq\tlow_confidence{head}\n\
                 chr2\t47800000\tC\tT\theterozygous\tMSH2:4436\tPathogenic\t.\t.\tyes{cell}\n"
            ),
        )
        .unwrap();
        p.to_str().unwrap().to_owned()
    }

    #[test]
    fn the_tsv_fallback_keeps_the_array_source() {
        let read = |p: &str| clinical_clinvar_hits(p, "S").unwrap();
        // Step 06's table of an array VCF: the row is held, and the source is an array.
        let (hits, held, array) = read(&table("array.tsv", Some(ARRAY_REVIEW)));
        assert!(hits.is_empty() && held.len() == 1);
        assert!(
            array,
            "an ARRAY_REVIEW confirmation marks the input as an array"
        );
        // A sequenced call held for another reason is not an array call.
        let other = table(
            "reads.tsv",
            Some("No genotype quality or read depth. Confirm with clinical testing"),
        );
        assert!(
            !read(&other).2,
            "another confirmation reason is not an array"
        );
        // An older table without the column: the source is unknown, not an array.
        assert!(
            !read(&table("legacy.tsv", None)).2,
            "a table without confirmation says nothing of the source"
        );
        // The rows held for confirmation do not change.
        assert_eq!(read(&table("legacy2.tsv", None)).1.len(), 1);
    }
}

#[cfg(test)]
mod consensus_snapshot_tests {
    use super::parse_consensus;

    #[test]
    fn raw_consensus_accepts_universal_newlines() {
        let lf = "Gene\tResult\tOutside_call\tReason\nHLA-A\t*02:01/*03:01\tyes\tT1K\nHLA-B\t*07:02/*08:01\tyes\tT1K\n";
        let expected = parse_consensus(lf).unwrap();
        assert_eq!(expected.len(), 2);
        for newline in ["\r\n", "\r"] {
            let result = parse_consensus(&lf.replace('\n', newline));
            assert_eq!(result, Ok(expected.clone()), "separator {newline:?}");
        }
    }
}
