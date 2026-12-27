//! `og prs table`: step 25's PRS table and step 26's ancestry table, from
//! pgsc_calc's output folder (Lambert 2024).
//!
//! pgsc_calc writes a match summary (`<set>/match/<set>_summary.csv`), the
//! scores (`<set>/score/<set>_pgs.txt.gz` with an ancestry panel, else
//! `aggregated_scores.txt.gz`), the panel placement
//! (`<set>_popsimilarity.txt.gz`) and match logs (`*_log.csv.gz`). The
//! scoring files `og prs format` wrote give each score's total, label, chrX
//! rows, sex, strand-ambiguous rows and PGS Catalog evaluations.
//!
//! - A score for the other sex keeps its sum and loses its percentile: a
//!   percentile for an organ the person does not have reads as a risk.
//! - The effect is shown only for the group the sample was placed in, and
//!   only when the score was evaluated there. A low-confidence placement or
//!   one between two groups adds [`EFFECT_PLACEMENT`] to it.
//! - With a panel, chrX rows the panel run did not match are reported as
//!   left out.
//! - pgsc_calc's zero-match and below-threshold exits become rows, not
//!   errors.
//! - A score matched against genotypes that list variants only loses its
//!   percentile (see [`Genotypes`]): every site such an input leaves out
//!   adds nothing to the sum, so the sum leans away from the panel's sums.
//! - A sample whose two most probable panel groups each have a random-forest
//!   probability of at least [`MIXED_MIN`] sits between them (see [`mixed`]):
//!   stdout names both groups, because each percentile ranks the sample
//!   among one group only.
//!
//! The table's columns are [`COLUMNS`], with [`EFFECT_COLUMNS`] before
//! `Input` when any score has evaluations, and [`NOTE_COLUMN`] before
//! `Input` when the genotypes were given (`--target`). Stdout has one line
//! per score, which the e2e cases read, then the note on a variant-only
//! input and the note on an ancestry between two groups.

use crate::args::{self, Kind, Opt};
use crate::{basename, finish, float, is_file, join, text_lines, trunc, write_file};
use og_steps::prs::{Ambiguous, CHRX_FILE, EVALS_FILE, Eval, Labels, SCORE_NOTES_FILE};
use pycompat::csv::{DictReader, DictRow, Quoting, Reader, Writer};
use pycompat::fmt::{fixed, general};
use pycompat::text::{is_space, isdigit};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::io::{self, Write};
use std::path::Path;

/// The table's columns; Input stays last, readers take it as the last one.
pub const COLUMNS: [&str; 13] = [
    "Condition",
    "PGS_ID",
    "Score_SUM",
    "Variants_Matched",
    "Variants_Total",
    "Matched_Pct",
    "Percentile",
    "Ancestry_Group",
    "ChrX",
    "Ambiguous",
    "Applies_To",
    "Sex_Check",
    "Input",
];
/// Written before Input when the score list names PGS Catalog evaluations.
pub const EFFECT_COLUMNS: [&str; 2] = ["Evaluated_In", "Effect"];
/// Written before Input when the genotypes pgsc_calc scored were given:
/// why a score has no percentile when the panel gave it one.
pub const NOTE_COLUMN: &str = "Percentile_Note";
/// The note of a percentile withheld for an input that lists variants only.
pub const WITHHELD: &str = "percentile withheld: the input lists variants only";

/// The random-forest probability each of the two most probable panel groups
/// reaches when the sample sits between them (see [`mixed`]). pgsc_calc
/// flags a placement as low-confidence only when the top probability is under
/// 0.5, so a sample at 0.55 and 0.45 was placed among one group with no word.
pub const MIXED_MIN: f64 = 0.2;

/// Added to the effect when the placement is low-confidence or between two
/// groups: the study's group and PPM stay, but its effect may not fit.
pub const EFFECT_PLACEMENT: &str = "placement low-confidence: the effect may not apply";

/// Sex_Check of a sex-specific score.
pub const SEX_APPLIES: &str = "applies";
pub const SEX_NOT_APPLICABLE: &str = "not applicable to the declared sex";
pub const SEX_NOT_DECLARED: &str = "no sex declared";

const USAGE: &str = "usage: og prs table --sample S --results DIR --sampleset NAME --scores DIR --input-kind {gvcf,vcf,vcf (DS dosages)}
                    [--panel NAME] [--zero-matches] [--below-threshold LOG] [--sex {,male,female}]
                    [--target VCF] --out F [--ancestry-out F]
";

const OPTS: &[Opt] = &[
    Opt("--sample", Kind::Value, true),
    Opt("--results", Kind::Value, true),
    Opt("--sampleset", Kind::Value, true),
    Opt("--scores", Kind::Value, true),
    Opt(
        "--input-kind",
        Kind::Choice(&["gvcf", "vcf", "vcf (DS dosages)"]),
        true,
    ),
    Opt("--panel", Kind::Value, false),
    Opt("--zero-matches", Kind::Flag, false),
    Opt("--below-threshold", Kind::Value, false),
    Opt("--sex", Kind::Choice(&["", "male", "female"]), false),
    Opt("--target", Kind::Value, false),
    Opt("--out", Kind::Value, true),
    Opt("--ancestry-out", Kind::Value, false),
];

/// How pgsc_calc ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome<'a> {
    /// It scored: read its match summary and scores.
    Scored,
    /// It stopped because no score variant is in the sample's genotypes.
    ZeroMatches,
    /// It stopped because every score matched under its minimum overlap;
    /// the console log at this path names each rate.
    BelowThreshold(&'a str),
}

/// What the table is made from.
#[derive(Debug)]
pub struct Inputs<'a> {
    pub results: &'a str,
    pub sampleset: &'a str,
    pub scores: &'a str,
    pub input_kind: &'a str,
    pub outcome: Outcome<'a>,
    /// The declared sex, `""` for none.
    pub sex: &'a str,
    /// pgsc_calc ran with an ancestry panel.
    pub panel: bool,
    /// The genotypes pgsc_calc scored, when the caller gave them.
    pub genotypes: Option<Genotypes>,
}

/// One row of the table: the cells of [`COLUMNS`] with
/// [`EFFECT_COLUMNS`] and [`NOTE_COLUMN`] before Input.
pub type TableRow = [String; 19];
const OPTIONAL: [&str; 3] = ["Z_norm2", "Percentile_norm2", "Weight_Matched_Pct"];

/// Use the same warning threshold as variant-count coverage in facts.
pub const MIN_WEIGHT_PCT: f64 = 90.0;

pub fn weight_note(pct: f64) -> String {
    let shown = pycompat::fmt::fixed_below(pct, 1, MIN_WEIGHT_PCT);
    let warning = if pct < MIN_WEIGHT_PCT {
        " (substantial weight missing)"
    } else {
        ""
    };
    format!("{shown}% of squared effect weight matched{warning}")
}

/// Use bounded labels for report text even if the numeric percentile rounds to 0 or 100.
pub fn whole_percentile(x: f64) -> String {
    if x > 99.0 {
        ">99".to_owned()
    } else if x < 1.0 {
        "<1".to_owned()
    } else {
        (x.round() as i64).to_string()
    }
}

/// Percentile under a standard normal model, separate from the empirical rank.
fn norm_percentile(z: f64) -> f64 {
    50.0 * libm::erfc(-z * std::f64::consts::FRAC_1_SQRT_2)
}

/// The called genotypes of the file pgsc_calc scored (the score positions,
/// and with a panel the panel's), and how many of them are reference calls.
///
/// pgsc_calc drops a position the file leaves out from the score, so it adds
/// nothing to the sum, as if no effect allele were there. When the file
/// lists reference calls (genotypes from a gVCF, or a chip VCF:
/// scripts/chip-to-vcf.sh writes every probe), a missing position is one
/// that was not read, and the sum stays comparable. A variant-only VCF lists
/// none, so every site where the sample matches the reference is missing,
/// and a reference effect allele carried there adds nothing: its percentile
/// would sit among the panel's complete genotypes as if it were one of them.
/// The evidence is in the genotypes themselves, never in the input's name: a
/// gVCF with no reference blocks over the sites is as blind as a variant-only
/// VCF.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Genotypes {
    /// Positions with a genotype whose every allele is called.
    pub called: u64,
    /// Of those, the positions whose calls are all reference (0/0, 0|0, 0).
    pub hom_ref: u64,
}

impl Genotypes {
    /// Counts the first sample's calls at distinct positions in a sorted VCF.
    pub fn read(path: &str) -> Result<Self, String> {
        let mut g = Genotypes::default();
        let (mut chrom, mut pos) = (String::new(), String::new());
        let mut hom_ref_at_pos = false;
        let mut lines = text_lines(path)?;
        let mut line = String::new();
        while lines
            .read_line(&mut line)
            .map_err(|e| format!("{path}: {e}"))?
        {
            if line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
            let (Some(format), Some(sample)) = (f.get(8), f.get(9)) else {
                continue;
            };
            let keys: Vec<&str> = format.split(':').collect();
            let vals: Vec<&str> = sample.split(':').collect();
            let gt_ref = keys
                .iter()
                .position(|&k| k == "GT")
                .and_then(|k| vals.get(k).copied())
                .and_then(|gt| {
                    let alleles: Vec<&str> = gt.split(['/', '|']).collect();
                    if alleles.is_empty() || alleles.iter().any(|a| a.is_empty() || *a == ".") {
                        None
                    } else {
                        Some(alleles.iter().all(|a| *a == "0"))
                    }
                });
            let hom_ref = match gt_ref {
                Some(hr) => hr,
                None => {
                    // DS-only imputed VCF (no GT, or GT=./.): count a finite
                    // FORMAT/DS value as called, and DS < 0.5 as reference.
                    let Some(ds) = keys
                        .iter()
                        .position(|&k| k == "DS")
                        .and_then(|k| vals.get(k).copied())
                        .and_then(|v| pycompat::num::parse_float(v).ok())
                        .filter(|v| v.is_finite() && (0.0..=2.0).contains(v))
                    else {
                        continue;
                    };
                    ds < 0.5
                }
            };
            if f[0] != chrom || f[1] != pos {
                f[0].clone_into(&mut chrom);
                f[1].clone_into(&mut pos);
                g.called += 1;
                g.hom_ref += u64::from(hom_ref);
                hom_ref_at_pos = hom_ref;
            } else if hom_ref_at_pos && !hom_ref {
                g.hom_ref -= 1;
                hom_ref_at_pos = false;
            }
        }
        Ok(g)
    }

    /// Whether the file lists reference calls: at least one called site in
    /// five is 0/0, the rule step 26b applies to the panel's sites. A gVCF
    /// or a chip VCF gives most score positions as 0/0; a variant-only VCF
    /// gives none.
    pub fn lists_reference(&self) -> bool {
        self.called > 0 && self.hom_ref.saturating_mul(5) >= self.called
    }
}

/// The ancestry rows of step 26: (key, value).
pub type Ancestry = Vec<(String, String)>;

/// `PGS000018` for `PGS000018.txt.gz`, `.../PGS000018_hmPOS_GRCh38.txt.gz`.
fn pgs_id_of(path: &str) -> String {
    og_steps::prs::pgs_id_of(Path::new(basename(path)))
}

/// `d.get(k)` of a csv row as an f-string prints it: a short row's missing
/// cell is `None`.
fn shown(v: Option<Option<&str>>, default: &str) -> String {
    match v {
        None => default.to_owned(),
        Some(None) => "None".to_owned(),
        Some(Some(s)) => s.to_owned(),
    }
}

/// `r.get(k, "")` used as text: a short row's missing cell reads as empty.
fn get<'a>(r: &'a DictRow, k: &str) -> &'a str {
    r.get(k).flatten().unwrap_or("")
}

/// The rows of a tab- or comma-separated file with a header, as
/// `csv.DictReader` reads them, one at a time.
fn each_row(
    path: &str,
    delimiter: char,
    mut f: impl FnMut(DictRow) -> Result<(), String>,
) -> Result<(), String> {
    let mut lines = text_lines(path)?;
    let iter = std::iter::from_fn(move || {
        let mut s = String::new();
        match lines.read_line(&mut s) {
            Ok(true) => Some(Ok(s)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    });
    for r in DictReader::new(iter, delimiter, Quoting::Minimal) {
        f(r.map_err(|e| e.to_string())?)?;
    }
    Ok(())
}

/// `f"{float(x):.10g}"`, the number as pgsc_calc wrote it without a
/// trailing `.0`; `NA` for no number.
fn fmt_num(x: Option<&str>) -> String {
    match x.map(float) {
        Some(Ok(v)) => general(v, 10),
        _ => "NA".to_owned(),
    }
}

/// The formatted scoring files: PGS id to (rows, label), sorted by id.
fn totals(scores: &str) -> Result<BTreeMap<String, (i64, Option<String>)>, String> {
    let mut files: Vec<String> = fs::read_dir(scores)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| !n.starts_with('.') && n.ends_with(".txt.gz"))
        .collect();
    files.sort();
    let mut out = BTreeMap::new();
    for name in files {
        let p = join(scores, &name);
        let (mut n, mut label) = (0i64, None);
        let mut lines = text_lines(&p)?;
        let mut line = String::new();
        while lines
            .read_line(&mut line)
            .map_err(|e| format!("{p}: {e}"))?
        {
            if let Some(rest) = line.strip_prefix("#trait_reported=") {
                label = Some(rest.strip_suffix('\n').unwrap_or(rest).to_owned());
            } else if !line.starts_with('#') {
                n += 1;
            }
        }
        // minus the column header
        // A second file of one id keeps the first one's label when it has none.
        let pid = pgs_id_of(&name);
        let label = label.or_else(|| {
            out.get(&pid)
                .and_then(|(_, l): &(i64, Option<String>)| l.clone())
        });
        out.insert(pid, ((n - 1).max(0), label));
    }
    if out.is_empty() {
        return Err(format!("no formatted scoring file in {scores}"));
    }
    Ok(out)
}

/// `Score X fails minimum matching threshold (N% variants match)` of
/// pgscatalog-match's log: PGS id to the rate with one decimal.
fn below_rates(text: &str) -> Result<HashMap<String, f64>, String> {
    const HEAD: &str = "Score ";
    const MID: &str = " fails minimum matching threshold (";
    const TAIL: &str = "% variants match)";
    let mut out = HashMap::new();
    let mut from = 0;
    while let Some(k) = text[from..].find(HEAD) {
        let start = from + k + HEAD.len();
        let id_len: usize = text[start..]
            .chars()
            .take_while(|&c| !is_space(c))
            .map(char::len_utf8)
            .sum();
        let after = start + id_len;
        let matched = (id_len > 0)
            .then(|| text[after..].strip_prefix(MID))
            .flatten()
            .and_then(|rest| {
                let num_len = rest
                    .bytes()
                    .take_while(|b| b.is_ascii_digit() || *b == b'.')
                    .count();
                (num_len > 0)
                    .then(|| rest[num_len..].strip_prefix(TAIL))
                    .flatten()
                    .map(|_| {
                        (
                            &rest[..num_len],
                            text.len() - rest.len() + num_len + TAIL.len(),
                        )
                    })
            });
        match matched {
            Some((rate, end)) => {
                out.insert(pgs_id_of(&text[start..after]), float(rate)?);
                from = end;
            }
            None => from += k + 1,
        }
    }
    Ok(out)
}

/// The detailed log is ordered by accession and row_nr. A scoring row may
/// have multiple candidate matches. Count its weight once, even when the
/// matching candidate comes after a rejected one. Keep only the last row.
#[derive(Clone, Default)]
struct Matches {
    x: i64,
    incomplete_x: bool,
    last: Option<(u64, f64, bool)>,
    invalid: bool,
    rows: i64,
    matched: i128,
    total_weight: f64,
    matched_weight: f64,
}

impl Matches {
    fn record(&mut self, row: &str, weight: &str, matched: bool) {
        let (Ok(n), Ok(w)) = (row.parse::<u64>(), weight.parse::<f64>()) else {
            self.invalid = true;
            return;
        };
        if let Some((prev, beta, counted)) = self.last {
            if n < prev || (n == prev && w != beta) {
                self.invalid = true;
                return;
            }
            if n == prev && (counted || !matched) {
                return;
            }
        }
        let square = w * w;
        if self.last.is_none_or(|(prev, _, _)| n != prev) {
            self.rows += 1;
            self.total_weight += square;
        }
        if matched {
            self.matched += 1;
            self.matched_weight += square;
        }
        self.last = Some((n, w, matched));
    }

    // Require a complete log, including the unmatched weights. In particular,
    // do not present a share when a strand check omitted rows before matching.
    fn share(&self, rows: i64, matched: i128) -> Option<f64> {
        (!self.invalid
            && self.rows == rows
            && self.matched == matched
            && self.total_weight.is_finite()
            && self.total_weight > 0.0)
            .then(|| self.matched_weight / self.total_weight * 100.0)
    }
}

fn matches_by_score(results: &str, sampleset: &str) -> HashMap<String, Matches> {
    let dir = join(&join(results, sampleset), "match");
    let mut logs: Vec<String> = fs::read_dir(&dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| !n.starts_with('.') && n.ends_with("_log.csv.gz"))
        .map(|n| format!("{dir}/{n}"))
        .collect();
    logs.sort();
    let mut out = HashMap::new();
    for path in logs {
        // The detailed logs are optional. Only commit a file's counts after
        // reading through its gzip trailer, so partial reads cannot look complete.
        if let Ok(scores) = read_match_log(&path, &out) {
            out.extend(scores);
        }
    }
    out
}

fn read_match_log(
    p: &str,
    previous: &HashMap<String, Matches>,
) -> Result<HashMap<String, Matches>, String> {
    let one_row = |line: &str| -> Result<Vec<String>, String> {
        Reader::new(
            std::iter::once(Ok::<_, io::Error>(line)),
            ',',
            Quoting::Minimal,
        )
        .next()
        .transpose()
        .map(Option::unwrap_or_default)
        .map_err(|e| e.to_string())
    };
    let mut out = HashMap::new();
    let mut lines = text_lines(p)?;
    let mut line = String::new();
    lines.read_line(&mut line).map_err(|e| e.to_string())?;
    let head = one_row(&line)?;
    let col = |k: &str| head.iter().rposition(|h| h == k);
    let (Some(acc), Some(status)) = (col("accession"), col("match_status")) else {
        return Ok(out);
    };
    let chr = col("chr_name");
    let weights = col("row_nr").zip(col("effect_weight"));
    while lines.read_line(&mut line).map_err(|e| e.to_string())? {
        // Millions of ordinary rows per score. Borrow their fields and
        // use the CSV parser only for quoted cells.
        let quoted;
        let mut fields: Vec<&str> = Vec::with_capacity(head.len());
        if line.contains('"') {
            quoted = one_row(&line)?;
            fields.extend(quoted.iter().map(String::as_str));
        } else {
            fields.extend(line.trim_end_matches(['\r', '\n']).split(','));
        }
        let Some(&accession) = fields.get(acc) else {
            continue;
        };
        let score: &mut Matches = match out.get_mut(accession) {
            Some(score) => score,
            None => out
                .entry(pgs_id_of(accession))
                .or_insert_with_key(|pid| previous.get(pid).cloned().unwrap_or_default()),
        };
        // A missing weight need not obscure a usable chromosome and status.
        let status = fields.get(status).copied().unwrap_or_default();
        let matched = status == "matched";
        match chr.and_then(|c| fields.get(c)).copied() {
            None | Some("") => score.incomplete_x = true,
            Some("X" | "23") if matched => score.x += 1,
            Some("X" | "23") if status.is_empty() => score.incomplete_x = true,
            _ => {}
        }
        if fields.len() != head.len() || status.is_empty() {
            score.invalid = true;
        } else if let Some((row, weight)) = weights {
            score.record(fields[row], fields[weight], matched);
        }
    }
    Ok(out)
}

/// The `probability_<group>` rows of step 26's ancestry table that hold a
/// number, as (group, value).
pub fn probabilities<'a>(rows: impl IntoIterator<Item = (&'a str, &'a str)>) -> Vec<(String, f64)> {
    rows.into_iter()
        .filter_map(|(k, v)| Some((k.strip_prefix("probability_")?.to_owned(), float(v).ok()?)))
        .collect()
}

/// Whether the sample sits between two groups: the two most probable groups
/// of the random forest (group, value) each reach [`MIXED_MIN`]; and the most
/// probable group other than `population` (pgsc_calc's placement). None for
/// fewer than two groups with a number. og prs table's note and og summary
/// collect's PRS ancestry both read it from step 26's probabilities.
pub fn mixed(probs: &[(String, f64)], population: &str) -> Option<(bool, String)> {
    let mut by: Vec<&(String, f64)> = probs.iter().filter(|(_, p)| p.is_finite()).collect();
    if by.len() < 2 {
        return None;
    }
    by.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let second = by
        .iter()
        .find(|(g, _)| g != population)
        .map_or_else(String::new, |(g, _)| g.clone());
    Some((by[1].1 >= MIXED_MIN, second))
}

/// The table rows and the ancestry rows (key, value).
pub fn table(i: &Inputs) -> Result<(Vec<TableRow>, Ancestry), String> {
    let totals = totals(i.scores)?;
    let side = |name: &str| join(i.scores, name);
    // "8 scored", "8 left out" or "0"; none for scores formatted before the file existed
    let (mut chrx, mut chrx_scored) = (HashMap::new(), HashSet::new());
    if is_file(side(CHRX_FILE)) {
        each_row(&side(CHRX_FILE), '\t', |r| {
            let n = r.get("chrx_rows").unwrap_or(Some(""));
            let pid = get(&r, "pgs_id").to_owned();
            let counted = n != Some("") && n != Some("0");
            let v = if counted {
                format!("{} {}", shown(Some(n), ""), shown(r.get("chrx"), ""))
            } else {
                n.unwrap_or("").to_owned()
            };
            if counted && r.get("chrx").flatten() == Some("scored") {
                chrx_scored.insert(pid.clone());
            }
            chrx.insert(pid, v);
            Ok(())
        })?;
    }
    let (mut applies, mut ambig) = (HashMap::new(), HashMap::new());
    // Ambiguous rows a failed strand check left out of the formatted file.
    // They still count in Variants_Total, as pgsc_calc counts them
    // (unmatched) in a default run, so the share is of the catalog score.
    let mut left_out: HashMap<String, i64> = HashMap::new();
    if is_file(side(SCORE_NOTES_FILE)) {
        each_row(&side(SCORE_NOTES_FILE), '\t', |r| {
            let pid = get(&r, "pgs_id").to_owned();
            let n = r.get("ambiguous_rows").unwrap_or(Some(""));
            if r.get("ambiguous").flatten() == Some(Ambiguous::StrandCheckFailed.as_str()) {
                let rows = n.unwrap_or("").parse::<i64>().map_err(|_| {
                    format!(
                        "{SCORE_NOTES_FILE}: {pid} has ambiguous_rows '{}', not a count",
                        n.unwrap_or("")
                    )
                })?;
                left_out.insert(pid.clone(), rows);
            }
            applies.insert(pid.clone(), get(&r, "applies_to").to_owned());
            let v = if n != Some("") && n != Some("0") {
                format!("{} {}", shown(Some(n), ""), shown(r.get("ambiguous"), ""))
            } else {
                n.unwrap_or("").to_owned()
            };
            ambig.insert(pid, v);
            Ok(())
        })?;
    }
    // The evaluations og prs format copied from assets/pgs_scores.tsv.
    let evals = if is_file(side(EVALS_FILE)) {
        Labels::read(Path::new(&side(EVALS_FILE)))?
    } else {
        Labels::default()
    };
    let sex = pycompat::text::lower(i.sex);
    let (mut matched, mut sums, mut pct, mut group) = (
        HashMap::new(),
        HashMap::new(),
        HashMap::new(),
        HashMap::new(),
    );
    let mut norm = HashMap::new();
    let mut matches = HashMap::new();
    let mut pops: Option<DictRow> = None;
    // The unrelated reference samples of the sample's group: the people
    // pgsc_calc ranks the score among for its percentile.
    let mut group_size: Option<i128> = None;
    let mut rate = HashMap::new();
    match i.outcome {
        Outcome::BelowThreshold(log) => rate = below_rates(&crate::read_text(log)?)?,
        Outcome::ZeroMatches => {}
        Outcome::Scored => {
            let (res, ss) = (i.results, i.sampleset);
            let summ = join(&join(&join(res, ss), "match"), &format!("{ss}_summary.csv"));
            if !is_file(&summ) {
                return Err(format!("pgsc_calc wrote no match summary ({summ})"));
            }
            each_row(&summ, ',', |r| {
                let pid = pgs_id_of(get(&r, "accession"));
                if r.get("match_status").flatten() == Some("matched") {
                    let c = match r.get("count").flatten().filter(|c| !c.is_empty()) {
                        Some(c) => trunc(float(c)?)?,
                        None => 0,
                    };
                    *matched.entry(pid).or_insert(0i128) += c;
                }
                Ok(())
            })?;
            let score_dir = join(&join(res, ss), "score");
            let adjusted = format!("{score_dir}/{ss}_pgs.txt.gz");
            let plain = format!("{score_dir}/aggregated_scores.txt.gz");
            let src = if is_file(&adjusted) {
                adjusted
            } else {
                plain.clone()
            };
            if !is_file(&src) {
                return Err(format!("pgsc_calc wrote no scores ({plain})"));
            }
            each_row(&src, '\t', |r| {
                if r.get("sampleset").flatten() != Some(ss) {
                    return Ok(()); // the reference panel's own samples
                }
                let pid = pgs_id_of(get(&r, "PGS"));
                if let Ok(z) = get(&r, "Z_norm2").parse::<f64>()
                    && z.is_finite()
                {
                    norm.insert(pid.clone(), z);
                }
                sums.insert(pid.clone(), fmt_num(r.get("SUM").flatten()));
                if let Some(p) = r
                    .get("percentile_MostSimilarPop")
                    .flatten()
                    .filter(|p| !p.is_empty())
                {
                    let v = fmt_num(Some(p));
                    let v = if v == "NA" { v } else { fixed(float(&v)?, 1) };
                    pct.insert(pid, v);
                }
                Ok(())
            })?;
            let popsim = format!("{score_dir}/{ss}_popsimilarity.txt.gz");
            if is_file(&popsim) {
                let mut target = Vec::new();
                // pgsc_calc's empirical percentile ranks the score among the
                // reference rows with Unrelated True whose SuperPop is the
                // sample's MostSimilarPop. A file without those columns
                // gives no count.
                let mut ref_n: HashMap<String, i128> = HashMap::new();
                let mut ref_cols = true;
                each_row(&popsim, '\t', |r| {
                    if r.get("sampleset").flatten() == Some(ss)
                        && r.get("REFERENCE").unwrap_or(Some("False")) != Some("True")
                    {
                        target.push(r);
                    } else if r.get("REFERENCE").flatten() == Some("True") {
                        match (r.get("SuperPop"), r.get("Unrelated")) {
                            (Some(Some(pop)), Some(Some("True"))) if !pop.is_empty() => {
                                *ref_n.entry(pop.to_owned()).or_insert(0) += 1;
                            }
                            (Some(_), Some(_)) => {}
                            _ => ref_cols = false,
                        }
                    }
                    Ok(())
                })?;
                if target.len() != 1 {
                    return Err(format!(
                        "{} has {} rows for {ss}, expected 1",
                        basename(&popsim),
                        target.len()
                    ));
                }
                let p = target.pop().unwrap_or_else(|| unreachable!());
                let g = p
                    .get("MostSimilarPop")
                    .flatten()
                    .filter(|g| !g.is_empty())
                    .unwrap_or("NA");
                for pid in sums.keys() {
                    group.insert(pid.clone(), g.to_owned());
                }
                if ref_cols {
                    group_size = ref_n.get(g).copied();
                }
                pops = Some(p);
            }
            matches = matches_by_score(res, ss);
            if i.panel && !chrx_scored.is_empty() {
                // chrX rows given to pgsc_calc that its matches did not keep.
                for pid in &chrx_scored {
                    let Some(score) = matches.get(pid).filter(|m| !m.incomplete_x) else {
                        continue;
                    };
                    let text: &String = &chrx[pid];
                    let first = text.split_whitespace().next().unwrap_or("");
                    let n_x = crate::int(first)?;
                    let got = i128::from(score.x);
                    if got == 0 {
                        chrx.insert(
                            pid.clone(),
                            format!("{n_x} left out (not matched in the panel run)"),
                        );
                    } else if got < n_x {
                        chrx.insert(
                            pid.clone(),
                            format!(
                                "{got} scored, {} left out (not matched in the panel run)",
                                n_x - got
                            ),
                        );
                    }
                }
            }
        }
    }
    let below = matches!(i.outcome, Outcome::BelowThreshold(_));
    // pgsc_calc's low-confidence flag, or two groups at MIXED_MIN or more.
    let uncertain = pops.as_ref().is_some_and(|p| {
        let probs: Vec<(String, f64)> = p
            .iter()
            .filter_map(|(k, _)| {
                let g = k.strip_prefix("RF_P_")?;
                Some((g.to_owned(), float(p.get(k).flatten()?).ok()?))
            })
            .collect();
        let pop = p.get("MostSimilarPop").flatten().unwrap_or("");
        p.get("MostSimilarPop_LowConfidence").flatten() == Some("True")
            || mixed(&probs, pop).is_some_and(|(m, _)| m)
    });
    let variants_only = i.genotypes.is_some_and(|g| !g.lists_reference());
    let mut rows = Vec::with_capacity(totals.len());
    for (pid, (formatted_total, label)) in &totals {
        let omitted = left_out.get(pid).copied().unwrap_or(0);
        let t = &(*formatted_total + omitted);
        let m = matched.get(pid).copied().unwrap_or(0);
        let a = applies.get(pid).map_or("", String::as_str);
        let check = if a.is_empty() {
            ""
        } else if sex.is_empty() {
            SEX_NOT_DECLARED
        } else if sex == a {
            SEX_APPLIES
        } else {
            SEX_NOT_APPLICABLE
        };
        let ev: &[Eval] = evals.evals(pid);
        // The effect is printed only for the group pgsc_calc placed the
        // sample in, and only when that group is one the score was evaluated in.
        let g = group.get(pid).map_or("NA", String::as_str);
        let p = pct.get(pid).map_or("NA", String::as_str);
        // A percentile the panel gave goes when the genotypes list variants
        // only; the note says why. A score of the other sex has none anyway.
        let note = if variants_only && p != "NA" && !below && check != SEX_NOT_APPLICABLE {
            WITHHELD
        } else {
            ""
        };
        let p = if note.is_empty() { p } else { "NA" };
        let eff = if check == SEX_NOT_APPLICABLE || p == "NA" || below {
            String::new()
        } else {
            ev.iter()
                .find(|e| e.ancestry == g)
                .map(|e| {
                    let eff = e.shown();
                    if uncertain {
                        format!("{eff}; {EFFECT_PLACEMENT}")
                    } else {
                        eff
                    }
                })
                .unwrap_or_default()
        };
        let evaluated_in: Vec<&str> = ev.iter().map(|e| e.ancestry.as_str()).collect();
        let label = label.clone().unwrap_or_else(|| pid.clone());
        // Never recover a withheld percentile via the continuous adjustment.
        let z = norm.get(pid).copied().filter(|_| {
            check != SEX_NOT_APPLICABLE
                && !below
                && p.parse::<f64>().is_ok_and(|p| (0.0..=100.0).contains(&p))
                && sums
                    .get(pid)
                    .is_some_and(|v| v.parse::<f64>().is_ok_and(f64::is_finite))
        });
        let weight = matches.get(pid).and_then(|v| v.share(*t, m));
        let extra = [
            chrx.get(pid).cloned().unwrap_or_default(),
            ambig.get(pid).cloned().unwrap_or_default(),
            a.to_owned(),
            check.to_owned(),
            evaluated_in.join(";"),
            eff,
            note.to_owned(),
            z.map_or_else(String::new, |z| general(z, 10)),
            z.map_or_else(String::new, |z| fixed(norm_percentile(z), 1)),
            weight.map(|w| w.to_string()).unwrap_or_default(),
            i.input_kind.to_owned(),
        ];
        let head: [String; 8] = if below {
            [
                label,
                pid.clone(),
                "NA".into(),
                "NA".into(),
                t.to_string(),
                rate.get(pid)
                    .map(|&r| {
                        let pct = if omitted > 0 && *t > 0 {
                            r * (*formatted_total as f64) / (*t as f64)
                        } else {
                            r
                        };
                        fixed(pct, 1)
                    })
                    .unwrap_or_else(|| "NA".into()),
                "NA".into(),
                "NA".into(),
            ]
        } else {
            let pct_shown = if check == SEX_NOT_APPLICABLE { "NA" } else { p };
            [
                label,
                pid.clone(),
                sums.get(pid).cloned().unwrap_or_else(|| "NA".into()),
                m.to_string(),
                t.to_string(),
                if *t != 0 {
                    fixed(100.0 * m as f64 / *t as f64, 1)
                } else {
                    "0.0".into()
                },
                pct_shown.to_owned(),
                g.to_owned(),
            ]
        };
        let mut row: TableRow = Default::default();
        for (k, v) in head.into_iter().chain(extra).enumerate() {
            row[k] = v;
        }
        rows.push(row);
    }
    let mut ancestry = Vec::new();
    if let Some(p) = pops {
        let val = |k: &str| shown(p.get(k), "");
        ancestry.push(("population".to_owned(), val("MostSimilarPop")));
        // A variant-only input lacks the panel sites where the sample is
        // homozygous reference, and which sites are missing depends on the
        // sample's genotypes, so the projection is biased: the label is
        // low-confidence, and variants_only tells step 11 (ROH) not to pick
        // an allele-frequency group from it.
        ancestry.push((
            "population_low_confidence".to_owned(),
            if variants_only {
                "True".to_owned()
            } else {
                val("MostSimilarPop_LowConfidence")
            },
        ));
        if variants_only {
            ancestry.push(("variants_only".to_owned(), "True".to_owned()));
        }
        if let Some(n) = group_size {
            ancestry.push(("reference_group_size".to_owned(), n.to_string()));
        }
        let keys: Vec<&str> = p.iter().map(|(k, _)| k).collect();
        let mut rf: Vec<&str> = keys
            .iter()
            .copied()
            .filter(|k| k.starts_with("RF_P_"))
            .collect();
        rf.sort_unstable();
        for k in rf {
            ancestry.push((
                format!("probability_{}", &k[5..]),
                fmt_num(p.get(k).flatten()),
            ));
        }
        let mut pcs: Vec<(i128, &str)> = keys
            .iter()
            .filter(|k| k.starts_with("PC") && isdigit(&k[2..]))
            .filter_map(|k| crate::int(&k[2..]).ok().map(|n| (n, *k)))
            .collect();
        pcs.sort_by_key(|(n, _)| *n);
        for (_, k) in pcs {
            ancestry.push((k.to_owned(), fmt_num(p.get(k).flatten())));
        }
    }
    Ok((rows, ancestry))
}

/// The stdout line of one row.
fn line(r: &TableRow, pca_first: bool) -> String {
    let mut extra = if r[6] == "NA" {
        String::new()
    } else {
        format!(", percentile {} among {}", r[6], r[7])
    };
    if !r[15].is_empty() {
        let adjusted = format!(", PCA-adjusted percentile {} (Z_norm2 {})", r[16], r[15]);
        if pca_first {
            extra.insert_str(0, &adjusted);
        } else {
            extra.push_str(&adjusted);
        }
    }
    if r[11] == SEX_NOT_APPLICABLE {
        extra = format!(", {}-specific: {SEX_NOT_APPLICABLE}, no percentile", r[10]);
    } else if r[11] == SEX_NOT_DECLARED {
        extra.push_str(&format!(", {}-specific score: {SEX_NOT_DECLARED}", r[10]));
    }
    if let Ok(w) = r[17].parse() {
        extra.push_str(&format!(", {}", weight_note(w)));
    }
    if !r[13].is_empty() {
        extra.push_str(&format!(", effect in that group {}", r[13]));
    }
    if !r[14].is_empty() {
        extra.push_str(&format!(", {}", r[14]));
    }
    if r[3] == "NA" {
        format!(
            "  {} ({}): no sum, under pgsc_calc's minimum overlap ({}% of {} variants matched)",
            r[0], r[1], r[5], r[4]
        )
    } else {
        format!(
            "  {} ({}): sum {}, {} of {} variants matched ({}%){extra}",
            r[0], r[1], r[2], r[3], r[4], r[5]
        )
    }
}

/// The stdout note of a sample between two groups whose scores have a
/// percentile: the percentile ranks it among one of them only.
fn mixed_note(rows: &[TableRow], ancestry: &Ancestry) -> Option<String> {
    let kv = |k: &str| {
        ancestry
            .iter()
            .find(|(key, _)| key == k)
            .map_or("", |(_, v)| v.as_str())
    };
    if rows.iter().all(|r| r[6] == "NA") {
        return None;
    }
    let pop = kv("population");
    let probs = probabilities(ancestry.iter().map(|(k, v)| (k.as_str(), v.as_str())));
    let Some((true, second)) = mixed(&probs, pop) else {
        return None;
    };
    let rank = if rows.iter().any(|r| !r[15].is_empty()) {
        "each group percentile"
    } else {
        "each percentile"
    };
    Some(format!(
        "NOTE: the ancestry classifier gave both {pop} (probability {}) and {second} (probability \
         {}) {MIXED_MIN} or more: the sample may lie between them or match no reference group \
         well, and {rank} ranks it among {pop} samples only, so it may not fit",
        kv(&format!("probability_{pop}")),
        kv(&format!("probability_{second}"))
    ))
}

/// `og prs table ARGS`: the exit code.
pub fn cli(argv: &[String], out: &mut impl Write, err: &mut impl Write) -> u8 {
    let a = match args::parse(argv, OPTS) {
        Ok(a) => a,
        Err(e) => {
            let _ = write!(err, "{USAGE}");
            let _ = writeln!(err, "og prs table: error: {e}");
            return 2;
        }
    };
    let outcome = match a.get("--below-threshold").filter(|l| !l.is_empty()) {
        Some(log) => Outcome::BelowThreshold(log),
        None if a.flag("--zero-matches") => Outcome::ZeroMatches,
        None => Outcome::Scored,
    };
    let target = a.get("--target").filter(|t| !t.is_empty());
    let mut run = || -> Result<(), String> {
        let inputs = Inputs {
            results: a.text("--results"),
            sampleset: a.text("--sampleset"),
            scores: a.text("--scores"),
            input_kind: a.text("--input-kind"),
            outcome,
            sex: a.text("--sex"),
            panel: !a.text("--panel").is_empty(),
            genotypes: target.map(Genotypes::read).transpose()?,
        };
        let (rows, ancestry) = table(&inputs)?;
        // A score list without evaluations gives the table its older
        // columns; a call without --target, the columns before the note.
        let evaluated = rows.iter().any(|r| !r[12].is_empty());
        let noted = inputs.genotypes.is_some();
        let keep = |k: usize| match k {
            12 | 13 => evaluated,
            14 => noted,
            15..=17 => rows.iter().any(|r| !r[k].is_empty()),
            _ => true,
        };
        // A condition or an effect can hold a tab: such a cell is quoted, so
        // the collector reads each column back where it belongs.
        let mut body = Writer::new(Vec::new(), '\t');
        let cols: Vec<&str> = COLUMNS[..12]
            .iter()
            .chain(&EFFECT_COLUMNS)
            .chain([&NOTE_COLUMN])
            .chain(&OPTIONAL)
            .chain(&COLUMNS[12..])
            .enumerate()
            .filter(|(k, _)| keep(*k))
            .map(|(_, c)| *c)
            .collect();
        body.write_row(&cols).map_err(|e| e.to_string())?;
        for r in &rows {
            let cells: Vec<&str> = r
                .iter()
                .enumerate()
                .filter(|(k, _)| keep(*k))
                .map(|(_, c)| c.as_str())
                .collect();
            body.write_row(&cells).map_err(|e| e.to_string())?;
        }
        write_file(a.text("--out"), &body.into_inner())?;
        if let Some(anc) = a
            .get("--ancestry-out")
            .filter(|p| !p.is_empty() && !ancestry.is_empty())
        {
            let mut b = String::from("key\tvalue\n");
            let head = [
                ("sample", a.text("--sample")),
                ("reference_panel", a.text("--panel")),
            ];
            for (k, v) in head
                .iter()
                .map(|(k, v)| (*k, *v))
                .chain(ancestry.iter().map(|(k, v)| (k.as_str(), v.as_str())))
            {
                b.push_str(&format!("{k}\t{v}\n"));
            }
            write_file(anc, b.as_bytes())?;
        }
        let mixed = mixed_note(&rows, &ancestry);
        let pca_first = mixed.is_some()
            || ancestry
                .iter()
                .any(|(k, v)| k == "population_low_confidence" && v == "True");
        for r in &rows {
            writeln!(out, "{}", line(r, pca_first)).map_err(|e| e.to_string())?;
        }
        if let Some(g) = inputs.genotypes.filter(|g| !g.lists_reference()) {
            writeln!(
                out,
                "NOTE: hom-ref sites are absent from this input ({} of {} genotyped positions are \
                 reference calls), so a missing site adds nothing to the sum and the sums are \
                 biased; not comparable to published distributions, and no percentile is given",
                g.hom_ref, g.called
            )
            .map_err(|e| e.to_string())?;
        }
        if let Some(n) = mixed {
            writeln!(out, "{n}").map_err(|e| e.to_string())?;
        }
        Ok(())
    };
    finish(run(), err)
}

#[cfg(test)]
mod tests;
