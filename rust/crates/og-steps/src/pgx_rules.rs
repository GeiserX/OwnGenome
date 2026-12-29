//! Step 36's rules (`docs/36-pgx-consensus.md`): what reaches PharmCAT as
//! an outside call, and step 08's T1K and OptiType concordance table.
//!
//! ```text
//! og pgx outside-calls --calls OUT_CALLS.tsv --consensus OUT_CONSENSUS.tsv
//!                      [--hla T1K_genotype.tsv] [--optitype RESULT.tsv] [--require-optitype]
//!                      [--pypgx PYPGX_summary.tsv] [--cyrius CYRIUS.tsv]
//!                      [--depth-check CYP2D6_depth_check.tsv]
//! og pgx hla-concordance --t1k T1K_genotype.tsv --optitype RESULT.tsv --out OUT.tsv
//! ```
//!
//! PharmCAT types neither HLA nor CYP2D6 from a VCF, so this decides what
//! its outside-call file (`gene<TAB>diplotype`, PharmCAT's `-po`) holds:
//!
//! - HLA-A and HLA-B: T1K's two alleles at two fields (`*57:01`) when every
//!   allele has a quality above 0. A lone allele needs corroboration from
//!   OptiType before it can be passed as homozygous. A gene
//!   whose tied candidates, or an allele with an expression suffix, leave
//!   an allele PharmCAT acts on (A*31:01, B*15:02, B*57:01, B*58:01)
//!   uncertain is not passed: its reason reads `ambiguous: B*57:01
//!   possible (...)`, whatever order T1K printed the tie in. With
//!   `--optitype`, only when OptiType gives the same pair; with
//!   `--require-optitype` and no OptiType result, neither gene.
//! - CYP2D6: only when pypgx (step 32) and Cyrius (step 21) give the same
//!   diplotype and the depth check passed (which needs 10x in the flanks).
//!   One depth-based call alone can be a false whole-gene deletion that
//!   changes a prescription. A pypgx call whose defining variants are not
//!   all `PASS` or not of good quality (step 32's `Defining_filter` and
//!   `Quality`) reads `weak evidence (...)` in the Evidence column; Cyrius's
//!   agreement still passes it.
//!
//! The consensus table (`Gene Result Outside_call Reason Evidence`) says
//! for each of the three genes what each caller said and what was passed.
//! The two files are written together or not at all: both go to temporary
//! files first, and when the second rename fails the first file is removed,
//! so an outside call never stands without the consensus row behind it.
//!
//! This is `bin/pgx_outside_calls.py`'s outside calls and concordance table
//! rewritten; `tests/parity` holds it to the Python's bytes. The Python
//! kept the first of T1K's tied candidates and cut expression suffixes;
//! for those inputs og differs on purpose (`tests/i411_hla_ties.rs`).

use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufReader, Write};

use og_io::{Lines, Utf8};
use pycompat::csv::{DictReader, Quoting, Reader};

/// The consensus table's columns.
pub(crate) const CONSENSUS_HEADER: [&str; 5] =
    ["Gene", "Result", "Outside_call", "Reason", "Evidence"];
/// The concordance table's columns.
pub(crate) const CONCORDANCE_HEADER: [&str; 5] = ["Gene", "T1K", "OptiType", "Agree", "Note"];
/// The HLA genes step 36 can pass to PharmCAT.
pub const HLA_GENES: [&str; 2] = ["HLA-A", "HLA-B"];
/// The class I genes OptiType types.
pub const OPTITYPE_GENES: [&str; 3] = ["HLA-A", "HLA-B", "HLA-C"];
/// Diplotype texts that are no call, compared lower-cased.
pub const NO_CALL: [&str; 20] = [
    "",
    "none",
    "n/a",
    "na",
    "failed",
    "indeterminate",
    "not called",
    "unknown",
    ".",
    "?",
    "no_call",
    "no call",
    "uncalled",
    "missing",
    "undetermined",
    "no result",
    "not evaluated",
    "not determined",
    "not available",
    "null",
];

/// Whether `text` says that there is no call: one of [`NO_CALL`], in any
/// case, without the spaces around it, and with `_`, `-` and runs of
/// spaces read as one space (`No_Call`, `not-called`, `No  Result`).
/// Every reader of a call or of an allele asks this one rule, so a
/// spelling that one of them takes for no call is no call in all of them.
pub fn no_call_text(text: &str) -> bool {
    let words = pycompat::text::lower(strip(text)).replace(['_', '-'], " ");
    let words = words.split_whitespace().collect::<Vec<_>>().join(" ");
    NO_CALL.contains(&words.as_str())
}
/// The pypgx summary checked that a plain two-copy CYP2D6 call has the
/// expected ALT copies, strict phase across multi-site calls, and no
/// unexplained called ALT at any CYP2D6 defining site. This is the proof a
/// one-caller CYP2D6 result rests on.
pub const CYP2D6_GT_VERIFIED: &str = "ok (defining ALT copies, phase and sites verified)";
/// What step 32 wrote when it counted the ALT copies of a plain two-copy
/// call without verifying phase or scanning other defining sites for
/// unexplained ALTs. It still reads as non-weak quality for consensus, and
/// it is no longer proof for a one-caller result: rerun step 32.
pub const CYP2D6_GT_DOSAGE_OK: &str = "ok (defining ALT copies verified)";
/// What step 32 wrote before it counted the copies: each defining ALT was
/// in the sample's GT, on any number of copies, for any kind of call. It
/// still reads as a quality with nothing weak in it, and it is no proof: a
/// run that has it is from before the copies were counted.
pub const CYP2D6_GT_PRESENT: &str = "ok (defining ALT genotypes verified)";
/// The step 32 phenotype of a PyPGx phenotype-rule gene (other than CYP2D6,
/// TPMT, and NUDT15) whose defining-site VCF evidence does not verify the call.
pub const PYPGX_EVIDENCE_HOLD: &str = "Indeterminate (defining-site variant evidence)";
/// Explicit allowlist of the nine PyPGx phenotype-rule genes beyond CYP2D6,
/// TPMT, and NUDT15. Used directly so missing tables or an unknown target gene
/// never drag NAT2 or the other 16 no-rule genes onto `PYPGX_EVIDENCE_HOLD`.
pub const PYPGX_PHENOTYPE_GENES: [&str; 9] = [
    "CYP2C19", "CYP2B6", "SLCO1B1", "G6PD", "CYP2C9", "CYP3A5", "DPYD", "UGT1A1", "IFNL3",
];
/// Why step 21 could not provide a second short-read call.
pub const CYRIUS_NOT_INSTALLED: &str =
    "Cyrius is not installed for this version (setup.sh --cyrius)";
/// The reason a lone CYP2D6 caller is not passed on.
pub(crate) const ONE_CALLER: &str =
    "one caller only: a second caller must agree (Cyrius: setup.sh --cyrius)";
const ONE_HLA_ALLELE: &str = "T1K reports one allele: homozygous or a missing second copy";
const NO_OPTITYPE: &str = "the second caller was asked for (HLA_QC), but there is no OptiType result: step 08 did not finish it";

/// Why a tool stopped: the message after `ERROR: `.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Error(pub String);

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl Error {
    /// An I/O error on `path`, worded as Python's `OSError`.
    pub fn io(e: &io::Error, path: &str) -> Error {
        if e.kind() == io::ErrorKind::InvalidData {
            Error(format!("'utf-8' codec can't decode {path}: {e}"))
        } else {
            Error(og_filters::os_error(e, path))
        }
    }
}

// --- reading ----------------------------------------------------------------

/// The lines of `path` as Python's `open()` iterates them: universal
/// newlines, each with its `\n` (none on a last line without one). Plain
/// text only: Python's `open` does not inflate gzip.
pub(crate) struct TextLines {
    lines: Option<Lines<BufReader<File>>>,
}

impl TextLines {
    pub(crate) fn open(path: &str, utf8: Utf8) -> Result<TextLines, Error> {
        let f = File::open(path).map_err(|e| Error::io(&e, path))?;
        if f.metadata().is_ok_and(|m| m.is_dir()) {
            return Err(Error::io(&io::Error::from_raw_os_error(21), path));
        }
        Ok(TextLines {
            lines: Some(Lines::new(BufReader::new(f), utf8)),
        })
    }
}

impl Iterator for TextLines {
    type Item = io::Result<String>;

    fn next(&mut self) -> Option<Self::Item> {
        let lines = self.lines.as_mut()?;
        let mut line = String::new();
        match lines.read_line(&mut line) {
            Ok(true) => Some(Ok(line)),
            Ok(false) => {
                self.lines = None;
                None
            }
            Err(e) => {
                self.lines = None;
                Some(Err(e))
            }
        }
    }
}

/// A csv reader error as `ERROR: {e}` words it.
fn csv_error(e: pycompat::csv::Error, path: &str) -> Error {
    match e {
        pycompat::csv::Error::Io(e) => Error::io(&e, path),
        other => Error(other.to_string()),
    }
}

/// `line.rstrip("\n")`.
fn chomp(line: &str) -> &str {
    line.strip_suffix('\n').unwrap_or(line)
}

/// Python's `s.strip()`.
pub(crate) fn strip(s: &str) -> &str {
    pycompat::text::strip(s, None)
}

/// [`no_call_text`].
fn no_call(d: &str) -> bool {
    no_call_text(d)
}

// --- HLA --------------------------------------------------------------------

/// The HLA alleles PharmCAT acts on, at two fields: its HLA-A and HLA-B
/// phenotypes say whether each of these is present (`*57:01 positive`).
pub(crate) const PHARMCAT_HLA: [(&str, &str); 4] = [
    ("HLA-A", "*31:01"),
    ("HLA-B", "*15:02"),
    ("HLA-B", "*57:01"),
    ("HLA-B", "*58:01"),
];

/// The IPD-IMGT/HLA expression suffix of an allele name (`N` null, `L`
/// low, `S` secreted, `C` cytoplasm, `A` aberrant, `Q` questionable): a
/// letter right after the last digit.
fn suffix(name: &str) -> Option<char> {
    let mut rev = name.chars().rev();
    let last = rev.next()?;
    let before = rev.next()?;
    ("NLSCAQ".contains(last) && before.is_ascii_digit()).then_some(last)
}

/// One HLA allele name, read strictly: the locus (`B`, `DQB1`; `HLA-` in
/// front of it is optional), `*`, one to four fields of two to four ASCII
/// digits joined by `:`, and at most one expression suffix right after the
/// last field (`B*57`, `HLA-B*57:01`, `DQB1*02:01:01`, `B*57:01:01N`).
/// `B*?`, `B*57:xx`, `B*57:1`, `B*57:01:` and `B*57:01N:01` are none.
///
/// Step 36, the summary and the export all read an allele through this
/// one parser, and they read every candidate of T1K's field
/// ([`hla_slot`]) before one of them is cut short or chosen. A text one
/// of them refuses is so an allele name in none of them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HlaName {
    /// The locus without `HLA-`.
    pub locus: String,
    /// The numeric fields, as written.
    pub fields: Vec<String>,
    /// The expression suffix, one of `N`, `L`, `S`, `C`, `A`, `Q`.
    pub suffix: Option<char>,
}

impl HlaName {
    pub fn parse(name: &str) -> Option<HlaName> {
        let (locus, rest) = bare_hla_name(name).split_once('*')?;
        let symbol = |b: u8| b.is_ascii_uppercase() || b.is_ascii_digit();
        if locus.is_empty() || !locus.bytes().all(symbol) {
            return None;
        }
        let (rest, suffix) = match rest.chars().last() {
            Some(letter) if "NLSCAQ".contains(letter) => (&rest[..rest.len() - 1], Some(letter)),
            _ => (rest, None),
        };
        let fields: Vec<&str> = rest.split(':').collect();
        let field = |f: &&str| (2..=4).contains(&f.len()) && f.bytes().all(|b| b.is_ascii_digit());
        ((1..=4).contains(&fields.len()) && fields.iter().all(field)).then(|| HlaName {
            locus: locus.to_owned(),
            fields: fields.into_iter().map(str::to_owned).collect(),
            suffix,
        })
    }
}

/// Every candidate of one T1K allele field (candidates are separated by
/// commas) as an allele name of `gene`, or `None` when one of them is no
/// allele name ([`HlaName`]) or names another locus. One candidate that
/// cannot be read leaves the whole field unread: nothing says that the
/// copy is one of the others.
pub fn hla_slot(gene: &str, allele: &str) -> Option<Vec<HlaName>> {
    let locus = bare_hla_name(gene);
    let names = allele
        .split(',')
        .map(HlaName::parse)
        .collect::<Option<Vec<_>>>()?;
    names.iter().all(|n| n.locus == locus).then_some(names)
}

/// A field step 36 can judge: every candidate is an allele name of the
/// gene with two fields or more ([`hla_slot`]). PharmCAT answers for an
/// allele of two fields.
fn passable_slot(gene: &str, allele: &str) -> bool {
    hla_slot(gene, allele).is_some_and(|names| names.iter().all(|n| n.fields.len() >= 2))
}

/// How one T1K allele field stands to an allele group (`B*57:01`,
/// `DQB1*02`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HlaMatch {
    /// Every candidate is an expressed allele of the group.
    Yes,
    /// No candidate is of the group.
    No,
    /// Neither: the field cannot be read ([`hla_slot`]), only some
    /// candidates are of the group, one is typed to fewer fields than the
    /// group and fits it so far (`B*57`), or one of the group has an
    /// expression suffix other than `L` (`B*57:01N`, `B*57:01:01Q`).
    Mixed,
}

/// [`HlaMatch`] of T1K's allele field `allele` and `group`. The fields are
/// compared after the expression suffix is taken off, so `B*57:01N` is of
/// the group `B*57:01` as `B*57:01:01N` is: not expressed as written, and
/// not a copy that rules the group out.
pub fn hla_slot_match(allele: &str, group: &str) -> HlaMatch {
    let Some(group) = HlaName::parse(group) else {
        return HlaMatch::Mixed;
    };
    let Some(names) = hla_slot(&group.locus, allele) else {
        return HlaMatch::Mixed;
    };
    let hits: Vec<HlaMatch> = names
        .iter()
        .map(|n| {
            let shared = n.fields.len().min(group.fields.len());
            if n.fields[..shared] != group.fields[..shared] {
                HlaMatch::No
            } else if n.fields.len() < group.fields.len() || n.suffix.is_some_and(|s| s != 'L') {
                HlaMatch::Mixed
            } else {
                HlaMatch::Yes
            }
        })
        .collect();
    if hits.iter().all(|h| *h == HlaMatch::Yes) {
        HlaMatch::Yes
    } else if hits.iter().all(|h| *h == HlaMatch::No) {
        HlaMatch::No
    } else {
        HlaMatch::Mixed
    }
}

/// `'HLA-B*57:01:01:02'` cut to `'*57:01'`. An expression suffix stays:
/// `'HLA-A*02:53:01N'` is `'*02:53N'`, the null allele's two-field name.
pub fn two_fields(allele: &str, gene: &str) -> String {
    let allele = bare_hla_name(allele);
    let gene = bare_hla_name(gene);
    let name = allele.strip_prefix(gene).unwrap_or(allele);
    let name = if name.starts_with('*') {
        name.to_owned()
    } else {
        format!("*{name}")
    };
    let mut cut = name.split(':').take(2).collect::<Vec<_>>().join(":");
    if let Some(s) = suffix(&name)
        && suffix(&cut).is_none()
    {
        cut.push(s);
    }
    cut
}

/// A two-field name without its expression suffix: the name PharmCAT
/// reads (`*02:53N` is `*02:53`).
fn expressed(name: &str) -> &str {
    if suffix(name).is_some() {
        &name[..name.len() - 1]
    } else {
        name
    }
}

/// The two-field names of one T1K allele: T1K writes equally likely
/// candidates comma-separated (`HLA-B*57:01:01,HLA-B*58:01:01`). Sorted,
/// without repeats, so a tie reads the same in either print order; one
/// name unless the candidates differ at two fields.
fn candidates(gene: &str, allele: &str) -> Vec<String> {
    let mut names: Vec<String> = allele
        .split(',')
        .map(strip)
        .filter(|c| !c.is_empty())
        .map(|c| two_fields(c, gene))
        .collect();
    if names.is_empty() {
        names.push(two_fields(allele, gene));
    }
    names.sort();
    names.dedup();
    names
}

/// `a and b`, `a, b and c`.
fn and_list(items: &[String]) -> String {
    match items {
        [] => String::new(),
        [one] => one.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// Why T1K's call of `gene` cannot go to PharmCAT, or `None` when it can.
/// `alleles` are T1K's allele fields (one or two, each possibly a tie).
///
/// PharmCAT reads HLA-A and HLA-B as present or absent per allele of
/// `PHARMCAT_HLA`. Such an allele is certain when one of T1K's alleles
/// is it and nothing else, and absent when no candidate names it. In
/// between, a tie that holds it beside another candidate, or a form with
/// an expression suffix (`*57:01:01N`), PharmCAT's answer would depend on
/// which candidate we picked: the call is ambiguous and is not passed.
/// A tie or a null that names no such allele changes no PharmCAT answer.
pub fn pharmcat_ambiguity(gene: &str, alleles: &[&str]) -> Option<String> {
    // Every candidate is read before one is cut to two fields: a text
    // that is no allele name must not pass as the name it starts with.
    if alleles.iter().any(|a| !passable_slot(gene, a)) {
        return Some(NO_HLA_ALLELE_NAME.to_owned());
    }
    let lists: Vec<Vec<String>> = alleles.iter().map(|a| candidates(gene, a)).collect();
    let mut possible = Vec::new();
    let mut causes: Vec<String> = Vec::new();
    for (g, risk) in PHARMCAT_HLA {
        if g != gene {
            continue;
        }
        let certain = lists.iter().any(|l| l.len() == 1 && l[0] == risk);
        let named: Vec<&Vec<String>> = lists
            .iter()
            .filter(|l| l.iter().any(|c| expressed(c) == risk))
            .collect();
        if certain || named.is_empty() {
            continue;
        }
        possible.push(format!("{}{risk} possible", &gene["HLA-".len()..]));
        for l in named {
            let cause = if l.len() > 1 {
                format!("T1K ties {} on one allele", and_list(l))
            } else {
                format!("T1K calls {}, with an expression suffix", l[0])
            };
            if !causes.contains(&cause) {
                causes.push(cause);
            }
        }
    }
    (!possible.is_empty())
        .then(|| format!("ambiguous: {} ({})", possible.join(", "), causes.join("; ")))
}

/// Step 36's reason for withholding an HLA gene one of whose T1K alleles
/// has quality 0 or below.
pub const UNUSABLE_T1K_ALLELE: &str =
    "T1K gives an allele quality 0 or below (T1K says to ignore it)";

/// One T1K allele: its name and quality (-1 when the quality is not a number).
#[derive(Debug, Clone, PartialEq)]
pub struct Allele {
    pub name: String,
    pub quality: f64,
}

impl Allele {
    /// T1K says to ignore an allele with quality 0 or below; a quality
    /// that is not a finite number is no better.
    fn unusable(&self) -> bool {
        !self.quality.is_finite() || self.quality <= 0.0
    }
}

fn bare_hla_name(name: &str) -> &str {
    let name = strip(name);
    name.strip_prefix("HLA-").unwrap_or(name)
}

/// Whether two T1K rows carry the same allele candidates and qualities.
/// Alleles are unphased, and candidate order within an allele is immaterial.
pub fn same_t1k_evidence(left: &[Allele], right: &[Allele]) -> bool {
    fn names(name: &str) -> Vec<&str> {
        let mut names: Vec<_> = name
            .split(',')
            .map(bare_hla_name)
            .filter(|name| !name.is_empty())
            .collect();
        names.sort_unstable();
        names.dedup();
        names
    }
    let same = |a: &Allele, b: &Allele| a.quality == b.quality && names(&a.name) == names(&b.name);
    match (left, right) {
        ([], []) => true,
        ([a], [b]) => same(a, b),
        ([a, b], [c, d]) => (same(a, c) && same(b, d)) || (same(a, d) && same(b, c)),
        _ => false,
    }
}

/// T1K's alleles per gene, for the genes asked for. T1K's genotype TSV:
/// gene, number of distinct alleles, then allele, abundance, quality twice
/// (`.` when there is no second allele). A conflicting locus stores `None`.
pub(crate) type T1k = Vec<(String, Option<Vec<Allele>>)>;

const CONFLICTING_T1K_ROWS: &str = "T1K reported conflicting rows for this locus";

/// A missing row has an empty slice. Conflicting rows have no usable call.
fn alleles_of<'a>(t1k: &'a T1k, gene: &str) -> Option<&'a [Allele]> {
    t1k.iter()
        .find(|(g, _)| g == gene)
        .map_or(Some(&[]), |(_, alleles)| alleles.as_deref())
}

/// Reads T1K's genotype TSV for `genes`.
pub fn read_t1k(path: &str, genes: &[&str]) -> Result<T1k, Error> {
    let mut out: T1k = Vec::new();
    for line in TextLines::open(path, Utf8::Strict)? {
        let line = line.map_err(|e| Error::io(&e, path))?;
        let fields: Vec<&str> = chomp(&line).split('\t').collect();
        if fields.len() < 3 || !genes.contains(&fields[0]) {
            continue;
        }
        let alleles = [2, 5]
            .into_iter()
            .filter_map(|i| {
                let name = *fields.get(i)?;
                if matches!(name, "" | ".") {
                    return None;
                }
                let quality = fields
                    .get(i + 2)
                    .and_then(|q| pycompat::num::parse_float(q).ok())
                    .unwrap_or(-1.0);
                // Every candidate stays, an empty one too (`HLA-B*57:01,`,
                // `,HLA-B*57:01`, a bare `HLA-`): [`hla_slot`] must see
                // the field as T1K wrote it, before anything is dropped.
                let name = name
                    .split(',')
                    .map(bare_hla_name)
                    .map(|name| format!("HLA-{name}"))
                    .collect::<Vec<_>>()
                    .join(",");
                Some(Allele { name, quality })
            })
            .collect::<Vec<_>>();
        match out.iter_mut().find(|(g, _)| g == fields[0]) {
            Some((_, recorded)) => {
                if recorded
                    .as_ref()
                    .is_some_and(|first| !same_t1k_evidence(first, &alleles))
                {
                    *recorded = None;
                }
            }
            None => out.push((fields[0].to_owned(), Some(alleles))),
        }
    }
    Ok(out)
}

/// OptiType's two-field calls per class I gene, in [`OPTITYPE_GENES`]
/// order. Empty for a file step 08 wrote instead (a `#` line saying why
/// OptiType did not run): no call for any gene.
pub type OptiType = Vec<(&'static str, Vec<String>)>;

/// Reads OptiType's result TSV: an index column, then `A1 A2 B1 B2 C1 C2
/// Reads Objective`, alleles as `A*01:01`.
pub fn read_optitype(path: &str) -> Result<OptiType, Error> {
    let mut lines = Vec::new();
    for line in TextLines::open(path, Utf8::Strict)? {
        let line = line.map_err(|e| Error::io(&e, path))?;
        if !strip(&line).is_empty() && !line.starts_with('#') {
            lines.push(Ok::<_, io::Error>(line));
        }
    }
    let mut rows = Vec::new();
    for row in Reader::new(lines.into_iter(), '\t', Quoting::Minimal) {
        rows.push(row.map_err(|e| csv_error(e, path))?);
        if rows.len() == 2 {
            break;
        }
    }
    if rows.len() < 2 {
        return Ok(Vec::new());
    }
    let col = |name: &str| rows[0].iter().rposition(|h| strip(h) == name);
    let mut out = Vec::new();
    for gene in OPTITYPE_GENES {
        let letter = &gene["HLA-".len()..];
        let mut calls = Vec::new();
        for k in [format!("{letter}1"), format!("{letter}2")] {
            let v = col(&k)
                .and_then(|i| rows[1].get(i))
                .map_or("", |v| strip(v));
            if !v.is_empty() && !no_call(v) {
                let bare = if v.starts_with(&format!("{letter}*")) {
                    &v[letter.len()..]
                } else {
                    v
                };
                // A text that is no allele name of the gene stays as
                // written: it is the same as no name T1K can give.
                // OptiType may write the locus (`B*57:01`, `HLA-B*57:01`)
                // or leave it out.
                let full = if v.contains('*') && !v.starts_with('*') {
                    v.to_owned()
                } else {
                    format!("{letter}*{}", v.trim_start_matches('*'))
                };
                // One cell is one allele: a cell of several candidates
                // (`B*57:01:01,B*15:02`) is none, and must not be cut to
                // its first.
                if !full.contains(',') && passable_slot(gene, &full) {
                    calls.push(two_fields(bare, gene));
                } else {
                    calls.push(v.to_owned());
                }
            }
        }
        out.push((gene, calls));
    }
    Ok(out)
}

/// OptiType's calls of `gene`, none when it made none.
fn optitype_of<'a>(ot: &'a OptiType, gene: &str) -> &'a [String] {
    ot.iter()
        .find(|(g, _)| *g == gene)
        .map_or(&[], |(_, c)| c.as_slice())
}

/// T1K's observed alleles as their two-field candidate lists.
fn optitype_comparison_pair(gene: &str, alleles: &[Allele]) -> Vec<Vec<String>> {
    alleles.iter().map(|a| candidates(gene, &a.name)).collect()
}

/// T1K's pair as text: `*01:01/*26:01`, tied candidates comma-separated.
fn pair_text(pair: &[Vec<String>]) -> String {
    pair.iter()
        .map(|l| l.join(","))
        .collect::<Vec<_>>()
        .join("/")
}

/// OptiType's pair against T1K's: OptiType's two alleles in T1K's order
/// when each is one of the candidates of a different T1K allele. A single
/// T1K allele requires two identical OptiType calls of one candidate.
fn match_pair(t1k: &[Vec<String>], ot: &[String]) -> Option<Vec<String>> {
    let [o1, o2] = ot else { return None };
    if let [one] = t1k {
        return (o1 == o2 && one.contains(o1)).then(|| ot.to_vec());
    }
    let [t1, t2] = t1k else { return None };
    if t1.contains(o1) && t2.contains(o2) {
        Some(vec![o1.clone(), o2.clone()])
    } else if t1.contains(o2) && t2.contains(o1) {
        Some(vec![o2.clone(), o1.clone()])
    } else {
        None
    }
}

/// Whether a step 36 diploid call is compatible with both saved T1K alleles.
pub fn hla_consensus_matches_t1k(gene: &str, alleles: &[&str], consensus: &str) -> bool {
    let [first, second] = alleles else {
        return false;
    };
    let pair = [candidates(gene, first), candidates(gene, second)];
    let calls = consensus.split('/').map(str::to_owned).collect::<Vec<_>>();
    pharmcat_ambiguity(gene, alleles).is_none()
        && match_pair(&expressed_pair(&pair), &calls).is_some()
}

/// Whether the callers agree after removing an expression suffix from
/// the other allele, while T1K directly supports the requested marker.
pub fn hla_marker_suffix_agreement(
    gene: &str,
    alleles: &[&str],
    optitype: &str,
    marker: &str,
) -> bool {
    let [first, second] = alleles else {
        return false;
    };
    let pair = [candidates(gene, first), candidates(gene, second)];
    let ([a], [b]) = (pair[0].as_slice(), pair[1].as_slice()) else {
        return false;
    };
    if ![a.as_str(), b.as_str()].contains(&marker)
        || [a, b]
            .iter()
            .any(|name| expressed(name) == marker && name.as_str() != marker)
        || pharmcat_ambiguity(gene, alleles).is_some()
    {
        return false;
    }
    let calls: Vec<_> = optitype.split('/').map(str::to_owned).collect();
    match_pair(&pair, &calls).is_none() && match_pair(&expressed_pair(&pair), &calls).is_some()
}

/// Two allele pairs are the same pair, in either order.
fn same_pair(a: &[String], b: &[String]) -> bool {
    let (mut a, mut b) = (a.to_vec(), b.to_vec());
    a.sort();
    b.sort();
    a.len() == 2 && a == b
}

/// What the T1K-only path passes for a pair with a tie or a suffix that
/// changes no PharmCAT answer: per allele its first candidate, without the
/// suffix, and a note for each allele that was flattened so.
fn stand_in(pair: &[Vec<String>]) -> (Vec<String>, String) {
    let mut names = Vec::new();
    let mut notes: Vec<String> = Vec::new();
    for l in pair {
        let name = expressed(&l[0]).to_owned();
        let note = if l.len() > 1 {
            format!(
                "T1K ties {} on one allele, passed as {name}: PharmCAT acts on none of them",
                and_list(l)
            )
        } else if l[0] != name {
            format!("T1K's {} passed as {name}: PharmCAT acts on neither", l[0])
        } else {
            String::new()
        };
        if !note.is_empty() && !notes.contains(&note) {
            notes.push(note);
        }
        names.push(name);
    }
    let notes = notes.iter().map(|n| format!("; {n}")).collect();
    (names, notes)
}

/// T1K's pair with every candidate's expression suffix cut: the names
/// PharmCAT reads (`*02:53N` is `*02:53`).
fn expressed_pair(pair: &[Vec<String>]) -> Vec<Vec<String>> {
    pair.iter()
        .map(|l| l.iter().map(|c| expressed(c).to_owned()).collect())
        .collect()
}

/// A note for each of T1K's candidates whose expression suffix was cut to
/// give one of the `passed` names, as [`stand_in`] writes it.
fn suffix_notes(pair: &[Vec<String>], passed: &[String]) -> String {
    let mut notes: Vec<String> = Vec::new();
    for c in pair.iter().flatten() {
        let name = expressed(c);
        if name != c.as_str() && passed.iter().any(|p| p == name) {
            let note = format!("; T1K's {c} passed as {name}: PharmCAT acts on neither");
            if !notes.contains(&note) {
                notes.push(note);
            }
        }
    }
    notes.concat()
}

/// What step 36 decided for one gene.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Decision {
    /// Passed to PharmCAT as this diplotype.
    Passed(String),
    /// Not passed: the Result cell (`not typed` or `indeterminate`).
    Withheld(&'static str),
}

/// One row of the consensus table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub gene: &'static str,
    pub decision: Decision,
    pub reason: String,
    pub evidence: String,
}

impl Row {
    fn withheld(gene: &'static str, result: &'static str, reason: &str, evidence: &str) -> Row {
        Row {
            gene,
            decision: Decision::Withheld(result),
            reason: reason.to_owned(),
            evidence: evidence.to_owned(),
        }
    }

    /// The table's cells.
    pub fn cells(&self) -> [&str; 5] {
        let (result, passed) = match &self.decision {
            Decision::Passed(d) => (d.as_str(), "yes"),
            Decision::Withheld(r) => (*r, "no"),
        };
        [self.gene, result, passed, &self.reason, &self.evidence]
    }
}

/// The decision for one HLA gene. `t1k`: T1K's calls, or `None` when step
/// 08 did not run; `optitype`: OptiType's, or `None` without a result;
/// `need_optitype`: the second caller was asked for.
pub fn hla_row(
    gene: &'static str,
    t1k: Option<&T1k>,
    optitype: Option<&OptiType>,
    need_optitype: bool,
) -> Row {
    let Some(t1k) = t1k else {
        return Row::withheld(gene, "not typed", "HLA typing (step 08) did not run", "-");
    };
    let Some(alleles) = alleles_of(t1k, gene) else {
        return Row::withheld(gene, "indeterminate", CONFLICTING_T1K_ROWS, "-");
    };
    if alleles.is_empty() {
        return Row::withheld(gene, "not typed", "T1K reported no allele", "-");
    }
    let mut evidence = alleles
        .iter()
        .map(|a| {
            format!(
                "{} (quality {})",
                a.name,
                pycompat::fmt::general(a.quality, 6)
            )
        })
        .collect::<Vec<_>>()
        .join("; ");
    if let Some(ot) = optitype {
        let calls = optitype_of(ot, gene);
        let said = if calls.is_empty() {
            "no call".to_owned()
        } else {
            calls.join("/")
        };
        evidence = format!("T1K: {evidence}; OptiType: {said}");
    }
    // Every candidate of every allele is read first, before a tie is cut
    // to one name or a name to two fields (`HLA-B*57:01:xx` is no
    // `*57:01`, and `HLA-B*07:01,HLA-B*?` is no `*07:01`).
    if alleles.iter().any(|a| !passable_slot(gene, &a.name)) {
        return Row::withheld(gene, "indeterminate", NO_HLA_ALLELE_NAME, &evidence);
    }
    if alleles.iter().any(Allele::unusable) {
        return Row::withheld(gene, "indeterminate", UNUSABLE_T1K_ALLELE, &evidence);
    }
    // Before OptiType: its agreement with one tied candidate must not
    // decide what PharmCAT reads.
    let names: Vec<&str> = alleles.iter().map(|a| a.name.as_str()).collect();
    if let Some(why) = pharmcat_ambiguity(gene, &names) {
        return Row::withheld(gene, "indeterminate", &why, &evidence);
    }
    if optitype.is_none() && need_optitype {
        return Row::withheld(gene, "indeterminate", NO_OPTITYPE, &evidence);
    }
    if optitype.is_none() && alleles.len() == 1 {
        return Row::withheld(gene, "indeterminate", ONE_HLA_ALLELE, &evidence);
    }
    let pair = optitype_comparison_pair(gene, alleles);
    let tied = pair.iter().any(|l| l.len() > 1);
    match optitype {
        Some(ot) => {
            let calls = optitype_of(ot, gene);
            // OptiType never calls a null, so it is compared with the names
            // PharmCAT reads: a suffix that could touch a drug allele has
            // returned above, so what is left names none (*02:53N is *02:53).
            let read = expressed_pair(&pair);
            // T1K's pair as OptiType reads it: OptiType's own pair when it
            // is one of T1K's choices, else T1K's first candidates.
            let names = match_pair(&read, calls)
                .unwrap_or_else(|| read.iter().map(|l| l[0].clone()).collect());
            if calls.is_empty() {
                let why = "OptiType, the second caller, made no call";
                Row::withheld(gene, "indeterminate", why, &evidence)
            } else if calls.len() == 1 {
                let why = "OptiType reported only one allele";
                Row::withheld(gene, "indeterminate", why, &evidence)
            } else if !same_pair(&names, calls) {
                let why = "T1K and OptiType disagree at two fields";
                Row::withheld(gene, "indeterminate", why, &evidence)
            } else {
                let mut reason = "T1K and OptiType (step 08), which agree at two fields".to_owned();
                if alleles.len() == 1 {
                    reason.push_str("; OptiType called two copies of T1K's one reported allele");
                }
                if tied {
                    reason.push_str(
                        "; T1K ties candidates on one allele, and OptiType's call is one of them",
                    );
                }
                reason.push_str(&suffix_notes(&pair, &names));
                passed_hla(gene, &names, reason, evidence)
            }
        }
        None => {
            let (names, notes) = stand_in(&pair);
            passed_hla(gene, &names, format!("T1K (step 08){notes}"), evidence)
        }
    }
}

/// Step 36's reason for withholding an HLA gene whose result is not two
/// HLA allele names of that gene.
pub const NO_HLA_ALLELE_NAME: &str =
    "a caller's allele is no HLA allele name of two fields or more";

/// The row that passes `names` on for an HLA gene, when they are a result
/// step 36 can pass ([`is_passed_call`]); the gene is withheld otherwise.
/// The names come from the callers' files, so a text in the place of an
/// allele (`HLA-A*?`) would else go to PharmCAT as written.
fn passed_hla(gene: &'static str, names: &[String], reason: String, evidence: String) -> Row {
    let result = names.join("/");
    if !is_passed_call(gene, &result) {
        return Row::withheld(gene, "indeterminate", NO_HLA_ALLELE_NAME, &evidence);
    }
    Row {
        gene,
        decision: Decision::Passed(result),
        reason,
        evidence,
    }
}

/// Step 08's concordance table: per class I gene the two-field calls of
/// both callers and whether they agree (`yes`, `no` or `not compared`).
/// T1K's tied candidates are comma-separated, and an expression suffix
/// stays (`*02:53N` does not agree with OptiType's `*02:53`, though step 36
/// passes that pair: OptiType never calls a null).
pub fn concordance_rows(t1k: &T1k, optitype: &OptiType) -> Vec<[String; 5]> {
    let mut rows = Vec::new();
    for gene in OPTITYPE_GENES {
        let called = alleles_of(t1k, gene);
        let alleles = called.unwrap_or_default();
        let ot = optitype_of(optitype, gene);
        let pair = optitype_comparison_pair(gene, alleles);
        let t_txt = if called.is_none() {
            "unresolved".to_owned()
        } else if alleles.is_empty() {
            "no call".to_owned()
        } else {
            pair_text(&pair)
        };
        let o_txt = if ot.is_empty() {
            "no call".to_owned()
        } else {
            ot.join("/")
        };
        let names: Vec<&str> = alleles.iter().map(|a| a.name.as_str()).collect();
        let mut suffix_only = false;
        let (agree, mut note) = if called.is_none() {
            ("not compared", CONFLICTING_T1K_ROWS.to_owned())
        } else if alleles.is_empty() || ot.is_empty() {
            ("not compared", "a caller made no call".to_owned())
        } else if ot.len() == 1 {
            (
                "not compared",
                "OptiType reported only one allele".to_owned(),
            )
        } else if alleles.iter().any(Allele::unusable) {
            (
                "not compared",
                "T1K gives an allele quality 0 or below".to_owned(),
            )
        } else if let Some(why) = pharmcat_ambiguity(gene, &names) {
            ("not compared", why)
        } else if match_pair(&pair, ot).is_some() {
            if pair.iter().any(|l| l.len() > 1) {
                (
                    "yes",
                    "T1K ties candidates on one allele; OptiType's call is one of them".to_owned(),
                )
            } else {
                ("yes", "-".to_owned())
            }
        } else if match_pair(&expressed_pair(&pair), ot).is_some() {
            // OptiType calls no null; step 36 compares it with the names
            // PharmCAT reads, so this pair still reaches PharmCAT.
            suffix_only = true;
            (
                "no",
                "T1K's call has an expression suffix, which OptiType never calls".to_owned(),
            )
        } else {
            ("no", "the callers disagree at two fields".to_owned())
        };
        if alleles.len() == 1 && agree == "yes" {
            note = "OptiType called two copies of T1K's one reported allele".to_owned();
        }
        if HLA_GENES.contains(&gene) && agree != "yes" {
            note.push_str(if suffix_only {
                "; step 36 passes it to PharmCAT without the suffix"
            } else {
                "; step 36 does not pass it to PharmCAT"
            });
        }
        rows.push([gene.to_owned(), t_txt, o_txt, agree.to_owned(), note]);
    }
    rows
}

// --- CYP2D6 -----------------------------------------------------------------

/// A diplotype that is a call: not a no-call text, one call, and exactly
/// two haplotypes, each one allele or a tandem of alleles joined by `+`
/// (`*36x2+*10`). An allele that is a no-call text (`*1/Indeterminate`,
/// `*4+?/*1`), or any text that names Indeterminate, is no call either,
/// so it can neither agree nor disagree with the other caller.
///
/// A text with three parts is no diplotype, whatever the parts are: `/`
/// stands only between the two haplotypes. `*4/*4/*4` names no pair, and
/// `*4/N/A` is `*4` beside a no-call (`N/A`) whose own `/` hid it from a
/// check of each part.
pub fn is_call(diplotype: &str) -> bool {
    let d = strip(diplotype);
    let resolved = |haplotype: &str| haplotype.split('+').all(|allele| !no_call(strip(allele)));
    !no_call(d)
        && !d.contains(';')
        && d.split('/').count() == 2
        && d.split('/').all(resolved)
        && !pycompat::text::lower(d).contains("indeterminate")
}

/// A star allele by its grammar: `*`, a number, at most two capital
/// letters (`*4A`, `*10B`), at most one suballele number after a dot
/// (`*4.013`), and at most one copy count (`x2`, `xN`, `x≥3`, `x>=3`).
/// A copy count is a whole number of 1 or more, written without a zero in
/// front: an allele with no copy (`*4x0`) is not there, and `x00` and
/// `x02` are no counts a caller writes.
/// The rule names what a star allele is made of, so a text it does not
/// know (`*?`, `*Unknown`, `*.`, `*4|*5`, a bare `4`, a space) is none,
/// whatever it stands for.
pub fn star_allele(allele: &str) -> bool {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let count = |s: &str| digits(s) && !s.starts_with('0');
    let Some(name) = allele.strip_prefix('*') else {
        return false;
    };
    let (name, copies) = match name.split_once('x') {
        Some((name, copies)) => (name, Some(copies)),
        None => (name, None),
    };
    let counted = copies.is_none_or(|copies| {
        copies == "N"
            || count(copies)
            || copies
                .strip_prefix('≥')
                .or_else(|| copies.strip_prefix(">="))
                .is_some_and(count)
    });
    let (name, suballele) = match name.split_once('.') {
        Some((name, suballele)) => (name, Some(suballele)),
        None => (name, None),
    };
    let number = name.trim_end_matches(|c: char| c.is_ascii_uppercase());
    counted && suballele.is_none_or(digits) && digits(number) && name.len() - number.len() <= 2
}

/// A diplotype of star alleles: exactly two haplotypes around one `/`,
/// each one star allele ([`star_allele`]) or a tandem of them joined by
/// `+` (`*36+*10`). The spaces around the text, around a haplotype and
/// around an allele of a tandem are not read, as the comparison of two
/// callers does not read them ([`same_diplotype`]): Cyrius's `*2/ *1` is
/// `*2/*1`. A space or any other sign inside an allele (`* 4`) makes it
/// no allele.
pub fn star_diplotype(diplotype: &str) -> bool {
    let d = strip(diplotype);
    d.split('/').count() == 2
        && d.split('/')
            .all(|h| h.split('+').all(|allele| star_allele(strip(allele))))
}

/// A diplotype of star alleles without the spaces [`star_diplotype`] does
/// not read: the text step 36 writes for PharmCAT.
fn compact_diplotype(diplotype: &str) -> String {
    let haplotype = |h: &str| h.split('+').map(strip).collect::<Vec<_>>().join("+");
    diplotype
        .split('/')
        .map(haplotype)
        .collect::<Vec<_>>()
        .join("/")
}

/// An HLA allele as step 36 names one: `*`, then two to four fields of two
/// to four digits joined by `:`, and at most one expression suffix
/// (`*57:01`, `*02:53N`, `*02:01:01:01`). PharmCAT answers for an allele
/// of two fields, so a name of one field (`*02`) is none, and neither is a
/// text that is no number (`*?`, `*Unknown`).
pub fn hla_allele(allele: &str) -> bool {
    let Some(fields) = allele.strip_prefix('*') else {
        return false;
    };
    let fields = match suffix(fields) {
        Some(_) => &fields[..fields.len() - 1],
        None => fields,
    };
    let field = |f: &str| (2..=4).contains(&f.len()) && f.bytes().all(|c| c.is_ascii_digit());
    (2..=4).contains(&fields.split(':').count()) && fields.split(':').all(field)
}

/// A CYP2D6 result that a caller resolved: a diplotype of star alleles
/// ([`star_diplotype`]). Every reader that takes a CYP2D6 call from a
/// caller, from step 36's table or from PharmCAT's report asks this one
/// rule, so a text that one of them refuses is refused by all.
pub fn is_cyp2d6_call(diplotype: &str) -> bool {
    is_call(diplotype) && star_diplotype(diplotype)
}

/// A diplotype that is a call of `gene`: for CYP2D6 a diplotype of star
/// alleles ([`is_cyp2d6_call`]), for any other gene a call by
/// [`is_call`]. The gene is asked under its one name ([`gene_name`]).
/// Step 32 asks this before it writes `called`, and step 27 and the
/// summary ask it of the row they read, so a CYP2D6 text that step 36
/// refuses (`*4/*?`, `4/4`) is a call of the gene in none of them.
pub fn is_gene_call(gene: &str, diplotype: &str) -> bool {
    if gene_name(gene) == "CYP2D6" {
        is_cyp2d6_call(diplotype)
    } else {
        is_call(diplotype)
    }
}

/// Whether `reason`, the reason step 36 gives for withholding an HLA gene,
/// is one that leaves T1K's own pair as T1K typed it: T1K did not run or
/// typed no allele, its rows conflict, an allele has a quality of 0 or
/// below, a tie or an expression suffix touches a drug allele, T1K typed
/// one allele, or the second caller is missing, made no call or typed one
/// allele. A reader that judges a marker by T1K's pair already reads each
/// of these from T1K's table. Any other reason (an allele that is no
/// allele name, a reason this reader does not know, no reason at all) may
/// say that the pair is not to be trusted, so the pair alone then shows
/// no marker to be absent.
pub fn hla_reason_keeps_t1k_pair(reason: &str) -> bool {
    let reason = strip(reason);
    [
        "HLA typing (step 08) did not run",
        "T1K reported no allele",
        CONFLICTING_T1K_ROWS,
        ONE_HLA_ALLELE,
        NO_OPTITYPE,
        "OptiType, the second caller, made no call",
        "OptiType reported only one allele",
    ]
    .contains(&reason)
        // An earlier step 36 wrote the reason without its last words.
        || reason.starts_with("T1K gives an allele quality 0")
        || reason.starts_with("ambiguous: ")
}

/// A result that step 36 can have passed to PharmCAT for `gene`, a gene of
/// its table in any case: a call ([`is_call`]) whose alleles are names of
/// that gene by its grammar. A CYP2D6 result is a diplotype of star
/// alleles ([`is_cyp2d6_call`]), and a result of HLA-A or HLA-B is two HLA
/// allele names ([`hla_allele`]). Any other gene's result needs only to be
/// a call.
///
/// Step 36 writes `yes` only beside such a result, and it asks this rule
/// before it passes a result on. A row that says `yes` beside another text
/// (`indeterminate`, `.`, `N/A`, `*4/Indeterminate`, `*4/*?`, `4/4`,
/// `*?/*08:01`) passed no call on, so it must confirm none.
pub fn is_passed_call(gene: &str, result: &str) -> bool {
    let gene = gene_name(gene);
    // A row of the table may name an HLA gene without its prefix (`B`).
    let hla = HLA_GENES
        .iter()
        .any(|g| *g == gene || g.strip_prefix("HLA-") == Some(gene.as_str()));
    if hla {
        let d = strip(result);
        is_call(d) && d.split('/').count() == 2 && d.split('/').all(hla_allele)
    } else if gene == "CYP2D6" {
        is_cyp2d6_call(result)
    } else {
        is_call(result)
    }
}

/// Equal up to the order of the two alleles and the spelling of repeated
/// copies on one chromosome: pypgx writes a tandem `*36x2+*10`, Cyrius
/// `*36+*36+*10`, and PharmVar reads both as two `*36` then one `*10`.
/// An unknown, zero, or implausibly large count (`*1xN`, `*1x>=3`, `*1x0`)
/// stays as written.
pub fn same_diplotype(a: &str, b: &str) -> bool {
    const MAX_COPIES: usize = 64;
    fn copies(h: &str) -> Vec<String> {
        let mut out = Vec::new();
        for item in h.split('+').map(strip) {
            match item.rsplit_once('x') {
                Some((name, n))
                    if !name.is_empty()
                        && !n.is_empty()
                        && n.bytes().all(|c| c.is_ascii_digit()) =>
                {
                    match n.parse::<usize>() {
                        Ok(n @ 1..=MAX_COPIES) => {
                            out.extend(std::iter::repeat_n(name.to_owned(), n));
                        }
                        _ => out.push(item.to_owned()),
                    }
                }
                _ => out.push(item.to_owned()),
            }
        }
        out
    }
    fn key(d: &str) -> Vec<Vec<String>> {
        let mut k: Vec<Vec<String>> = d.split('/').map(|h| copies(strip(h))).collect();
        k.sort_unstable();
        k
    }
    key(a) == key(b)
}

/// The rows of a tab-separated table with a header, as `csv.DictReader`
/// reads them; `stop` ends the reading early with its value.
fn dict_rows<T>(
    path: &str,
    mut stop: impl FnMut(&pycompat::csv::DictRow) -> Option<T>,
) -> Result<Option<T>, Error> {
    let lines = TextLines::open(path, Utf8::Strict)?;
    for row in DictReader::new(lines, '\t', Quoting::Minimal) {
        let row = row.map_err(|e| csv_error(e, path))?;
        if let Some(v) = stop(&row) {
            return Ok(Some(v));
        }
    }
    Ok(None)
}

/// `(row.get(key) or "").strip()`.
fn cell(row: &pycompat::csv::DictRow, key: &str) -> String {
    strip(row.get(key).flatten().unwrap_or("")).to_owned()
}

/// The columns of step 32's summary, in step 32's spelling.
pub const PYPGX_COLUMNS: [&str; 12] = [
    "Gene",
    "Diplotype",
    "Phenotype",
    "CNV_call",
    "Source",
    "Status",
    "Defining_variants",
    "Min_GQ",
    "Weakest_variant",
    "Defining_filter",
    "Quality",
    "Core_dosage",
];

/// The header of a table a step wrote, as every reader of the table takes
/// it. A name is read without the spaces around it, and a name of `known`
/// in any case is that column: `"Status "` and `status` are `Status`. A
/// reader that asked the header for the exact name would find no such
/// column, and would then read the table as one from before the column.
#[derive(Debug, Clone, Default)]
pub struct Columns {
    cols: std::collections::HashMap<String, usize>,
}

impl Columns {
    /// The header `names`. `Err` holds the name of a column the header
    /// gives more than once: no reader can say which of the two cells is
    /// the column's, so no cell of such a table is read.
    pub fn new(names: &[String], known: &[&str]) -> Result<Self, String> {
        let mut cols = std::collections::HashMap::new();
        let mut seen = std::collections::HashSet::new();
        for (col, name) in names.iter().enumerate() {
            let name = strip(name);
            if name.is_empty() {
                continue;
            }
            let name = known
                .iter()
                .find(|k| k.eq_ignore_ascii_case(name))
                .map_or(name, |k| *k);
            // A name is one column in any case, also a name that is not in
            // `known`: `ActivityScore` and `activityscore` are one column
            // named twice.
            if !seen.insert(name.to_ascii_lowercase()) {
                return Err(name.to_owned());
            }
            cols.insert(name.to_owned(), col);
        }
        Ok(Columns { cols })
    }

    /// The header of `rows` (none without a row).
    pub fn of(rows: &[pycompat::csv::DictRow], known: &[&str]) -> Result<Self, String> {
        Self::new(rows.first().map_or(&[], |r| r.names()), known)
    }

    /// The places of the columns that `names` gives the name `key`, read
    /// as [`Columns::new`] reads a name. It also answers for a header that
    /// `new` refuses, so a reader can still say which genes a table it
    /// cannot read names.
    pub fn positions(names: &[String], key: &str) -> Vec<usize> {
        names
            .iter()
            .enumerate()
            .filter(|(_, name)| strip(name).eq_ignore_ascii_case(key))
            .map(|(col, _)| col)
            .collect()
    }

    /// Whether the header has the column.
    pub fn has(&self, key: &str) -> bool {
        self.cols.contains_key(key)
    }

    /// The place of the column in a row (`None` without the column).
    pub fn col(&self, key: &str) -> Option<usize> {
        self.cols.get(key).copied()
    }

    /// `row.get(key)` under this header: `None` without the column,
    /// `Some(None)` for a row too short to reach it.
    pub fn get<'a>(&self, row: &'a pycompat::csv::DictRow, key: &str) -> Option<Option<&'a str>> {
        let col = *self.cols.get(key)?;
        Some(row.cells().get(col).map(String::as_str))
    }

    /// `(row.get(key) or "").strip()` under this header.
    pub fn cell<'a>(&self, row: &'a pycompat::csv::DictRow, key: &str) -> &'a str {
        strip(self.get(row, key).flatten().unwrap_or(""))
    }
}

/// The columns of the summaries step 32 wrote before `Status` that are
/// not in [`PYPGX_COLUMNS`].
const PYPGX_EARLIER_COLUMNS: [&str; 2] = ["ActivityScore", "SV_detected"];

/// The evidence columns that step 32 has only ever written beside
/// `Status`. One of them in a header with no `Status` is a current table
/// that lost its status column, not an earlier one.
const PYPGX_STATUS_ONLY: [&str; 4] = ["Min_GQ", "Weakest_variant", "Defining_filter", "Quality"];

/// The header of step 32's summary ([`Columns`] over [`PYPGX_COLUMNS`]).
///
/// `Err` holds what is wrong with the header, as the words that follow
/// "the summary": no cell of such a table is read, by any reader.
///
/// A header that names a column twice is refused. So is a header with no
/// `Status` column that is not one of the earlier layouts. A summary from
/// before the column is read by its diplotypes alone, which is the looser
/// rule, so a table gets it only when its header shows that it is such a
/// summary: every column has a name that step 32 has written, none is an
/// evidence column that came with `Status` (`PYPGX_STATUS_ONLY`), and no
/// row holds a cell past the header. A current table whose `Status` name
/// is blank or misspelled (`Statu`) fails this, whatever its cells say.
pub fn pypgx_columns(rows: &[pycompat::csv::DictRow]) -> Result<Columns, String> {
    let names = rows.first().map_or(&[][..], |r| r.names());
    let columns = Columns::new(names, &PYPGX_COLUMNS)
        .map_err(|column| format!("names the column {column} more than once"))?;
    if columns.has("Status") || names.is_empty() {
        return Ok(columns);
    }
    const NO_STATUS: &str = "has no Status column";
    let filled = |col: usize| {
        rows.iter()
            .any(|r| r.cells().get(col).is_some_and(|c| !strip(c).is_empty()))
    };
    for (col, name) in names.iter().enumerate() {
        let name = strip(name);
        if name.is_empty() {
            // Empty names at the end of the header, over empty cells, are
            // no column. Any other one hides what its cells are.
            if filled(col) || names[col + 1..].iter().any(|n| !strip(n).is_empty()) {
                return Err(format!("{NO_STATUS} and a column with no name"));
            }
            continue;
        }
        let known = PYPGX_COLUMNS
            .iter()
            .chain(&PYPGX_EARLIER_COLUMNS)
            .find(|k| k.eq_ignore_ascii_case(name));
        match known {
            None => {
                return Err(format!(
                    "{NO_STATUS} and the column {name}, which step 32 never wrote"
                ));
            }
            Some(k) if PYPGX_STATUS_ONLY.contains(k) => {
                return Err(format!(
                    "{NO_STATUS} beside the column {k}, which step 32 writes only with it"
                ));
            }
            Some(_) => {}
        }
    }
    // Every cell past the header counts, however far past it: a limit
    // would let a status hide behind enough empty cells.
    let past_header = |r: &pycompat::csv::DictRow| {
        r.cells()
            .iter()
            .skip(names.len())
            .any(|c| !strip(c).is_empty())
    };
    if rows.iter().any(past_header) {
        return Err(format!(
            "{NO_STATUS} and a row with more cells than its header"
        ));
    }
    Ok(columns)
}

/// What the rows of step 32's summary say of one gene.
#[derive(Debug, Clone, Copy)]
pub enum GeneRows<'a> {
    /// No row names the gene.
    None,
    /// One row, or several that say the same.
    One(&'a pycompat::csv::DictRow),
    /// Rows that differ: no result, whatever their order.
    Differ,
}

/// The cells of a row as two rows are compared: without the spaces around
/// them, and without the empty cells at the end.
///
/// The cell under `gene_col` is compared as the gene's one name
/// ([`gene_name`]): the rows are rows of one gene because their names are
/// the same without regard to case, so `cyp2d6` and `CYP2D6` must not make
/// two rows with the same cells differ.
fn compared_cells(row: &pycompat::csv::DictRow, gene_col: Option<usize>) -> Vec<String> {
    let mut cells: Vec<String> = row
        .cells()
        .iter()
        .enumerate()
        .map(|(col, cell)| {
            if Some(col) == gene_col {
                gene_name(cell)
            } else {
                strip(cell).to_owned()
            }
        })
        .collect();
    while cells.last().is_some_and(|c| c.is_empty()) {
        cells.pop();
    }
    cells
}

/// A gene's name in its one form: without the spaces around it and in
/// upper case. Every reader groups, stores and looks up a gene of step
/// 32's tables under this form, so `cyp2d6 ` and `CYP2D6` are one gene.
pub fn gene_name(name: &str) -> String {
    strip(name).to_ascii_uppercase()
}

/// The one result of `gene` among the `rows` of step 32's summary. Step 32
/// writes one row for a gene, so rows of the gene that differ in any cell
/// come from a damaged or hand-edited table. No row of them can be chosen
/// over another, and no cell of one may stand beside a cell of another.
/// Every column counts, also one this reader does not use: steps 27 and 36
/// and the summary must give the same answer for one table. The gene's
/// name is compared without the spaces around it and without regard to
/// case, and the cells without the spaces around them.
pub fn pypgx_gene_rows<'a>(
    columns: &Columns,
    rows: impl IntoIterator<Item = &'a pycompat::csv::DictRow>,
    gene: &str,
) -> GeneRows<'a> {
    let gene = gene_name(gene);
    let gene_col = columns.col("Gene");
    let mut of_gene = rows
        .into_iter()
        .filter(|r| gene_name(columns.cell(r, "Gene")) == gene);
    let Some(first) = of_gene.next() else {
        return GeneRows::None;
    };
    let cells = compared_cells(first, gene_col);
    if of_gene.any(|r| compared_cells(r, gene_col) != cells) {
        GeneRows::Differ
    } else {
        GeneRows::One(first)
    }
}

/// The status of a row whose diplotype is a call that step 32 did not
/// make: `Some` with the row's status (`""` for none) when the diplotype
/// is a call by [`is_call`] and the status is not `called`.
///
/// Step 32 writes `called` beside every diplotype it called, and `failed`
/// or `no call` otherwise, so a diplotype beside another status, or beside
/// none, is not a call step 32 made. Only a summary from before the
/// `Status` column has no status to read: its header names no such column,
/// and its rows are judged by their diplotype alone.
pub fn pypgx_uncalled_status<'a>(
    columns: &Columns,
    row: &'a pycompat::csv::DictRow,
) -> Option<&'a str> {
    if !columns.has("Status") || !is_call(columns.cell(row, "Diplotype")) {
        return None;
    }
    Some(columns.cell(row, "Status")).filter(|status| *status != "called")
}

/// Whether a row with this status counts in the summary's count of called
/// genes: `called`, the status step 32 writes beside a diplotype it
/// called, and `ok` and `normal`, which earlier summaries and fixtures
/// hold in that place. Every other status, and none, does not count,
/// whatever the row's diplotype: the list names what counts, so a text it
/// does not know (`depth check failed`, `invalid`) never does.
///
/// This is the wider of two rules. A reader that takes a call from a row
/// ([`pypgx_uncalled_status`]) needs the status `called` itself.
pub fn pypgx_status_counts(status: &str) -> bool {
    matches!(strip(status), "called" | "ok" | "normal")
}

/// What step 36 says in place of pypgx's diplotype when the summary lists
/// CYP2D6 in rows that differ.
pub const PYPGX_ROWS_DIFFER: &str = "its summary lists CYP2D6 in rows that differ";

/// pypgx's CYP2D6 diplotype (`""` when its summary has no CYP2D6 row) and
/// what is weak in the evidence for it: step 32's `Defining_filter` when it
/// is not `PASS` and its `Quality` when it is not `ok`, `"; "`-joined
/// (`""` when neither is, or the summary is older than those columns).
/// A header that names a column twice, rows of the gene that differ, and a
/// diplotype in a row whose status is not `called`, give a text that is no
/// call, in place of the diplotype.
fn read_pypgx(path: &str) -> Result<(String, String), Error> {
    let mut rows = Vec::new();
    dict_rows::<()>(path, |row| {
        rows.push(row.clone());
        None
    })?;
    let columns = match pypgx_columns(&rows) {
        Ok(columns) => columns,
        Err(why) => return Ok((format!("its summary {why}"), String::new())),
    };
    let row = match pypgx_gene_rows(&columns, &rows, "CYP2D6") {
        GeneRows::None => return Ok(Default::default()),
        GeneRows::Differ => return Ok((PYPGX_ROWS_DIFFER.to_owned(), String::new())),
        GeneRows::One(row) => row,
    };
    let diplotype = columns.cell(row, "Diplotype").to_owned();
    if let Some(status) = pypgx_uncalled_status(&columns, row) {
        return Ok((
            if status.is_empty() {
                "its CYP2D6 row has a diplotype and no status".to_owned()
            } else {
                format!("its CYP2D6 row has the status {status}, not called")
            },
            String::new(),
        ));
    }
    let filter = columns.cell(row, "Defining_filter").to_owned();
    let quality = columns.cell(row, "Quality").to_owned();
    let fine: [(String, &[&str]); 2] = [
        (filter, &["", "PASS", "none", "N/A"]),
        (
            quality,
            &[
                "",
                "ok",
                "N/A",
                CYP2D6_GT_VERIFIED,
                CYP2D6_GT_DOSAGE_OK,
                CYP2D6_GT_PRESENT,
            ],
        ),
    ];
    let weak: Vec<String> = fine
        .into_iter()
        .filter(|(v, ok)| !ok.contains(&v.as_str()))
        .map(|(v, _)| v)
        .collect();
    Ok((diplotype, weak.join("; ")))
}

/// `(genotype, filter)` of the first sample row of Cyrius's TSV.
fn read_cyrius(path: &str) -> Result<(String, String), Error> {
    let got = dict_rows(path, |row| {
        Some((cell(row, "Genotype"), cell(row, "Filter")))
    })?;
    Ok(got.unwrap_or_default())
}

/// The status of a depth check whose table gives more than one status,
/// and not the same one each time. It is never `ok`.
pub const DEPTH_STATUS_DIFFERS: &str = "unreliable (the depth check gives more than one status)";

/// The one status among the `statuses` that a depth check's table gives
/// under one key: the `status` rows of the CYP2D6 check, or the rows of
/// one gene of the other check. `None` without a row.
///
/// The check writes one status. Rows that give another one come from a
/// damaged table, and none of them can be chosen over another, so they
/// give [`DEPTH_STATUS_DIFFERS`], whatever their order. Step 36 and the
/// summary both read the check through this rule: with the last row
/// deciding, `unreliable` before `ok` passed the check and the reverse
/// failed it.
pub fn depth_check_status<'a>(statuses: impl IntoIterator<Item = &'a str>) -> Option<&'a str> {
    let mut statuses = statuses.into_iter();
    let first = statuses.next()?;
    Some(if statuses.all(|status| status == first) {
        first
    } else {
        DEPTH_STATUS_DIFFERS
    })
}

/// The status of a depth check with a status row that gives no status:
/// the line ends at the key, or its value is empty. It is never `ok`.
pub const DEPTH_STATUS_DAMAGED: &str = "unreliable (a status row of the depth check has no value)";

/// The status of a gene whose depth check cannot be read as written: the
/// table's header is not the one the check writes, or a row of the gene
/// is cut short, holds more cells than the header, or holds a cell with
/// damaged quotes. It is never `ok`.
pub const DEPTH_TABLE_DAMAGED: &str =
    "unreliable (the depth check's table is cut short or damaged)";

/// A cell of a depth check's table without the quotes around it, as a
/// reader of tab-separated text takes `"status"`. The spaces around the
/// cell are not part of it: they are cut before the quotes are read, so
/// ` "status"` is a quoted cell too. `None` for a cell with damaged
/// quotes: any cell that holds a quote and is not one whole text between
/// two quotes with none inside (`status"`, `"GSTM1`, `GS"TM1`, `""ok""`).
/// The checks write no quote, so such a cell is not one of theirs, and it
/// is refused, not guessed at. A cell with no quote is as written.
///
/// Every reader takes the quotes off before it compares a key, a gene or
/// a status: read with them, `"status"` was no status row and `"GSTM1"`
/// was no row of GSTM1, so an `unreliable` in quotes hid beside an `ok`.
/// A quote at one end only did the same (`status"` was a key of its own),
/// so one damaged cell makes the whole table damaged for every reader.
fn unquoted(cell: &str) -> Option<&str> {
    let text = strip(cell);
    if !text.contains('"') {
        return Some(cell);
    }
    text.strip_prefix('"')?
        .strip_suffix('"')
        .filter(|inner| !inner.contains('"'))
}

/// The CYP2D6 depth check's `key<TAB>value` table, as every reader of the
/// file takes it.
pub struct DepthCheck<'a> {
    /// The one status of the table (`None` without a status row):
    /// [`DEPTH_STATUS_DAMAGED`] when a status row has no value, else the
    /// one of [`depth_check_status`].
    pub status: Option<&'a str>,
    /// Every other row with a value: its key without the spaces around it,
    /// and the value as written.
    pub fields: Vec<(&'a str, &'a str)>,
}

/// Reads the `lines` of the CYP2D6 depth check. Step 36 and the summary
/// both read the file through this function, so the two cannot differ on
/// a line.
///
/// A key is read without the quotes and the spaces around it and without
/// regard to case, so `status ` and `"status"` are the status row: read by
/// its exact text, such a key hid an `unreliable` from both readers. A
/// status is read without quotes around it too. A status row with no
/// value (the line ends at the key, or the value is empty), and a key or a
/// status with damaged quotes (`unquoted`), is a damaged row, and so is
/// any other row with a value in damaged quotes. The table then has no
/// status to trust, whatever its other rows say.
pub fn depth_check_table<'a>(lines: impl IntoIterator<Item = &'a str>) -> DepthCheck<'a> {
    let (mut statuses, mut damaged, mut fields) = (Vec::new(), false, Vec::new());
    for line in lines {
        let (key, value) = match line.split_once('\t') {
            Some((key, value)) => (key, Some(value)),
            None => (line, None),
        };
        let Some(key) = unquoted(key).map(strip) else {
            damaged = true;
            continue;
        };
        if key.eq_ignore_ascii_case("status") {
            match value.map(unquoted) {
                Some(Some(value)) if !strip(value).is_empty() => statuses.push(value),
                _ => damaged = true,
            }
        } else if let Some(value) = value {
            // A value with damaged quotes is a damaged row too, also in a
            // row that is no status row.
            damaged |= unquoted(value).is_none();
            fields.push((key, value));
        }
    }
    let status = if damaged {
        Some(DEPTH_STATUS_DAMAGED)
    } else {
        depth_check_status(statuses)
    };
    DepthCheck { status, fields }
}

/// The columns every reader of the gene depth check takes a cell from.
const GENE_DEPTH_COLUMNS: [&str; 3] = ["gene", "status", "message"];

/// The verdicts of the gene depth check (`og pgx pypgx-depth`'s table: a
/// header line, then a row of `gene`, `status`, `message` and the depths),
/// one for each gene in the order of its first row: the gene under its one
/// name ([`gene_name`]), its status and its message.
///
/// The check writes one row for a gene. Rows of a gene whose statuses
/// differ give [`DEPTH_STATUS_DIFFERS`], whatever their order, and a row
/// with no status gives [`DEPTH_STATUS_DAMAGED`]; the message then says
/// which. Step 32, which makes a copy-number call `no call (depth check)`
/// from this table, and the summary both read it through this function:
/// with the last row deciding, `unreliable` before `ok` kept the call and
/// the reverse dropped it.
///
/// The first line must be the header: it names `gene`, `status` and
/// `message`, and names no column twice, each name read without the
/// quotes and the spaces around it and without regard to case. A cell is
/// taken by the name of its column, not by its place. Without such a
/// header no cell can be read, and every gene the table names gives
/// [`DEPTH_TABLE_DAMAGED`]: with the first line skipped unread, a table
/// that had lost its header lost its first row with it, and that row's
/// `unreliable` beside a later `ok` left the gene `ok`. A row must hold a
/// cell for each column of the header and no more, and no cell of it may
/// have damaged quotes (`unquoted`): a row that is cut short after the
/// status (`GSTM1<TAB>ok`) is no row the check writes, and it gives the
/// gene [`DEPTH_TABLE_DAMAGED`] too.
///
/// A cell with damaged quotes, in any row and any column, and a row that
/// has a cell and names no gene, damage the whole table: every gene it
/// names gives [`DEPTH_TABLE_DAMAGED`]. Such a row may be a row of any
/// gene (` "GSTM1` beside `GSTM1`), so skipping it, or reading it as a
/// gene of its own, let its `unreliable` hide beside another row's `ok`.
pub fn gene_depth_verdicts<'a>(
    lines: impl IntoIterator<Item = &'a str>,
) -> Vec<(String, String, String)> {
    let lines: Vec<&str> = lines.into_iter().collect();
    let header: Vec<Option<&str>> = lines.first().map_or_else(Vec::new, |line| {
        line.split('\t').map(|c| unquoted(c).map(strip)).collect()
    });
    let named = |name: &str| -> Vec<usize> {
        (0..header.len())
            .filter(|i| header[*i].is_some_and(|c| c.eq_ignore_ascii_case(name)))
            .collect()
    };
    let once = header.iter().enumerate().all(|(i, name)| {
        name.is_some_and(|name| !name.is_empty() && named(name).first() == Some(&i))
    });
    let (gene_cols, status_cols, message_cols) = (
        named(GENE_DEPTH_COLUMNS[0]),
        named(GENE_DEPTH_COLUMNS[1]),
        named(GENE_DEPTH_COLUMNS[2]),
    );
    // A gene's name from a cell, also from one with damaged quotes: the
    // row is refused, and it is a row of the gene its cell names without
    // any quote in it.
    let gene_of = |cell: &str| gene_name(&cell.replace('"', ""));
    // One cell with damaged quotes, in any row and any column, or a row
    // that names no gene and is not blank, is a table the check did not
    // write: no row of it is read alone, because the damaged row may be a
    // row of any gene.
    let blank = |cell: &&str| strip(cell).is_empty();
    let whole = lines.iter().enumerate().all(|(row, line)| {
        let cells: Vec<&str> = line.split('\t').collect();
        let nameless = row > 0
            && !gene_cols.is_empty()
            && !cells.iter().all(blank)
            && gene_cols
                .iter()
                .all(|col| cells.get(*col).is_none_or(|cell| gene_of(cell).is_empty()));
        !nameless && cells.iter().all(|cell| unquoted(cell).is_some())
    });
    let (&[gene_col], &[status_col], &[message_col], true, true) = (
        gene_cols.as_slice(),
        status_cols.as_slice(),
        message_cols.as_slice(),
        once,
        whole,
    ) else {
        // No header to read the cells by. The genes are the cells under
        // each column named `gene`; with none, the first line is taken
        // for a row, and the genes are the first cells.
        let (cols, rows) = if gene_cols.is_empty() {
            (vec![0], &lines[..])
        } else {
            (gene_cols.clone(), lines.get(1..).unwrap_or_default())
        };
        let mut genes: Vec<String> = Vec::new();
        for line in rows {
            let cells: Vec<&str> = line.split('\t').collect();
            for gene in cols.iter().filter_map(|col| cells.get(*col)) {
                let gene = gene_of(gene);
                if !gene.is_empty() && !genes.contains(&gene) {
                    genes.push(gene);
                }
            }
        }
        return genes
            .into_iter()
            .map(|gene| {
                let why = if whole {
                    "the header of the depth check is not the one the check writes"
                } else {
                    "a row of the depth check names no gene, or a cell has damaged quotes"
                };
                (gene, DEPTH_TABLE_DAMAGED.to_owned(), why.to_owned())
            })
            .collect();
    };
    // Per gene: the status of each row (`None` for one with no status),
    // whether a row is damaged, and the first row's message.
    let mut said: Vec<(String, Vec<Option<&str>>, bool, &str)> = Vec::new();
    for line in lines.iter().skip(1) {
        let cells: Vec<&str> = line.split('\t').collect();
        let gene = gene_of(cells.get(gene_col).copied().unwrap_or(""));
        if gene.is_empty() {
            continue;
        }
        let text = |col: usize| cells.get(col).copied().and_then(unquoted);
        let status = text(status_col).filter(|status| !strip(status).is_empty());
        let damaged = cells.len() != header.len() || cells.iter().any(|c| unquoted(c).is_none());
        let message = text(message_col).unwrap_or("");
        match said.iter_mut().find(|(named, ..)| *named == gene) {
            Some((_, statuses, any, _)) => {
                statuses.push(status);
                *any |= damaged;
            }
            None => said.push((gene, vec![status], damaged, message)),
        }
    }
    said.into_iter()
        .map(|(gene, statuses, damaged, message)| {
            if statuses.iter().any(Option::is_none) {
                let why = format!("a row of the depth check gives {gene} no status");
                return (gene, DEPTH_STATUS_DAMAGED.to_owned(), why);
            }
            if damaged {
                let why = format!("a row of the depth check for {gene} is cut short or damaged");
                return (gene, DEPTH_TABLE_DAMAGED.to_owned(), why);
            }
            let status = depth_check_status(statuses.into_iter().flatten()).unwrap_or_default();
            if status == DEPTH_STATUS_DIFFERS {
                let why = format!("the depth check gives {gene} more than one status");
                return (gene, status.to_owned(), why);
            }
            (gene, status.to_owned(), message.to_owned())
        })
        .collect()
}

/// `(status, message)` of the CYP2D6 depth check's `key<TAB>value` table,
/// read by [`depth_check_table`].
fn read_depth_check(path: &str) -> Result<(String, String), Error> {
    let mut lines = Vec::new();
    for line in TextLines::open(path, Utf8::Strict)? {
        let line = line.map_err(|e| Error::io(&e, path))?;
        lines.push(chomp(&line).to_owned());
    }
    let check = depth_check_table(lines.iter().map(String::as_str));
    let status = check.status.unwrap_or_default();
    // The message belongs to one of the rows: it is no reason for a table
    // whose status rows differ or are damaged.
    let message = if status == DEPTH_STATUS_DIFFERS {
        "the CYP2D6 depth check gives more than one status".to_owned()
    } else if status == DEPTH_STATUS_DAMAGED {
        "a status row of the CYP2D6 depth check has no value".to_owned()
    } else {
        check
            .fields
            .iter()
            .rev()
            .find(|(key, _)| *key == "message")
            .map_or_else(String::new, |(_, value)| (*value).to_owned())
    };
    Ok((status.to_owned(), message))
}

/// The decision for CYP2D6 from the files given (`None`: the step did not
/// run, or the option was empty).
pub(crate) fn cyp2d6_row(
    pypgx: Option<&str>,
    cyrius: Option<&str>,
    depth: Option<&str>,
) -> Result<Row, Error> {
    let pg = pypgx.map(read_pypgx).transpose()?;
    let cy = cyrius.map(read_cyrius).transpose()?;
    let dc = depth.map(read_depth_check).transpose()?;

    // A caller's result is a call only as a diplotype of star alleles
    // (`is_cyp2d6_call`): two callers that agree on `4/4` or `*4/*?` agree
    // on no call, and nothing of it is passed on.
    let pg_ok = pg.as_ref().is_some_and(|(d, _)| is_cyp2d6_call(d));
    let cy_ok = cy
        .as_ref()
        .is_some_and(|(g, f)| is_cyp2d6_call(g) && f == "PASS");
    // A call on weak evidence is flagged, not withheld: Cyrius is a second,
    // distinct caller, so its agreement is the second line of evidence. It
    // is not an independent check: both read depth from the same alignment.
    let pg_txt = match &pg {
        None => "not run".to_owned(),
        Some((p, weak)) if pg_ok && !weak.is_empty() => {
            format!("{p}, weak evidence ({weak})")
        }
        Some((p, _)) if pg_ok => p.clone(),
        Some((p, _)) if p.is_empty() => "no call (no CYP2D6 row)".to_owned(),
        Some((p, _)) => format!("no call ({p})"),
    };
    let cy_txt = match &cy {
        None => "not run".to_owned(),
        Some((g, _)) if cy_ok => g.clone(),
        Some((g, f)) => {
            let said: Vec<&str> = [g.as_str(), f.as_str()]
                .into_iter()
                .filter(|x| !x.is_empty())
                .collect();
            if said.is_empty() {
                "no call (no row)".to_owned()
            } else {
                format!("no call ({})", said.join(", "))
            }
        }
    };
    let dc_txt = match &dc {
        None => "not run",
        Some((s, _)) if s.is_empty() => "unreadable",
        Some((s, _)) => s.as_str(),
    };
    let evidence = format!("pypgx: {pg_txt}; Cyrius: {cy_txt}; depth check: {dc_txt}");
    let withheld = |reason: &str| Ok(Row::withheld("CYP2D6", "indeterminate", reason, &evidence));

    if let Some((status, message)) = &dc
        && status != "ok"
    {
        return withheld(if message.is_empty() {
            "the CYP2D6 depth check failed"
        } else {
            message
        });
    }
    if cy.as_ref().is_some_and(|(_, f)| f == "not_installed") {
        return withheld(CYRIUS_NOT_INSTALLED);
    }
    if !pg_ok && !cy_ok {
        return withheld("no caller made a call");
    }
    if !(pg_ok && cy_ok) {
        return withheld(ONE_CALLER);
    }
    let (pg, cy) = (pg.unwrap_or_default().0, cy.unwrap_or_default());
    if !same_diplotype(&pg, &cy.0) {
        return withheld("pypgx and Cyrius disagree");
    }
    if dc.is_none() {
        return withheld("the CYP2D6 depth check did not run");
    }
    Ok(Row {
        gene: "CYP2D6",
        decision: Decision::Passed(compact_diplotype(&pg)),
        reason: "pypgx and Cyrius agree; the depth check passed".to_owned(),
        evidence,
    })
}

// --- the outside-call file and the consensus table ---------------------------

/// What `og pgx outside-calls` reads.
#[derive(Debug, Default)]
pub struct Inputs {
    pub hla: Option<String>,
    pub optitype: Option<String>,
    pub require_optitype: bool,
    pub pypgx: Option<String>,
    pub cyrius: Option<String>,
    pub depth_check: Option<String>,
}

/// The consensus rows of the three genes, in table order.
pub fn decide(inputs: &Inputs) -> Result<Vec<Row>, Error> {
    fn given(o: &Option<String>) -> Option<&str> {
        o.as_deref().filter(|p| !p.is_empty())
    }
    let t1k = given(&inputs.hla)
        .map(|p| read_t1k(p, &HLA_GENES))
        .transpose()?;
    let optitype = given(&inputs.optitype).map(read_optitype).transpose()?;
    let mut rows: Vec<Row> = HLA_GENES
        .iter()
        .map(|g| hla_row(g, t1k.as_ref(), optitype.as_ref(), inputs.require_optitype))
        .collect();
    rows.push(cyp2d6_row(
        given(&inputs.pypgx),
        given(&inputs.cyrius),
        given(&inputs.depth_check),
    )?);
    Ok(rows)
}

/// A csv table: the header and the rows, `\t`-separated, `\n`-ended.
fn csv_table<'a>(header: &[&str], rows: impl IntoIterator<Item = [&'a str; 5]>) -> Vec<u8> {
    let mut w = pycompat::csv::Writer::new(Vec::new(), '\t');
    // Writing to a Vec cannot fail.
    let _ = w.write_row(header);
    for r in rows {
        let _ = w.write_row(r);
    }
    w.into_inner()
}

/// Writes both files whole, or neither: each goes to a temporary file
/// first, and when the second rename fails the first file is removed.
pub(crate) fn write_both(first: (&str, &[u8]), second: (&str, &[u8])) -> Result<(), Error> {
    let stage = |(path, body): (&str, &[u8])| {
        let fail = |e: io::Error| Error::io(&e, path);
        let mut f = og_io::AtomicFile::create(path).map_err(fail)?;
        f.write_all(body).map_err(fail)?;
        Ok::<_, Error>(f)
    };
    let a = stage(first)?;
    let b = stage(second)?;
    a.commit().map_err(|e| Error::io(&e, first.0))?;
    b.commit().map_err(|e| {
        let _ = std::fs::remove_file(first.0);
        Error::io(&e, second.0)
    })
}

/// `og pgx outside-calls`: writes both files and returns the log.
pub(crate) fn outside_calls(
    inputs: &Inputs,
    calls_path: &str,
    consensus_path: &str,
) -> Result<String, Error> {
    let rows = decide(inputs)?;
    let mut calls = String::new();
    for r in &rows {
        if let Decision::Passed(dip) = &r.decision {
            if dip.is_empty() || dip.contains(['\t', '\n']) {
                return Err(Error(format!(
                    "refusing to write a malformed call ({}, {})",
                    crate::consumer::py_repr(r.gene),
                    crate::consumer::py_repr(dip)
                )));
            }
            let _ = writeln!(calls, "{}\t{dip}", r.gene);
        }
    }
    let table = csv_table(&CONSENSUS_HEADER, rows.iter().map(Row::cells));
    write_both((calls_path, calls.as_bytes()), (consensus_path, &table))?;
    let mut log = String::new();
    for r in &rows {
        let [gene, result, passed, reason, _] = r.cells();
        let said = if passed == "yes" {
            "passed to PharmCAT"
        } else {
            "not passed"
        };
        let _ = writeln!(log, "{gene}: {result} ({said}; {reason})");
    }
    Ok(log)
}

/// `og pgx hla-concordance`: writes the table and returns the log.
pub fn hla_concordance(t1k: &str, optitype: &str, out: &str) -> Result<String, Error> {
    let rows = concordance_rows(&read_t1k(t1k, &OPTITYPE_GENES)?, &read_optitype(optitype)?);
    let table = csv_table(
        &CONCORDANCE_HEADER,
        rows.iter().map(|r| r.each_ref().map(String::as_str)),
    );
    og_io::write_atomic(out, &table).map_err(|e| Error::io(&e, out))?;
    let mut log = String::new();
    for [gene, t, o, agree, note] in &rows {
        let note = if note == "-" {
            String::new()
        } else {
            format!(" ({note})")
        };
        let _ = writeln!(log, "{gene}: T1K {t}, OptiType {o}: agree {agree}{note}");
    }
    Ok(log)
}

// --- the command line -------------------------------------------------------

const OUTSIDE_USAGE: &str =
    "usage: og pgx outside-calls --calls CALLS --consensus CONSENSUS [--hla HLA]
                            [--optitype OPTITYPE] [--require-optitype] [--pypgx PYPGX]
                            [--cyrius CYRIUS] [--depth-check DEPTH_CHECK]
";
const CONCORDANCE_USAGE: &str =
    "usage: og pgx hla-concordance --t1k T1K --optitype OPTITYPE --out OUT\n";

/// A parsed command line: `--name VALUE` options (the last one wins) and
/// flags.
pub(crate) struct Opts {
    values: Vec<(&'static str, String)>,
    flags: Vec<&'static str>,
}

impl Opts {
    /// The last value of `--name`.
    pub(crate) fn get(&self, name: &str) -> Option<&str> {
        self.values
            .iter()
            .rev()
            .find(|(n, _)| *n == name)
            .map(|(_, v)| v.as_str())
    }

    /// Every value of `--name`, in order (argparse's `append`).
    pub(crate) fn all(&self, name: &str) -> Vec<String> {
        self.values
            .iter()
            .filter(|(n, _)| *n == name)
            .map(|(_, v)| v.clone())
            .collect()
    }

    pub(crate) fn flag(&self, name: &str) -> bool {
        self.flags.contains(&name)
    }
}

/// Parses `args` as argparse would for these options and flags; `Err` is
/// the exit code after the usage and the error are printed.
pub(crate) fn parse(
    args: &[String],
    usage: &str,
    prog: &str,
    options: &[&'static str],
    flags: &[&'static str],
    required: &[&str],
    err: &mut dyn Write,
) -> Result<Opts, u8> {
    let mut o = Opts {
        values: Vec::new(),
        flags: Vec::new(),
    };
    let refuse = |err: &mut dyn Write, msg: &str| {
        let _ = write!(err, "{usage}");
        let _ = writeln!(err, "{prog}: error: {msg}");
        2
    };
    let mut extra = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "-h" || a == "--help" {
            let _ = io::stdout().write_all(usage.as_bytes());
            return Err(0);
        }
        let (name, inline) = match a.split_once('=') {
            Some((n, v)) if n.starts_with("--") => (n, Some(v.to_owned())),
            _ => (a.as_str(), None),
        };
        if let Some(&f) = flags.iter().find(|&&f| f == name) {
            if inline.is_some() {
                return Err(refuse(
                    err,
                    &format!("argument {f}: ignored explicit argument"),
                ));
            }
            o.flags.push(f);
        } else if let Some(&n) = options.iter().find(|&&n| n == name) {
            let v = match inline {
                Some(v) => v,
                None => match args.get(i) {
                    Some(v) if v == "-" || !v.starts_with('-') => {
                        i += 1;
                        v.clone()
                    }
                    _ => return Err(refuse(err, &format!("argument {n}: expected one argument"))),
                },
            };
            o.values.push((n, v));
        } else {
            extra.push(a.clone());
        }
    }
    let missing: Vec<&str> = required
        .iter()
        .copied()
        .filter(|r| o.get(r).is_none())
        .collect();
    if !missing.is_empty() {
        let msg = format!(
            "the following arguments are required: {}",
            missing.join(", ")
        );
        return Err(refuse(err, &msg));
    }
    if !extra.is_empty() {
        return Err(refuse(
            err,
            &format!("unrecognized arguments: {}", extra.join(" ")),
        ));
    }
    Ok(o)
}

/// Prints the log or the error; the exit code.
pub(crate) fn finish(r: Result<String, Error>, out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    match r {
        Ok(log) => match out.write_all(log.as_bytes()).and_then(|()| out.flush()) {
            Ok(()) => 0,
            Err(e) => {
                let _ = writeln!(err, "ERROR: cannot write stdout: {e}");
                1
            }
        },
        Err(e) => {
            let _ = writeln!(err, "ERROR: {e}");
            1
        }
    }
}

/// `og pgx outside-calls ARGS`.
pub fn outside_calls_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let o = match parse(
        args,
        OUTSIDE_USAGE,
        "og pgx outside-calls",
        &[
            "--calls",
            "--consensus",
            "--hla",
            "--optitype",
            "--pypgx",
            "--cyrius",
            "--depth-check",
        ],
        &["--require-optitype"],
        &["--calls", "--consensus"],
        err,
    ) {
        Ok(o) => o,
        Err(code) => return code,
    };
    let s = |n: &str| o.get(n).map(str::to_owned);
    let inputs = Inputs {
        hla: s("--hla"),
        optitype: s("--optitype"),
        require_optitype: o.flag("--require-optitype"),
        pypgx: s("--pypgx"),
        cyrius: s("--cyrius"),
        depth_check: s("--depth-check"),
    };
    let r = outside_calls(
        &inputs,
        o.get("--calls").unwrap_or_default(),
        o.get("--consensus").unwrap_or_default(),
    );
    finish(r, out, err)
}

/// `og pgx hla-concordance ARGS`.
pub fn hla_concordance_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let req = ["--t1k", "--optitype", "--out"];
    let o = match parse(
        args,
        CONCORDANCE_USAGE,
        "og pgx hla-concordance",
        &req,
        &[],
        &req,
        err,
    ) {
        Ok(o) => o,
        Err(code) => return code,
    };
    let get = |n| o.get(n).unwrap_or_default();
    finish(
        hla_concordance(get("--t1k"), get("--optitype"), get("--out")),
        out,
        err,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(tag: &str) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("og-pgx-rules-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&p);
        std::fs::create_dir_all(&p).unwrap();
        p
    }

    fn put(dir: &std::path::Path, name: &str, text: &str) -> String {
        let p = dir.join(name);
        std::fs::write(&p, text).unwrap();
        p.display().to_string()
    }

    #[test]
    fn two_fields_cuts_and_prefixes() {
        assert_eq!(two_fields("HLA-B*57:01:01:02", "HLA-B"), "*57:01");
        assert_eq!(two_fields("57:01:01", "HLA-B"), "*57:01");
        assert_eq!(two_fields("*02", "HLA-A"), "*02");
    }

    #[test]
    fn calls_and_diplotypes() {
        assert!(is_call(" *1/*2 "));
        assert!(!is_call("Indeterminate"));
        assert!(!is_call(" indeterminate "));
        assert!(!is_call("*1/Indeterminate"));
        assert!(!is_call("Indeterminate/Indeterminate"));
        assert!(!is_call("*1/indeterminate"));
        assert!(!is_call("Indeterminate (CYP2D6 depth check)"));
        assert!(!is_call("*1/"));
        assert!(!is_call("*1/*2;*1/*3"));
        assert!(!is_call("*1"));
        assert!(same_diplotype("*2/*1", "*1/ *2"));
        assert!(!same_diplotype("*1/*4", "*1/*2"));
    }

    #[test]
    fn a_tandem_spelled_with_x_or_plus_is_one_diplotype() {
        // pypgx 0.26.0 and Cyrius 1.1.1 spell one *36-*36-*10 tandem.
        assert!(same_diplotype("*1/*36x2+*10", "*1/*36+*36+*10"));
        assert!(same_diplotype("*36+*36+*10/*1", "*1/*36x2+*10"));
        assert!(same_diplotype("*1x2/*4", "*4/*1+*1"));
        // A different count, another order or another chromosome differs.
        assert!(!same_diplotype("*1/*36x2+*10", "*1/*36+*10"));
        assert!(!same_diplotype("*1/*36x2+*10", "*1/*10+*36+*36"));
        assert!(!same_diplotype("*1/*36x2+*10", "*1+*36/*36+*10"));
        // An unknown count is not an exact one.
        assert!(!same_diplotype("*1xN/*4", "*1+*1/*4"));
        assert!(!same_diplotype("*1x>=3/*4", "*1+*1+*1/*4"));
        // Zero, overflowing, and huge counts stay as written rather than
        // dropping the allele or allocating unboundedly.
        assert!(!same_diplotype("*1/*36x0+*10", "*1/*10"));
        assert!(same_diplotype("*1/*36x0+*10", "*1/*36x0+*10"));
        assert!(!same_diplotype(
            "*1/*36x999999999999999999999999999999+*10",
            "*1/*10"
        ));
        assert!(same_diplotype(
            "*1/*36x999999999999999999999999999999+*10",
            "*1/*36x999999999999999999999999999999+*10"
        ));
        assert!(!same_diplotype("*1x999999999/*4", "*1/*4"));
        assert!(same_diplotype("*1x999999999/*4", "*4/*1x999999999"));
    }

    const T1K: &str = "HLA-A\t2\tHLA-A*02:01:01\t10\t60\tHLA-A*24:02:01\t9\t60\n\
                       HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*44:02:01\t9\t48\n";

    fn optitype(a: &str, b: &str) -> String {
        format!(
            "\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n0\t{a}\t{b}\tB*07:02\tB*44:02\tC*05:01\tC*07:02\t100\t90.0\n"
        )
    }

    #[test]
    fn optitype_agreeing_passes_and_disagreeing_withholds() {
        let d = tmp("ot");
        let t1k = read_t1k(&put(&d, "t.tsv", T1K), &HLA_GENES).unwrap();
        let same = read_optitype(&put(&d, "o1.tsv", &optitype("A*24:02", "A*02:01"))).unwrap();
        let row = hla_row("HLA-A", Some(&t1k), Some(&same), true);
        assert_eq!(row.decision, Decision::Passed("*02:01/*24:02".to_owned()));
        // The red-first check of the plan: an OptiType disagreement must
        // never be passed through.
        let other = read_optitype(&put(&d, "o2.tsv", &optitype("A*01:01", "A*02:01"))).unwrap();
        let row = hla_row("HLA-A", Some(&t1k), Some(&other), true);
        assert_eq!(row.decision, Decision::Withheld("indeterminate"));
        assert_eq!(row.reason, "T1K and OptiType disagree at two fields");
        let row = hla_row("HLA-A", Some(&t1k), None, true);
        assert_eq!(row.reason, NO_OPTITYPE);
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn equivalent_t1k_spellings_give_the_same_passing_call_in_either_order() {
        let d = tmp("duplicate-spellings");
        let full = "HLA-A\t2\tHLA-A*02:01:01\t10\t60\tHLA-A*24:02:01\t9\t60\n";
        let short = full.replace("\tHLA-A*", "\tA*");
        let ot = read_optitype(&put(&d, "o.tsv", &optitype("A*24:02", "A*02:01"))).unwrap();
        let expected = read_t1k(&put(&d, "single.tsv", full), &HLA_GENES).unwrap();
        for rows in [format!("{short}{full}"), format!("{full}{short}")] {
            let t1k = read_t1k(&put(&d, "duplicate.tsv", &rows), &HLA_GENES).unwrap();
            let row = hla_row("HLA-A", Some(&t1k), Some(&ot), true);
            assert_eq!(row.decision, Decision::Passed("*02:01/*24:02".to_owned()));
            assert_eq!(t1k, expected);
        }
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn a_quality_that_is_not_a_finite_number_withholds() {
        let d = tmp("nan");
        let ot = read_optitype(&put(&d, "o.tsv", &optitype("A*24:02", "A*02:01"))).unwrap();
        for q in ["nan", "inf"] {
            let text = format!("HLA-A\t2\tHLA-A*02:01:01\t10\t{q}\tHLA-A*24:02:01\t9\t60\n");
            let t1k = read_t1k(&put(&d, "t.tsv", &text), &HLA_GENES).unwrap();
            let row = hla_row("HLA-A", Some(&t1k), Some(&ot), true);
            assert_eq!(row.decision, Decision::Withheld("indeterminate"), "{q}");
            let rows = concordance_rows(&t1k, &ot);
            let a = rows.iter().find(|r| r[0] == "HLA-A").unwrap();
            assert_eq!(a[3], "not compared", "{q}");
        }
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn a_failed_depth_check_withholds_cyp2d6() {
        let d = tmp("dc");
        let pg = put(&d, "p.tsv", "Gene\tDiplotype\nCYP2D6\t*1/*2\n");
        // Cyrius's header and its call on separate lines, so no line pairs a
        // star-allele call with a sample label (scripts/ci/check-personal-data.sh).
        let head = "Sample\tGenotype\tFilter\n";
        let cy = put(&d, "c.tsv", &format!("{head}S\t*2/*1\tPASS\n"));
        let ok = put(&d, "ok.tsv", "status\tok\nmessage\t\n");
        let bad = put(&d, "bad.tsv", "status\tfail\nmessage\tmulti-mapped\n");
        let row = cyp2d6_row(Some(&pg), Some(&cy), Some(&ok)).unwrap();
        assert_eq!(row.decision, Decision::Passed("*1/*2".to_owned()));
        let row = cyp2d6_row(Some(&pg), Some(&cy), Some(&bad)).unwrap();
        assert_eq!(row.decision, Decision::Withheld("indeterminate"));
        assert_eq!(row.reason, "multi-mapped");
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn shallow_flanks_do_not_count_an_agreement() {
        // What `og pgx cyp2d6-check` writes for flanks under 10x (og-bam's
        // tests/i411_cyp2d6_gate.rs pins that side).
        let d = tmp("shallow");
        let pg = put(&d, "p.tsv", "Gene\tDiplotype\nCYP2D6\t*1/*2\n");
        let head = "Sample\tGenotype\tFilter\n";
        let cy = put(&d, "c.tsv", &format!("{head}S\t*2/*1\tPASS\n"));
        let shallow = put(
            &d,
            "shallow.tsv",
            "metric\tvalue\nstatus\tunreliable\nmessage\tCYP2D6 copy number unreliable, \
             agreement not counted (depth): the flanks of CYP2D6 (chr22:42.05-42.25 Mb) \
             have under 10x at MAPQ >= 1, too few reads for a copy-number call\n\
             flank_depth_mapq1\t6.00\n",
        );
        let row = cyp2d6_row(Some(&pg), Some(&cy), Some(&shallow)).unwrap();
        assert_eq!(row.decision, Decision::Withheld("indeterminate"));
        assert!(
            row.reason.contains("agreement not counted (depth)"),
            "{}",
            row.reason
        );
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn weak_pypgx_evidence_is_flagged_not_withheld() {
        let d = tmp("weak");
        let header = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\t\
                      Min_GQ\tWeakest_variant\tDefining_filter\tQuality\n";
        let weak = put(
            &d,
            "weak.tsv",
            &format!(
                "{header}CYP2D6\t*1/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\t\
                 1/2 in the VCF\t8\tchr22:42128945 C>T GQ 8 AD 3,2\t\
                 not PASS: chr22:42128945 C>T RefCall\tlow-confidence: check the reads\n"
            ),
        );
        let no_gq = put(
            &d,
            "nogq.tsv",
            &format!(
                "{header}CYP2D6\t*1/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\t\
                 2/2 in the VCF\tN/A\tN/A\tPASS\tGQ not in the VCF: check the reads\n"
            ),
        );
        let clean = put(
            &d,
            "clean.tsv",
            &format!(
                "{header}CYP2D6\t*1/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\t\
                 2/2 in the VCF\t40\tchr22:42128945 C>T GQ 40 AD 15,14\tPASS\tok\n"
            ),
        );
        let head = "Sample\tGenotype\tFilter\n";
        let cy = put(&d, "c.tsv", &format!("{head}S\t*4/*1\tPASS\n"));
        let ok = put(&d, "ok.tsv", "status\tok\nmessage\t\n");

        let row = cyp2d6_row(Some(&weak), Some(&cy), Some(&ok)).unwrap();
        assert_eq!(row.decision, Decision::Passed("*1/*4".to_owned()));
        assert_eq!(row.reason, "pypgx and Cyrius agree; the depth check passed");
        assert_eq!(
            row.evidence,
            "pypgx: *1/*4, weak evidence (not PASS: chr22:42128945 C>T RefCall; \
             low-confidence: check the reads); Cyrius: *4/*1; depth check: ok"
        );

        let row = cyp2d6_row(Some(&no_gq), Some(&cy), Some(&ok)).unwrap();
        assert_eq!(row.decision, Decision::Passed("*1/*4".to_owned()));
        assert_eq!(
            row.evidence,
            "pypgx: *1/*4, weak evidence (GQ not in the VCF: check the reads); \
             Cyrius: *4/*1; depth check: ok"
        );

        // One caller only: still withheld, still flagged.
        let row = cyp2d6_row(Some(&weak), None, Some(&ok)).unwrap();
        assert_eq!(row.decision, Decision::Withheld("indeterminate"));
        assert!(row.evidence.contains("weak evidence"), "{}", row.evidence);

        let row = cyp2d6_row(Some(&clean), Some(&cy), Some(&ok)).unwrap();
        assert_eq!(row.evidence, "pypgx: *1/*4; Cyrius: *4/*1; depth check: ok");
        let _ = std::fs::remove_dir_all(d);
    }

    /// Step 32 writes one CYP2D6 row. Rows of the gene that differ are no
    /// call of pypgx, whatever their order: the first row must not be the
    /// one compared with Cyrius.
    #[test]
    fn cyp2d6_rows_of_pypgx_that_differ_are_no_call_in_either_order() {
        let d = tmp("pg-differ");
        let header = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n";
        let a = "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM\tcalled\n";
        let b = "CYP2D6\t*10/*10\tIntermediate Metabolizer\tNormal\tBAM\tcalled\n";
        // The same call beside another copy number.
        let c = "CYP2D6\t*4/*4\tPoor Metabolizer\tWholeDup1\tBAM\tcalled\n";
        // The same row with spaces around its cells.
        let spaced = "CYP2D6 \t *4/*4\tPoor Metabolizer \tNormal\tBAM\tcalled\n";
        let head = "Sample\tGenotype\tFilter\n";
        let cy = put(&d, "c.tsv", &format!("{head}S\t*4/*4\tPASS\n"));
        let ok = put(&d, "ok.tsv", "status\tok\nmessage\t\n");
        let decide = |rows: &str| {
            let pg = put(&d, "p.tsv", &format!("{header}{rows}"));
            cyp2d6_row(Some(&pg), Some(&cy), Some(&ok)).unwrap()
        };
        // The control: one row, and rows that say the same, pass.
        for rows in [a.to_owned(), format!("{a}{a}"), format!("{a}{spaced}")] {
            let row = decide(&rows);
            assert_eq!(row.decision, Decision::Passed("*4/*4".to_owned()), "{rows}");
        }
        for rows in [
            format!("{a}{b}"),
            format!("{b}{a}"),
            format!("{a}{c}"),
            format!("{c}{a}"),
            format!("{a}{a}{b}"),
            format!("{b}{a}{a}"),
        ] {
            let row = decide(&rows);
            assert_eq!(row.decision, Decision::Withheld("indeterminate"), "{rows}");
            assert_eq!(row.reason, ONE_CALLER, "{rows}");
            assert_eq!(
                row.evidence,
                format!("pypgx: no call ({PYPGX_ROWS_DIFFER}); Cyrius: *4/*4; depth check: ok"),
                "{rows}"
            );
        }
        let _ = std::fs::remove_dir_all(d);
    }

    /// A header names a column however it spells it, and never twice.
    #[test]
    fn a_header_names_each_column_once_in_any_spelling() {
        let names = |cells: &[&str]| cells.iter().map(|c| (*c).to_owned()).collect::<Vec<_>>();
        let columns = Columns::new(
            &names(&["Gene", " status ", "DIPLOTYPE", "Other ", ""]),
            &PYPGX_COLUMNS,
        )
        .unwrap();
        for key in ["Gene", "Status", "Diplotype", "Other"] {
            assert!(columns.has(key), "{key}");
        }
        // A name that is not one of the table's keeps its own case.
        assert!(!columns.has("OTHER"));
        // A table of an earlier step 32 has no status column.
        let earlier = Columns::new(&names(&["Gene", "Diplotype"]), &PYPGX_COLUMNS).unwrap();
        assert!(!earlier.has("Status"));
        for twice in [
            ["Status", "Status"],
            ["Status", "status "],
            [" STATUS", "Status"],
        ] {
            assert_eq!(
                Columns::new(&names(&twice), &PYPGX_COLUMNS).unwrap_err(),
                "Status",
                "{twice:?}"
            );
        }
        // An empty name is no column, so two of them are no fault.
        assert!(Columns::new(&names(&["Gene", "", ""]), &PYPGX_COLUMNS).is_ok());
    }

    /// The summary's count of called genes takes a row only with a status
    /// on its list. A status it does not know never counts.
    #[test]
    fn only_a_listed_status_counts_as_called() {
        for status in ["called", " called ", "ok", "normal"] {
            assert!(pypgx_status_counts(status), "{status:?}");
        }
        for status in [
            "",
            " ",
            "failed",
            "Called",
            "no call",
            "no call (depth check)",
            "not callable on this reference",
            "depth check failed",
            "not called",
            "invalid",
        ] {
            assert!(!pypgx_status_counts(status), "{status:?}");
        }
    }

    /// A header with no status column is an earlier layout only when it
    /// shows that: every name is one step 32 has written, and none is an
    /// evidence column that came with `Status`. A current table whose
    /// status name is blank or misspelled is refused.
    #[test]
    fn a_header_without_status_must_be_an_earlier_layout() {
        let d = tmp("pg-header");
        let columns = |name: &str, table: &str| {
            let mut rows = Vec::new();
            dict_rows::<()>(&put(&d, name, table), |row| {
                rows.push(row.clone());
                None
            })
            .unwrap();
            pypgx_columns(&rows).map(|c| c.has("Status"))
        };
        for (name, head) in [
            (
                "first",
                "Gene\tDiplotype\tPhenotype\tActivityScore\tSV_detected\tSource",
            ),
            ("second", "Gene\tDiplotype\tPhenotype\tSV_detected\tSource"),
            ("third", "Gene\tDiplotype\tPhenotype\tCNV_call\tSource"),
            ("short", "Gene\tDiplotype"),
            (
                "marker",
                "gene\tDIPLOTYPE\tPhenotype\tDefining_variants\tCore_dosage",
            ),
            ("tail", "Gene\tDiplotype\tPhenotype\t"),
        ] {
            let cells = head.split('\t').count().min(3);
            let row = ["CYP2D6", "*1/*2", "Normal Metabolizer"][..cells].join("\t");
            assert_eq!(
                columns(name, &format!("{head}\n{row}\n")),
                Ok(false),
                "{name}"
            );
        }
        let cells = "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM\tfailed";
        for (name, head, why) in [
            (
                "blank",
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t",
                "has no Status column and a column with no name",
            ),
            (
                "misspelled",
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatu",
                "has no Status column and the column Statu, which step 32 never wrote",
            ),
            (
                "cut",
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource",
                "has no Status column and a row with more cells than its header",
            ),
            (
                "evidence",
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tquality",
                "has no Status column beside the column Quality, which step 32 writes only with it",
            ),
            (
                "blank-inside",
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\t\tCore_dosage",
                "has no Status column and a column with no name",
            ),
        ] {
            let table = format!("{head}\n{cells}\n");
            assert_eq!(columns(name, &table), Err(why.to_owned()), "{name}");
        }
        // The same tables with the status column are current ones.
        let table = format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\n{cells}\n");
        assert_eq!(columns("current", &table), Ok(true));
    }

    /// The CYP2D6 depth check is read by one function. Its status key
    /// counts without the spaces around it and in any case, and a status
    /// row with no value leaves the table with no status to trust.
    #[test]
    fn a_depth_table_reads_a_padded_key_and_refuses_a_status_row_with_no_value() {
        fn status(text: &str) -> Option<&str> {
            depth_check_table(text.lines()).status
        }
        assert_eq!(status("metric\tvalue\n"), None);
        assert_eq!(status("status\tok\n"), Some("ok"));
        assert_eq!(status("status \tok\n STATUS\tok\n"), Some("ok"));
        for text in [
            "status \tunreliable\nstatus\tok\n",
            "status\tok\n status\tunreliable\n",
            "Status\tunreliable\nstatus\tok\n",
        ] {
            assert_eq!(status(text), Some(DEPTH_STATUS_DIFFERS), "{text:?}");
        }
        for text in [
            "status\n",
            "status\nstatus\tok\n",
            "status\tok\nstatus\n",
            "status\t\nstatus\tok\n",
            "status\tok\nstatus\t  \n",
            "status \nstatus\tok\n",
        ] {
            assert_eq!(status(text), Some(DEPTH_STATUS_DAMAGED), "{text:?}");
        }
        let check = depth_check_table("status\tok\n message \tfit\nbare\n".lines());
        assert_eq!(check.fields, [("message", "fit")]);
        assert_ne!(DEPTH_STATUS_DAMAGED, "ok");
    }

    /// The gene depth check gives one verdict for a gene, under the gene's
    /// one name. Rows of a gene that differ, and a row with no status, are
    /// never `ok`, in either order.
    #[test]
    fn gene_depth_verdicts_are_one_for_a_gene_and_never_ok_when_its_rows_differ() {
        let head = "gene\tstatus\tmessage\n";
        let verdicts = |rows: &str| gene_depth_verdicts(format!("{head}{rows}").lines());
        let one = |gene: &str, status: &str, message: &str| {
            vec![(gene.to_owned(), status.to_owned(), message.to_owned())]
        };
        assert_eq!(verdicts("GSTM1\tok\tfit\n"), one("GSTM1", "ok", "fit"));
        assert_eq!(
            verdicts(" gstm1 \tok\tfit\nGSTM1\tok\tfit\n"),
            one("GSTM1", "ok", "fit")
        );
        assert_eq!(
            verdicts("GSTM1\tok\n"),
            one(
                "GSTM1",
                DEPTH_TABLE_DAMAGED,
                "a row of the depth check for GSTM1 is cut short or damaged"
            )
        );
        for rows in [
            "GSTM1\tunreliable\tshallow\nGSTM1\tok\tfit\n",
            "GSTM1\tok\tfit\nGSTM1\tunreliable\tshallow\n",
            "gstm1\tunreliable\tshallow\nGSTM1\tok\tfit\n",
        ] {
            assert_eq!(
                verdicts(rows),
                one(
                    "GSTM1",
                    DEPTH_STATUS_DIFFERS,
                    "the depth check gives GSTM1 more than one status"
                ),
                "{rows:?}"
            );
        }
        for rows in [
            "GSTM1\nGSTM1\tok\tfit\n",
            "GSTM1\tok\tfit\nGSTM1\n",
            "GSTM1\t\tfit\n",
        ] {
            assert_eq!(
                verdicts(rows),
                one(
                    "GSTM1",
                    DEPTH_STATUS_DAMAGED,
                    "a row of the depth check gives GSTM1 no status"
                ),
                "{rows:?}"
            );
        }
        assert_eq!(verdicts("\tok\tfit\n"), Vec::new());
    }

    /// A depth check gives one status. Statuses that differ are never
    /// `ok`, in either order.
    #[test]
    fn depth_statuses_that_differ_are_not_ok_in_either_order() {
        assert_eq!(depth_check_status([]), None);
        assert_eq!(depth_check_status(["ok"]), Some("ok"));
        assert_eq!(depth_check_status(["ok", "ok"]), Some("ok"));
        for statuses in [
            ["unreliable", "ok"],
            ["ok", "unreliable"],
            ["ok", "ok "],
            ["", "ok"],
        ] {
            assert_eq!(
                depth_check_status(statuses),
                Some(DEPTH_STATUS_DIFFERS),
                "{statuses:?}"
            );
        }
        assert_ne!(DEPTH_STATUS_DIFFERS, "ok");
    }

    /// Step 32 writes `called` beside every diplotype it called. A CYP2D6
    /// row with a diplotype and another status, or none, is no call of
    /// pypgx, also when Cyrius agrees with the diplotype.
    #[test]
    fn a_cyp2d6_row_of_pypgx_without_the_status_called_is_no_call() {
        let d = tmp("pg-status");
        let header =
            "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_filter\tQuality\n";
        let head = "Sample\tGenotype\tFilter\n";
        let cy = put(&d, "c.tsv", &format!("{head}S\t*4/*4\tPASS\n"));
        let ok = put(&d, "ok.tsv", "status\tok\nmessage\t\n");
        let decide = |status: &str| {
            let pg = put(
                &d,
                "p.tsv",
                &format!(
                    "{header}CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM\t{status}\tPASS\t{CYP2D6_GT_VERIFIED}\n"
                ),
            );
            cyp2d6_row(Some(&pg), Some(&cy), Some(&ok)).unwrap()
        };
        for status in ["failed", "no call", "", "Called", "no call (depth check)"] {
            let row = decide(status);
            assert_eq!(
                row.decision,
                Decision::Withheld("indeterminate"),
                "{status:?}"
            );
            assert_eq!(row.reason, ONE_CALLER, "{status:?}");
            let said = if status.is_empty() {
                "its CYP2D6 row has a diplotype and no status".to_owned()
            } else {
                format!("its CYP2D6 row has the status {status}, not called")
            };
            assert_eq!(
                row.evidence,
                format!("pypgx: no call ({said}); Cyrius: *4/*4; depth check: ok"),
                "{status:?}"
            );
        }
        // The controls: the status step 32 writes, also with spaces around
        // it, and a summary from before the column.
        for status in ["called", " called "] {
            assert_eq!(
                decide(status).decision,
                Decision::Passed("*4/*4".to_owned()),
                "{status:?}"
            );
        }
        let older = put(&d, "older.tsv", "Gene\tDiplotype\nCYP2D6\t*4/*4\n");
        let row = cyp2d6_row(Some(&older), Some(&cy), Some(&ok)).unwrap();
        assert_eq!(row.decision, Decision::Passed("*4/*4".to_owned()));
        // A row that is no call keeps its own wording.
        let pg = put(
            &d,
            "p.tsv",
            &format!("{header}CYP2D6\tIndeterminate\t\tN/A\tBAM\tno call\t\t\n"),
        );
        let row = cyp2d6_row(Some(&pg), Some(&cy), Some(&ok)).unwrap();
        assert!(
            row.evidence.starts_with("pypgx: no call (Indeterminate);"),
            "{}",
            row.evidence
        );
        let _ = std::fs::remove_dir_all(d);
    }

    #[test]
    fn both_files_or_neither() {
        let d = tmp("both");
        let calls = d.join("calls.tsv").display().to_string();
        let missing = d
            .join("no-such-dir")
            .join("consensus.tsv")
            .display()
            .to_string();
        let r = outside_calls(&Inputs::default(), &calls, &missing);
        assert!(r.is_err());
        assert!(
            !std::path::Path::new(&calls).exists(),
            "the calls file stands alone"
        );
        let left: Vec<_> = std::fs::read_dir(&d).unwrap().collect();
        assert!(left.is_empty(), "a temporary file was left: {left:?}");
        let _ = std::fs::remove_dir_all(d);
    }
}
