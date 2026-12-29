//! "Why is there no reported finding for X?": the one answer that a lookup,
//! the live search and the MCP server give, from `summary.json` alone.
//!
//! The settings decide first. A gene or a site that the settings close gets
//! [`CLOSED`] before any result is read, so the answer is the same, byte for
//! byte, whether or not the sample has a variant there.
//!
//! Otherwise the answer says, in this order: where the reports name it, what
//! is in the sample's files but was held back and why, whether its reads were
//! there (the called regions, the exons step 16b measured, the mean depth),
//! and which steps have no result to read. A result of an earlier run is
//! named as one.
//!
//! [`Why::without_paths`] is for a reader outside the owner's computer. It
//! writes numbers, places and alleles that it has checked, and words of this
//! file: a saved note or reason can hold a file's name, so it never goes out.

use crate::names::names_of;
use og_facts::build::{Basis, GapReason, GeneAssessment, GeneScreen, State, state};
use og_summary::callability::{CALLABLE_SHARE, OwnerStatus, format_percent};
use og_summary::collect::phase::{UNCLEAR, UNPHASED};
use og_summary::collect::{no_result, spec_of};
use og_summary::secondary_findings::{filtered, hides, hides_row, shown_data, withheld_genes};
use pycompat::json::Value;
use pycompat::text;
use pycompat::value::{py_str, truthy};
use std::collections::{BTreeMap, BTreeSet};

/// The whole answer for a gene or a site that the settings close. It names
/// no gene, no site and no result.
pub const CLOSED: &str = "closed by settings: this sample's settings do not show results of this \
    kind. This answer is the same whether or not the sample has such a result.";

const NO_FINDING: &str = "No step of this run reports a finding for it.";

/// The first line when a result was held back or needs a review: the reports
/// can show it, and never as a settled one.
const NOT_CONFIRMED: &str = "No step of this run reports a confirmed finding for it.";

/// For a position that no rsID could be found for.
const NOT_MATCHED: &str = "Not matched to the reports: neither a table nor an annotation that this \
    answer reads gives an rsID here, so it does not say whether a step reports a finding at this \
    position. Ask for the gene.";

/// For a position with a called indel whose own annotated record was not
/// found there.
pub const MOVED: &str = "Not matched to the reports: the genotype file calls an insertion or a \
    deletion here, and no annotation that this answer reads has it at this position. The annotated \
    VCF can hold it at another position, so this answer does not say whether a step reports a \
    finding for it. Ask for the gene.";

/// For a position with a called variant that the annotated VCF does not have
/// and no table names. It gives no reason: step 13 reads the FILTER of the
/// variant VCF, and this answer reads the gVCF.
pub const NOT_ANNOTATED: &str = "Not matched to the reports: the genotype file calls a variant here \
    that the annotated VCF does not have, so the steps that read the annotated VCF did not look at \
    it. The ClinVar screen reads the calls themselves, and this answer does not say whether it \
    reports a finding for this variant. Ask for the gene.";

const LIMITS: &str = "This is not a negative clinical test. The reports do not list variants of \
    uncertain significance, likely benign variants or benign variants.";

/// Said on every open answer of a sample whose secondary findings are off,
/// so that it does not read as if the closed results were counted.
const FILTERED: &str = "Secondary findings are off for this sample: a result that also belongs to \
    a closed gene is not counted here.";

/// Held entries named in one answer.
const HELD_SHOWN: usize = 5;

/// The length of one line on the steps with no result. A reader that cuts a
/// long text must not lose a step.
const STEPS_LINE: usize = 400;

/// The sections with findings of their own: an answer names the ones that
/// have no result to read.
const SCREENS: [&str; 11] = [
    "clinvar",
    "acmg_sf",
    "carrier",
    "cpsr",
    "clinical",
    "annotsv",
    "chip",
    "expansions",
    "cpic",
    "parascopy",
    "bloodtype",
];

/// The lists of findings. A row in doubt is held, and any other is reported.
const FINDINGS: [(&str, &[&str]); 15] = [
    ("clinvar", &["hits"]),
    ("acmg_sf", &["clinvar_hits"]),
    ("acmg_sf", &["high_impact"]),
    ("acmg_sf", &["structural"]),
    ("clinical", &["acmg_sf", "clinvar_hits"]),
    ("clinical", &["acmg_sf", "high_impact"]),
    ("clinical", &["acmg_sf", "structural"]),
    ("carrier", &["carriers"]),
    ("carrier", &["hom_or_hemizygous"]),
    ("cpsr", &["plp"]),
    ("annotsv", &["rows"]),
    ("chip", &["calls"]),
    ("chip", &["high_fraction_hotspots"]),
    ("expansions", &["flagged"]),
    ("traits", &["rows"]),
];

/// The lists of rows that a step read and set aside.
const HELD: [(&str, &[&str]); 5] = [
    ("acmg_sf", &["not_reported"]),
    ("clinical", &["acmg_sf", "not_reported"]),
    ("carrier", &["set_aside"]),
    ("carrier", &["uncertain"]),
    ("annotsv", &["downgraded"]),
];

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, key| match v {
        Value::Object(o) => o.get(*key),
        _ => None,
    })
}

fn list<'a>(v: &'a Value, path: &[&str]) -> &'a [Value] {
    match get(v, path) {
        Some(Value::Array(rows)) => rows,
        _ => &[],
    }
}

/// A scalar cell as text; `None` for a missing, empty or `.` one.
fn cell(row: &Value, key: &str) -> Option<String> {
    let v = get(row, &[key])
        .filter(|v| matches!(v, Value::Str(_) | Value::Int(_) | Value::Float(_)))?;
    py_str(v).ok().filter(|t| !matches!(t.trim(), "" | "."))
}

/// `Title (step N)` of a section, in this version's words: a saved title is
/// free text of the file.
fn title(key: &str) -> String {
    match spec_of(key) {
        Some(spec) => format!("{} (step {})", spec.title, spec.step),
        None => key.to_owned(),
    }
}

/// The longest allele that [`checked_variant`] writes out.
const ALLELE_SHOWN: usize = 50;

/// A chromosome as the results write it, with or without `chr`.
fn is_chrom(name: &str) -> bool {
    let name = name.strip_prefix("chr").unwrap_or(name);
    matches!(name, "X" | "Y" | "M" | "MT") || (1..=22).any(|n| n.to_string() == name)
}

/// A plain number of at most `digits` digits.
fn is_count(text: &str, digits: usize) -> bool {
    (1..=digits).contains(&text.len()) && text.bytes().all(|b| b.is_ascii_digit())
}

/// The number in a cell, as the file writes it, when it is a short one.
fn number(row: &Value, key: &str) -> Option<String> {
    cell(row, key).filter(|t| {
        t.len() <= 12
            && t.bytes().all(|b| b.is_ascii_digit() || b == b'.')
            && t.parse::<f64>().is_ok()
    })
}

/// The one or two counts of a repeat (`19/45`).
fn repeat_count(row: &Value) -> Option<String> {
    cell(row, "repeat_count").filter(|t| {
        let counts: Vec<&str> = t.split('/').collect();
        counts.len() <= 2 && counts.iter().all(|n| is_count(n, 6))
    })
}

/// `text` when it is one of the words a step writes.
fn word(text: Option<String>, words: &[&'static str]) -> Option<&'static str> {
    let text = text?;
    words.iter().find(|w| **w == text).copied()
}

/// [`variant`] with each part checked: a chromosome, a position, and
/// alleles of plain bases. A part that is none of these is left out.
fn checked_variant(row: &Value) -> String {
    if let Some(sv) = cell(row, "sv") {
        let place = sv.split_once(':').and_then(|(chrom, span)| {
            let (first, last) = span.split_once('-')?;
            (is_chrom(chrom) && is_count(first, 9) && is_count(last, 9)).then_some(&sv)
        });
        let kind = word(
            cell(row, "type"),
            &["DEL", "DUP", "INS", "INV", "BND", "CNV", "TRA"],
        );
        return match (place, kind) {
            (Some(sv), Some(kind)) => format!("structural variant {sv} {kind}"),
            (Some(sv), None) => format!("structural variant {sv}"),
            (None, _) => "structural variant".to_owned(),
        };
    }
    let written = cell(row, "variant").or_else(|| {
        Some(format!(
            "{}:{} {}>{}",
            cell(row, "chrom")?,
            cell(row, "pos")?,
            cell(row, "ref")?,
            cell(row, "alt")?
        ))
    });
    if let Some(written) = written {
        let (place, alleles) = written.split_once(' ').unwrap_or((&written, ""));
        let Some((chrom, pos)) = place.split_once(':') else {
            return String::new();
        };
        if !is_chrom(chrom) || !is_count(pos, 9) {
            return String::new();
        }
        let place = format!("chr{}:{pos}", chrom.strip_prefix("chr").unwrap_or(chrom));
        let plain = |allele: &str| {
            (1..=ALLELE_SHOWN).contains(&allele.len())
                && allele
                    .bytes()
                    .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N' | b'*'))
        };
        return match alleles.split_once('>') {
            Some((r, a)) if plain(r) && plain(a) => format!("{place} {r}>{a}"),
            _ => place,
        };
    }
    match (cell(row, "locus"), repeat_count(row)) {
        (Some(_), Some(n)) => format!("repeat count {n}"),
        _ => String::new(),
    }
}

/// The variant of a row as `chr7:117559590 ATCT>A`, a repeat's or an SV's
/// own words, or an empty text.
fn variant(row: &Value, local: bool) -> String {
    if !local {
        return checked_variant(row);
    }
    if let Some(v) = cell(row, "variant") {
        return if v.starts_with("chr") {
            v
        } else {
            format!("chr{v}")
        };
    }
    if let (Some(c), Some(p), Some(r), Some(a)) = (
        cell(row, "chrom"),
        cell(row, "pos"),
        cell(row, "ref"),
        cell(row, "alt"),
    ) {
        return format!("{c}:{p} {r}>{a}");
    }
    if let Some(sv) = cell(row, "sv") {
        return match cell(row, "type") {
            Some(kind) => format!("structural variant {sv} {kind}"),
            None => format!("structural variant {sv}"),
        };
    }
    match (cell(row, "locus"), cell(row, "repeat_count")) {
        (Some(_), Some(n)) => format!("repeat count {n}"),
        _ => String::new(),
    }
}

/// Why a row of a findings list is no confident call, or `None` when it is.
fn doubt(row: &Value, local: bool) -> Option<String> {
    let on = |key: &str| get(row, &[key]).is_some_and(truthy);
    // The row's own text, for the owner alone.
    let own = |key: &str| cell(row, key).filter(|_| local);
    if on("low_confidence") {
        if let Some(why) = own("call_evidence") {
            return Some(why);
        }
        let read: Vec<String> = [("gq", "genotype quality"), ("dp", "read depth")]
            .into_iter()
            .filter_map(|(key, name)| {
                let value = if local {
                    cell(row, key)
                } else {
                    number(row, key)
                };
                Some(format!("{name} {}", value?))
            })
            .collect();
        return Some(if read.is_empty() {
            "low-confidence call".to_owned()
        } else {
            format!("low-confidence call with {}", read.join(" and "))
        });
    }
    if on("weak_call") {
        return Some(own("call_note").unwrap_or_else(|| "weak call".to_owned()));
    }
    if let Some(status) = cell(row, "clinical_status").filter(|s| s == "uncertain") {
        return Some(own("clinical_note").unwrap_or(status));
    }
    // A site of the traits table that was not read.
    if get(row, &["trait"]).is_some()
        && let Some(status) = cell(row, "status").filter(|s| s != "called")
    {
        return Some(if local {
            format!("the genotype was not read ({status})")
        } else {
            "the genotype was not read".to_owned()
        });
    }
    None
}

/// Why a step set a row aside, when the row says it.
fn aside(row: &Value, local: bool) -> Option<String> {
    if !local {
        return doubt(row, local).or_else(|| checked_aside(row));
    }
    doubt(row, local)
        .or_else(|| cell(row, "reason"))
        .or_else(|| {
            let class = cell(row, "acmg_class")?;
            let rule = cell(row, "rule_detail").or_else(|| cell(row, "rule"));
            Some(match rule {
                Some(rule) => format!("counted as class {class}: {rule}"),
                None => format!("counted as class {class}"),
            })
        })
        .or_else(|| cell(row, "interpretation"))
        .or_else(|| {
            let kind = cell(row, "kind")?;
            Some(match cell(row, "name") {
                Some(name) => format!("{kind}: {name}"),
                None => kind,
            })
        })
}

/// [`aside`] in words of this file: the saved reason only picks one.
fn checked_aside(row: &Value) -> Option<String> {
    if let Some(reason) = cell(row, "reason") {
        let gene = cell(row, "gene").unwrap_or_default();
        return Some(
            if let Some(known) = word(Some(reason.clone()), &[UNCLEAR, UNPHASED]) {
                known
            } else if reason.starts_with(&format!("{gene} is reported for ")) {
                "the reporting rule of its gene is not met"
            } else if reason.starts_with("no alt copy called") {
                "no copy of the variant was called"
            } else if reason.starts_with("ClinVar lists ") {
                "ClinVar lists it for another condition than the one of this list"
            } else {
                "the step set it aside"
            }
            .to_owned(),
        );
    }
    if let Some(class) = word(cell(row, "acmg_class"), &["1", "2", "3", "4", "5"]) {
        return Some(format!("counted as class {class}"));
    }
    if let Some(known) = word(cell(row, "interpretation"), &[UNCLEAR, UNPHASED]) {
        return Some(known.to_owned());
    }
    ["acmg_class", "interpretation", "kind"]
        .iter()
        .any(|key| cell(row, key).is_some())
        .then(|| "the step set it aside".to_owned())
}

/// What the results hold for one gene or rsID.
#[derive(Debug, Default, Clone)]
struct Seen {
    /// The sections that report it.
    reported: Vec<String>,
    /// Whether one of them has a result of this run, and whether one rests
    /// on files of an earlier run.
    fresh: bool,
    aged: bool,
    /// The variants reported.
    variants: BTreeSet<String>,
    /// Variant and sentence of each row held back.
    held: Vec<(String, String)>,
    /// What a step read of it with nothing to report.
    read: Vec<String>,
    /// The other sections that name it.
    named: Vec<String>,
}

impl Seen {
    fn report(&mut self, section: &str, variant: &str, earlier: Option<bool>) {
        self.fresh |= earlier != Some(true);
        self.aged |= earlier.is_some();
        if !variant.is_empty() {
            self.variants.insert(variant.to_owned());
        }
        if !self.reported.iter().any(|s| s == section) {
            self.reported.push(section.to_owned());
        }
    }

    fn hold(&mut self, section: &str, variant: String, why: &str) {
        // The first list that names a variant says the most about its call.
        if !variant.is_empty() && self.held.iter().any(|(v, _)| *v == variant) {
            return;
        }
        let why = why.trim().trim_end_matches('.');
        let what = if variant.is_empty() {
            String::new()
        } else {
            format!("{variant}, ")
        };
        self.held.push((
            variant,
            format!("Held back, not a confirmed finding: {what}{why}. Source: {section}."),
        ));
    }
}

/// The sections with no list of findings that can name a gene. Sample
/// identity and the couple screen are not here: they are about another
/// person too.
const NAMED: [&str; 11] = [
    "pharmcat",
    "pypgx",
    "cyrius",
    "parascopy",
    "paralogs",
    "hla",
    "lpa",
    "vntyper",
    "mito",
    "exomiser",
    "mei",
];

/// Every name that `v` or a row inside it gives.
fn names_in(v: &Value, out: &mut BTreeSet<String>) {
    match v {
        Value::Object(o) => {
            let (genes, rsids) = names_of(v);
            out.extend(genes.into_iter().chain(rsids));
            o.values().for_each(|v| names_in(v, out));
        }
        Value::Array(rows) => rows.iter().for_each(|v| names_in(v, out)),
        _ => {}
    }
}

/// Every answer of one summary.
pub struct Why<'a> {
    summary: &'a Value,
    screen: GeneScreen<'a>,
    filtered: bool,
    seen: BTreeMap<String, Seen>,
    /// The lines on the steps with no result to read, when there are any.
    unread: Vec<String>,
    /// Whether the answer stays with the owner's own files: it can then name
    /// the called regions and give a step's own reason.
    local: bool,
}

impl<'a> Why<'a> {
    pub fn new(summary: &'a Value) -> Self {
        Self::of(summary, true)
    }

    /// The same for a reader that must not get the called regions or a text
    /// that can name a file.
    pub fn without_paths(summary: &'a Value) -> Self {
        Self::of(summary, false)
    }

    fn of(summary: &'a Value, local: bool) -> Self {
        let mut why = Self {
            summary,
            screen: GeneScreen::new(summary),
            filtered: filtered(summary),
            seen: BTreeMap::new(),
            unread: unread(summary, local),
            local,
        };
        why.read();
        why
    }

    /// The data of a section with a result of this run or of an earlier one.
    fn data(&self, key: &str) -> Option<&'a Value> {
        matches!(state(self.summary, key), State::Ok | State::Stale)
            .then(|| get(self.summary, &["sections", key, "data"]))
            .flatten()
    }

    /// The files of an earlier run that a section's result rests on: `None`
    /// for a result of this run, else whether all of it is from an earlier one.
    fn earlier(&self, key: &str) -> Option<bool> {
        if state(self.summary, key) == State::Stale {
            return Some(true);
        }
        get(self.summary, &["sections", key, "older_files"])
            .is_some_and(truthy)
            .then_some(false)
    }

    /// [`title`], and that the result is not one of this run.
    fn source(&self, key: &str) -> String {
        let title = title(key);
        match self.earlier(key) {
            None => title,
            Some(true) => format!("{title}, from an earlier run"),
            Some(false) => format!("{title}, in part from an earlier run"),
        }
    }

    /// Adds a section to the ones that report `row`.
    fn report(&mut self, key: &str, row: &Value, at: &str) {
        let (section, earlier) = (self.source(key), self.earlier(key));
        self.note(row, |s| s.report(&section, at, earlier));
    }

    fn note(&mut self, row: &Value, add: impl Fn(&mut Seen)) {
        // A summary of an earlier version can still hold a closed row, and
        // naming it here would open its rsID.
        if self.filtered && hides_row(row) {
            return;
        }
        let (genes, rsids) = names_of(row);
        for name in genes.into_iter().chain(rsids) {
            add(self.seen.entry(name).or_default());
        }
    }

    fn read(&mut self) {
        for (key, path) in FINDINGS {
            let Some(data) = self.data(key) else { continue };
            let section = self.source(key);
            for row in list(data, path) {
                let at = variant(row, self.local);
                match doubt(row, self.local) {
                    Some(why) => self.note(row, |s| s.hold(&section, at.clone(), &why)),
                    None => self.report(key, row, &at),
                }
            }
        }
        for (key, path) in HELD {
            let Some(data) = self.data(key) else { continue };
            let section = self.source(key);
            for row in list(data, path) {
                let (at, why) = (variant(row, self.local), aside(row, self.local));
                self.note(row, |s| match &why {
                    Some(why) => s.hold(&section, at.clone(), why),
                    // The carrier list also sets aside a variant that counts
                    // for another list, and gives no reason.
                    None if s.variants.contains(&at) => {}
                    None => s.hold(&section, at.clone(), "the step set it aside"),
                });
            }
        }
        self.read_medicines();
        self.read_repeats();
        self.read_clones();
        self.read_blood();
        self.read_smn1();
        for key in NAMED {
            let Some(data) = self.data(key) else { continue };
            let section = self.source(key);
            let mut names = BTreeSet::new();
            names_in(&shown_data(self.filtered, key, data), &mut names);
            for name in names {
                self.seen
                    .entry(name)
                    .or_default()
                    .named
                    .push(section.clone());
            }
        }
    }

    fn read_medicines(&mut self) {
        let Some(data) = self.data("cpic") else {
            return;
        };
        let section = self.source("cpic");
        for row in list(data, &["genes"]) {
            let status = cell(row, "status").unwrap_or_else(|| "no status".to_owned());
            if matches!(status.as_str(), "normal" | "non-normal") {
                self.report("cpic", row, "");
            } else {
                let why = if self.local {
                    let read =
                        cell(row, "diplotype").map_or_else(String::new, |d| format!(" ({d})"));
                    format!("its medicine genotype is {status}{read}")
                } else {
                    let status = word(
                        Some(status),
                        &["ambiguous", "incomplete", "unclear", "not called"],
                    );
                    format!(
                        "its medicine genotype is {}",
                        status.unwrap_or("not settled")
                    )
                };
                self.note(row, |s| s.hold(&section, String::new(), &why));
            }
        }
    }

    fn read_repeats(&mut self) {
        let Some(data) = self.data("expansions") else {
            return;
        };
        let section = self.source("expansions");
        let not_sized: Vec<&str> = list(data, &["unsized"])
            .iter()
            .filter_map(|v| match v {
                Value::Str(locus) => Some(locus.as_str()),
                _ => None,
            })
            .collect();
        for row in list(data, &["loci"]) {
            let locus = cell(row, "locus").unwrap_or_default();
            let count = if self.local {
                cell(row, "repeat_count")
            } else {
                repeat_count(row)
            }
            .unwrap_or_else(|| "no count".to_owned());
            // A flagged locus is already in the list of findings.
            if self.seen.get(&text::upper(&locus)).is_some_and(|s| {
                !s.reported.is_empty() || s.held.iter().any(|(v, _)| v.starts_with("repeat count"))
            }) {
                continue;
            }
            if not_sized.contains(&locus.as_str()) {
                let why = format!("its repeat was not sized ({count})");
                self.note(row, |s| s.hold(&section, String::new(), &why));
            } else if let Some(band) = cell(row, "zone_label") {
                let band = if self.local {
                    band
                } else {
                    "between the normal and the pathogenic range".to_owned()
                };
                let why = format!("its repeat was read as {count}, {band}");
                self.note(row, |s| s.hold(&section, String::new(), &why));
            } else if let Some(note) = cell(row, "clinical_note") {
                let why = if self.local {
                    format!("its repeat was read as {count}. {note}")
                } else {
                    format!("its repeat was read as {count}, and the report has a note on it")
                };
                self.note(row, |s| s.hold(&section, String::new(), &why));
            } else {
                let limit = if self.local {
                    cell(row, "pathologic_min")
                } else {
                    number(row, "pathologic_min")
                };
                let limit = limit.map_or_else(String::new, |n| {
                    format!("; a pathogenic repeat starts at {n}")
                });
                let status = cell(row, "status").filter(|status| {
                    self.local
                        || status.len() <= 40
                            && status.split(',').all(|word| {
                                matches!(
                                    word,
                                    "normal" | "premutation" | "pre_mutation" | "full_mutation"
                                )
                            })
                });
                let status = status.unwrap_or_else(|| "no status".to_owned());
                let line =
                    format!("Its repeat was read as {count} ({status}{limit}). Source: {section}.");
                self.note(row, |s| s.read.push(line.clone()));
            }
        }
        for row in list(data, &["key_loci"]) {
            if cell(row, "repeat_count").as_deref() == Some("not in output") {
                self.note(row, |s| {
                    s.hold(
                        &section,
                        String::new(),
                        "its repeat is not in the caller's output",
                    );
                });
            }
        }
    }

    fn read_clones(&mut self) {
        let Some(data) = self.data("chip") else {
            return;
        };
        let section = self.source("chip");
        let below = get(data, &["other"])
            .filter(|n| !matches!(n, Value::Int(0)))
            .filter(|n| self.local || matches!(n, Value::Int(_)))
            .and_then(|n| py_str(n).ok());
        for row in list(data, &["genes"]) {
            let named = cell(row, "gene").and_then(|g| self.seen.get(&text::upper(&g)));
            if named.is_some_and(|s| s.reported.contains(&section)) {
                continue;
            }
            let status = cell(row, "status").unwrap_or_else(|| "no status".to_owned());
            let value = |key: &str| {
                if self.local {
                    cell(row, key)
                } else {
                    number(row, key)
                }
            };
            let depth = value("mean_depth").unwrap_or_else(|| "unknown".to_owned());
            if status == "covered" {
                let limit = value("detection_limit_vaf").map_or_else(String::new, |v| {
                    format!(", which can show a variant in a share of {v} of the reads or more")
                });
                let below = below.as_ref().map_or_else(String::new, |n| {
                    format!(
                        " Over all genes of that screen, {n} candidate(s) did not pass its rules."
                    )
                });
                let line = format!(
                    "The screen for blood-cell variants read it at a mean depth of \
                     {depth}{limit}.{below} Source: {section}."
                );
                self.note(row, |s| s.read.push(line.clone()));
            } else {
                let status = if self.local {
                    format!("{status}, ")
                } else {
                    word(
                        Some(status),
                        &["low depth", "partly_covered", "too_shallow"],
                    )
                    .map_or_else(String::new, |word| format!("{word}, "))
                };
                let why = format!(
                    "the screen for blood-cell variants could not read it ({status}mean depth \
                     {depth})"
                );
                self.note(row, |s| s.hold(&section, String::new(), &why));
            }
        }
    }

    fn read_blood(&mut self) {
        let Some(data) = self.data("bloodtype") else {
            return;
        };
        let (section, earlier) = (self.source("bloodtype"), self.earlier("bloodtype"));
        for row in list(data, &["systems"]) {
            let Some(system) = cell(row, "system") else {
                continue;
            };
            // ABO and RhD carry the name of their gene.
            let seen = self.seen.entry(text::upper(&system)).or_default();
            let note = cell(row, "note")
                .filter(|_| self.local)
                .map_or_else(String::new, |n| format!(" ({n})"));
            // "not determined" and "not assessed" are no type.
            if cell(row, "phenotype").is_some_and(|p| !p.starts_with("not ")) {
                seen.report(&section, "", earlier);
                // The report says a low confidence beside the type too.
                if cell(row, "confidence").as_deref() == Some("low") {
                    seen.held.push((
                        String::new(),
                        format!(
                            "Its blood type was read with low confidence{note}. Source: {section}."
                        ),
                    ));
                }
            } else {
                seen.hold(
                    &section,
                    String::new(),
                    &format!("its blood type was not read{note}"),
                );
            }
        }
    }

    /// The copies of SMN1, from Paraphase on long reads or else from
    /// Parascopy, as the live card takes them.
    fn read_smn1(&mut self) {
        let long = self
            .data("paralogs")
            .into_iter()
            .flat_map(|d| list(d, &["genes"]))
            .find(|g| {
                cell(g, "gene").as_deref() == Some("SMN1")
                    && cell(g, "status").as_deref() == Some("called")
            })
            .and_then(|g| Some(("paralogs", cell(g, "copy_number")?)));
        let short = self.data("parascopy").and_then(|d| get(d, &["smn1"]));
        let count = long
            .or_else(|| Some(("parascopy", cell(short?, "cn")?)))
            .filter(|(_, n)| self.local || is_count(n, 3))
            .map(|(key, n)| (self.source(key), self.earlier(key), n));
        let differ = self
            .data("paralogs")
            .and_then(|d| cell(get(d, &["smn1"])?, "agree"))
            .is_some_and(|a| a == "disagree");
        if count.is_none() && short.is_none() {
            return;
        }
        let parascopy = self.source("parascopy");
        let seen = self.seen.entry("SMN1".to_owned()).or_default();
        match count {
            Some((section, ..)) if differ => {
                let why = "Paraphase and Parascopy count its copies differently";
                seen.hold(&section, String::new(), why);
            }
            Some((section, earlier, n)) if n == "0" || n == "1" => {
                seen.report(&section, "", earlier);
            }
            Some((section, _, n)) => seen
                .read
                .push(format!("Its copies were counted: {n}. Source: {section}.")),
            None => {
                let why = "its copies could not be counted";
                seen.hold(&parascopy, String::new(), why);
            }
        }
    }

    /// The genes, in upper case, whose answer can differ from that of a gene
    /// that nothing names. Every gene that the settings close is one of them,
    /// whatever the sample has.
    pub fn listed(&self) -> BTreeSet<String> {
        let closed = if self.filtered { withheld_genes() } else { &[] };
        self.screen
            .listed()
            .chain(closed.iter().map(|gene| text::upper(gene)))
            .chain(self.seen.keys().cloned())
            .filter(|name| !crate::names::is_rsid(name))
            .collect()
    }

    /// The rsIDs that the results name.
    pub fn rsids(&self) -> impl Iterator<Item = &str> {
        self.seen
            .keys()
            .map(String::as_str)
            .filter(|name| crate::names::is_rsid(name))
    }

    /// Whether the reports hold a finding of this run for a gene (upper case)
    /// or an rsID (lower case) and nothing of it was held back.
    pub fn is_reported(&self, name: &str) -> bool {
        self.seen
            .get(name)
            .is_some_and(|s| s.fresh && !s.aged && s.held.is_empty())
    }

    /// The answer for a gene.
    pub fn gene(&self, gene: &str) -> Vec<String> {
        if self.filtered && hides(gene) {
            return vec![CLOSED.to_owned()];
        }
        let gene = text::upper(gene);
        let mut out = self.named(&gene);
        out.push(self.reading(&gene));
        self.finish(out)
    }

    /// The answer for an rsID. An rsID does not tell its gene, so with
    /// secondary findings off one that the shown results do not name is
    /// closed, unless `placed` says that fixed tables place it outside every
    /// closed gene.
    pub fn rsid(&self, rsid: &str, placed: bool) -> Vec<String> {
        let rsid = text::lower(rsid);
        if self.filtered && !placed && !self.seen.contains_key(&rsid) {
            return vec![CLOSED.to_owned()];
        }
        let mut out = self.named(&rsid);
        if !placed && !self.seen.contains_key(&rsid) {
            out.push(
                "The results do not name this rsID. For the genotype and the reads at its \
                 position, run scripts/owngenome-lookup.sh --why on this computer."
                    .to_owned(),
            );
            if let Some(scope) = self.regions() {
                out.push(scope);
            }
        }
        self.finish(out)
    }

    /// The answer for a position that no closed gene holds, from the rsIDs
    /// found there. `all` says that every variant known there has its rsID in
    /// the list: only then does no match mean that no step reports one. `unmatched`
    /// has [`MOVED`] or [`NOT_ANNOTATED`] when a variant is called there and its
    /// annotated record was not found.
    pub fn position(&self, rsids: &[String], all: bool, unmatched: &[&str]) -> Vec<String> {
        let known: Vec<&String> = rsids
            .iter()
            .filter(|rsid| self.seen.contains_key(*rsid))
            .collect();
        let mut out = match known.as_slice() {
            [] if !unmatched.is_empty() => Vec::new(),
            [] if all => vec![NO_FINDING.to_owned()],
            [] => vec![NOT_MATCHED.to_owned()],
            [rsid] if unmatched.is_empty() => self.named(rsid),
            _ => known
                .iter()
                .flat_map(|rsid| {
                    let lines = self.named(rsid);
                    lines.into_iter().map(move |line| format!("{rsid}: {line}"))
                })
                .collect(),
        };
        out.extend(unmatched.iter().map(|&line| line.to_owned()));
        self.finish(out)
    }

    /// Why the called regions of the run give no evidence at a position.
    pub fn outside(&self, chrom: &str, pos: u64) -> Option<String> {
        let reason = self.screen.scope().site(chrom, pos)?;
        Some(self.scope_line(reason))
    }

    fn named(&self, name: &str) -> Vec<String> {
        let none = Seen::default();
        let seen = self.seen.get(name).unwrap_or(&none);
        let named: Vec<&str> = seen
            .named
            .iter()
            .filter(|s| !seen.reported.contains(s))
            .map(String::as_str)
            .collect();
        let mut out = Vec::new();
        if !seen.reported.is_empty() {
            out.push(format!(
                "{}: {}.",
                if seen.fresh {
                    "The reports have a result for it"
                } else {
                    "This run has no result for it. The reports still show one of an earlier run"
                },
                seen.reported.join("; ")
            ));
        } else if !seen.held.is_empty() {
            out.push(NOT_CONFIRMED.to_owned());
        } else if named.is_empty() {
            out.push(NO_FINDING.to_owned());
        }
        if !named.is_empty() {
            let first = if out.is_empty() {
                "No list of findings names it, but the report has results that do"
            } else {
                "Other results that name it"
            };
            out.push(format!("{first}: {}.", named.join("; ")));
        }
        let held = &seen.held;
        out.extend(held.iter().take(HELD_SHOWN).map(|(_, line)| line.clone()));
        if held.len() > HELD_SHOWN {
            out.push(format!(
                "Held back too: {} more entries, in the same reports.",
                held.len() - HELD_SHOWN
            ));
        }
        out.extend(seen.read.iter().cloned());
        out
    }

    fn finish(&self, mut out: Vec<String>) -> Vec<String> {
        out.extend(self.unread.clone());
        out.push(LIMITS.to_owned());
        if self.filtered {
            out.push(FILTERED.to_owned());
        }
        out
    }

    /// The called regions of the run, when they are not the whole genome.
    fn regions(&self) -> Option<String> {
        let scope = self.screen.scope();
        let run = list(self.summary, &["manifest"])
            .iter()
            .find_map(|row| match row {
                Value::Array(c) => match c.as_slice() {
                    [Value::Str(kind), Value::Str(key), Value::Str(regions)]
                        if kind == "run" && key == "intervals" && !regions.trim().is_empty() =>
                    {
                        Some(regions.trim().to_owned())
                    }
                    _ => None,
                },
                _ => None,
            });
        if let Some(regions) = run.or_else(|| cell(get(self.summary, &["scope"])?, "intervals")) {
            return Some(if self.local {
                format!("This run called only these regions: {regions}.")
            } else {
                "This run called only the regions it was given.".to_owned()
            });
        }
        let mut missing: Vec<String> = scope
            .autosomes
            .as_ref()
            .map(|have| {
                (1..=22)
                    .map(|n| format!("chr{n}"))
                    .filter(|c| !have.contains(c))
                    .collect()
            })
            .unwrap_or_default();
        if scope.chrx == Some(false) {
            missing.push("chrX".to_owned());
        }
        (!missing.is_empty()).then(|| format!("This run has no calls on: {}.", missing.join(", ")))
    }

    fn scope_line(&self, reason: GapReason) -> String {
        let regions = self
            .regions()
            .map_or_else(String::new, |line| format!(" {line}"));
        match reason {
            GapReason::OutsideScope => {
                format!("Not read: it is outside what this run called.{regions}")
            }
            GapReason::PartialScope => {
                format!("Read in part: this run called only a part of it.{regions}")
            }
            GapReason::Array => "Read in part: this sample is from a genotyping array, which \
                reads a fixed list of sites and not the bases between them."
                .to_owned(),
            GapReason::Exome => "Read in part: this sample is an exome, which reads the captured \
                exons and not the rest of the genome."
                .to_owned(),
            GapReason::UnknownScope
            | GapReason::Unreadable(_)
            | GapReason::NotRead
            | GapReason::NotMeasured
            | GapReason::Other => {
                format!("Not known: the summary does not show that this run called it.{regions}")
            }
        }
    }

    /// Whether the reads of a gene were there, and what shows it.
    fn reading(&self, gene: &str) -> String {
        match self.screen.assess(gene) {
            GeneAssessment::Closed => CLOSED.to_owned(),
            GeneAssessment::Assessed(witness) => self.witness(gene, witness.basis()),
            GeneAssessment::NotAssessed(GapReason::Unreadable(key)) => {
                format!("Not assessed: the result of {} cannot be read.", title(key))
            }
            GeneAssessment::NotAssessed(GapReason::NotRead) => self.not_read(gene),
            GeneAssessment::NotAssessed(GapReason::NotMeasured) => self.not_measured(),
            GeneAssessment::Partial(GapReason::NotMeasured) => {
                let depth = self
                    .screen
                    .mean_depth()
                    .map_or_else(String::new, |d| format!(" ({d:.1})"));
                format!(
                    "Not shown to be read: step 16b has no complete result for this gene. Only the \
                     mean depth of the whole genome{depth} is known, and it does not show a gap in \
                     one gene."
                )
            }
            GeneAssessment::NotAssessed(reason) | GeneAssessment::Partial(reason) => {
                self.scope_line(reason)
            }
        }
    }

    /// `10 or more reads of mapping quality 20 or more`, as step 16b counted.
    fn floor(&self) -> String {
        let value = |key: &str, default: i128| {
            self.data("callability")
                .and_then(|c| match get(c, &[key]) {
                    Some(Value::Int(n)) => Some(*n),
                    _ => None,
                })
                .unwrap_or(default)
        };
        format!(
            "{} or more reads of mapping quality {} or more",
            value("min_depth", 10),
            value("min_mapq", 20)
        )
    }

    fn min_share(&self) -> f64 {
        match self
            .data("callability")
            .and_then(|c| get(c, &["min_share"]))
        {
            Some(Value::Float(share)) => *share,
            _ => CALLABLE_SHARE,
        }
    }

    fn witness(&self, gene: &str, basis: Basis) -> String {
        let depth = self.screen.mean_depth().map_or_else(String::new, |d| {
            format!(" The mean depth of the genome is {d:.1}.")
        });
        let share = format_percent(self.min_share(), self.min_share());
        let floor = self.floor();
        match (basis, self.screen.exons(gene)) {
            (Basis::Measured, Some(n)) => format!(
                "Its reads were there: step 16b measured its {n} coding exon(s), and each has \
                 {floor} on at least {share}% of its bases.{depth}"
            ),
            (Basis::Measured, None) => format!(
                "Its reads were there: step 16b measured the gene, and at least {share}% of the bases \
                 it counts have {floor}.{depth}"
            ),
            (Basis::MeanDepth, _) => {
                format!("Read on the mean depth of the genome alone.{depth}")
            }
            (Basis::Call, _) => "Read by a caller of its own.".to_owned(),
        }
    }

    fn not_read(&self, gene: &str) -> String {
        let Some(row) = self.screen.unread(gene) else {
            return "Not read: the reference of this run does not hold this gene, or the sample \
                has no Y chromosome."
                .to_owned();
        };
        let floor = self.floor();
        let min = self.min_share();
        let limit = format_percent(min, min);
        let status = cell(row, "status").unwrap_or_default();
        let share = match get(row, &["share"]) {
            Some(Value::Float(x)) => Some(*x),
            Some(Value::Int(x)) => Some(*x as f64),
            _ => None,
        };
        // The summary's own text goes no further: the exon's name is checked,
        // and the other words are the ones step 16b's reader writes.
        let mut line = if let Some(exon) = self.screen.unread_exon(gene) {
            format!(
                "Not read well enough to call: exon {} is {}% callable (bases with {floor}); a \
                 call needs {limit}%.",
                exon.exon,
                format_percent(exon.share, min)
            )
        } else if let Some(word) = [
            "not on this reference",
            "not assessed on an exome",
            "no Y chromosome",
        ]
        .into_iter()
        .find(|word| *word == status)
        {
            format!("Not read: {word}.")
        } else if status == "coding exons not measured" {
            "Not shown to be read: step 16b did not measure each of its coding exons.".to_owned()
        } else if let Some(share) = share.filter(|share| *share < min) {
            format!(
                "Not read well enough to call: {}% of its bases are callable ({floor}); a call \
                 needs {limit}%.",
                format_percent(share, min)
            )
        } else {
            "Not read well enough to call: step 16b lists it as not read.".to_owned()
        };
        if let Some(owner) = cell(row, "owner") {
            let name = if self.local {
                let step =
                    cell(row, "owner_step").map_or_else(String::new, |s| format!(" (step {s})"));
                format!(": {owner}{step}")
            } else {
                String::new()
            };
            line += &format!(
                " A caller of its own reads this gene{name}, {}.",
                OwnerStatus::from_row(row).word()
            );
        }
        line
    }

    fn not_measured(&self) -> String {
        match state(self.summary, "clinvar") {
            State::Ok => match self.screen.unproven() {
                Some(why) => format!("Not assessed: {}.", why.trim_end_matches('.')),
                None => "Not assessed: nothing shows that its reads were there.".to_owned(),
            },
            state @ (State::Missing | State::Stale | State::Failed | State::Unreadable) => {
                format!("Not assessed: {} {}.", title("clinvar"), state_words(state))
            }
        }
    }
}

fn state_words(state: State) -> &'static str {
    match state {
        State::Ok => "has a result",
        State::Missing => "did not run",
        State::Stale => "has a result of an earlier run only",
        State::Failed => "failed",
        State::Unreadable => "wrote a result that cannot be read",
    }
}

fn unread(summary: &Value, local: bool) -> Vec<String> {
    let steps: Vec<String> = SCREENS
        .into_iter()
        .filter_map(|key| {
            let words = match state(summary, key) {
                State::Ok => {
                    let why = no_result(key, get(summary, &["sections", key, "data"])?)?;
                    if local {
                        why
                    } else {
                        "gave no result".to_owned()
                    }
                }
                state @ (State::Missing | State::Stale | State::Failed | State::Unreadable) => {
                    state_words(state).to_owned()
                }
            };
            Some(format!("{}: {words}", title(key)))
        })
        .collect();
    let mut lines: Vec<String> = Vec::new();
    for step in steps {
        match lines.last_mut() {
            Some(line) if line.len() + step.len() < STEPS_LINE => {
                line.push_str("; ");
                line.push_str(&step);
            }
            _ => lines.push(format!("Steps with no result of this run: {step}")),
        }
    }
    lines.iter_mut().for_each(|line| line.push('.'));
    lines
}
