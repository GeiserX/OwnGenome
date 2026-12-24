//! The clinical variant filter (step 23) with its ACMG secondary-findings
//! tier, and the variant prioritization (step 31, slivar) with its
//! compound-het pairs phased from the reads.
//!
//! The bash pipeline writes summary tables; the Nextflow report gets the
//! VCFs instead, so each section reads the table when there is one and
//! counts the VCF's records otherwise.

use super::acmg::{self, ClinicalVcf};
use super::model::obj;
use super::phase::Context;
use super::text::{self, cell, digits};
use crate::secondary_findings::{VcfGenes, hides, hides_position, listed_phenotype};
use indexmap::IndexMap;
use og_bam::codon;
use og_bam::comphet::PROVENANCE_COLUMN;
use pycompat::csv::DictRow;
use pycompat::json::Value;
use std::collections::{BTreeMap, BTreeSet};

/// The trans pairs the report lists by name; the rest are counted.
pub const COMPHET_TRANS_SHOWN: usize = 20;

/// The codons with several SNVs the report lists; the rest are counted. A stop
/// gained or lost is listed past this number too.
pub const SAME_CODON_SHOWN: usize = 20;

fn rows_or_note(path: &str) -> Result<Vec<DictRow>, String> {
    text::rows(path).map_err(|e| e.note())
}

fn visible_rows(path: &str, gene_columns: &[&str], hide: bool) -> Result<Vec<DictRow>, String> {
    let mut rows = rows_or_note(path)?;
    if hide {
        rows.retain(|row| {
            !gene_columns
                .iter()
                .any(|key| cell(row, key).is_some_and(hides))
        });
    }
    Ok(rows)
}

fn int(n: usize) -> Value {
    Value::Int(n as i128)
}

/// The data of the clinical section.
#[derive(Debug, Clone, PartialEq)]
pub struct Clinical(pub Value);

impl Clinical {
    /// `sec_clinical`: `table` is step 23's summary table, `vcf` the
    /// clinical VCF read once (both full paths).
    pub fn read(
        table: Option<&str>,
        vcf: Option<&Result<ClinicalVcf, String>>,
        tier: Option<&acmg::Inputs>,
    ) -> Result<Clinical, String> {
        Self::read_with_context(table, vcf, tier, &Context::default())
    }

    pub(super) fn read_with_context(
        table: Option<&str>,
        vcf: Option<&Result<ClinicalVcf, String>>,
        tier: Option<&acmg::Inputs>,
        context: &Context,
    ) -> Result<Self, String> {
        let Some(table) = table else {
            // The Nextflow report: the record count only (one record per
            // variant, as in the table).
            let v = match vcf {
                Some(Ok(v)) => v,
                Some(Err(e)) => return Err(e.clone()),
                None => return Ok(Clinical(Value::Null)),
            };
            let mut data = IndexMap::from([("variants".to_owned(), int(v.records))]);
            if let Some(tier) = tier {
                data.insert("acmg_sf".into(), acmg::acmg_sf_with_context(tier, context)?);
            }
            return Ok(Clinical(Value::Object(data)));
        };
        let rows = visible_rows(table, &["GENE"], tier.is_none())?;
        let mut by: IndexMap<String, usize> = IndexMap::new();
        for r in &rows {
            let k = cell(r, "IMPACT").filter(|v| !v.is_empty()).unwrap_or(".");
            *by.entry(k.to_owned()).or_default() += 1;
        }
        let genes: BTreeSet<&str> = rows
            .iter()
            .filter_map(|r| cell(r, "GENE"))
            .filter(|g| !matches!(*g, "" | "."))
            .collect();
        let mut m: IndexMap<String, Value> = IndexMap::new();
        m.insert("variants".into(), int(rows.len()));
        m.insert(
            "by_impact".into(),
            Value::Object(by.into_iter().map(|(k, v)| (k, int(v))).collect()),
        );
        m.insert("genes".into(), int(genes.len()));
        if let Some(tier) = tier {
            m.insert("acmg_sf".into(), acmg::acmg_sf_with_context(tier, context)?);
        }
        // Step 23's tier and call check columns; an older table has neither.
        if let Some(r) = rows.first() {
            if r.get("FREQ_TIER").is_some() {
                let n = rows
                    .iter()
                    .filter(|r| cell(r, "FREQ_TIER") == Some("unknown"))
                    .count();
                m.insert("frequency_unknown".into(), int(n));
            }
            if r.get("CALL_CHECK").is_some() {
                let count = |check: &str| {
                    rows.iter()
                        .filter(|r| cell(r, "CALL_CHECK") == Some(check))
                        .count()
                };
                m.insert("weak_calls".into(), int(count("weak")));
                // A call with no GQ, DP or AD (an array or a GT-only VCF)
                // was never checked: it is no weak call, and no sound one.
                let unverified = count("unknown");
                if unverified > 0 {
                    m.insert("unverified_calls".into(), int(unverified));
                }
            }
        }
        Ok(Clinical(Value::Object(m)))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}

/// The data of the slivar section.
#[derive(Debug, Clone, PartialEq)]
pub struct Slivar(pub Value);

impl Slivar {
    /// `sec_slivar` with step 31's summary table (`table`) or, for the
    /// Nextflow report, its prioritized VCF (`vcf`); full paths.
    pub fn read(
        table: Option<&str>,
        vcf: Option<&str>,
        s: &str,
        hide: bool,
    ) -> Result<Slivar, String> {
        Self::read_with_index(table, vcf, s, hide, &super::scan::FolderIndex::default())
    }

    pub(super) fn read_with_index(
        table: Option<&str>,
        vcf: Option<&str>,
        s: &str,
        hide: bool,
        index: &super::scan::FolderIndex,
    ) -> Result<Slivar, String> {
        let mut m: IndexMap<String, Value> = IndexMap::new();
        let Some(p) = table else {
            let Some(v) = vcf else {
                return Ok(Slivar(Value::Null));
            };
            let mut n = 0;
            let mut genes = VcfGenes::default();
            text::each_line(v, |l| {
                let hidden = hide && genes.hides(l);
                n += usize::from(!l.starts_with('#') && !hidden);
            })
            .map_err(|e| e.unreadable(v))?;
            m.insert("prioritized".into(), int(n));
            comphet_phase(
                &crate::join(text::dirname(v), &format!("{s}_compound_het_pairs.tsv")),
                s,
                &mut m,
                hide,
                index,
            )?;
            let codons = crate::join(text::dirname(v), &format!("{s}_same_codon.tsv"));
            same_codon(&codons, s, &mut m, hide, index)?;
            return Ok(Slivar(Value::Object(m)));
        };
        let rows = visible_rows(p, &["SYMBOL", "GENE"], hide)?;
        m.insert("prioritized".into(), int(rows.len()));
        // Step 31's frequency tier: prioritized for the compound-het search, not counted as rare.
        if rows.first().is_some_and(|r| r.get("FREQ_TIER").is_some()) {
            let n = rows
                .iter()
                .filter(|r| cell(r, "FREQ_TIER") == Some("unknown"))
                .count();
            m.insert("frequency_unknown".into(), int(n));
        }
        let dir = text::dirname(p);
        let ch = crate::join(dir, &format!("{s}_compound_hets.tsv"));
        if index.is_file(&ch) {
            let c = visible_rows(&ch, &["GENE"], hide)?;
            let genes: std::collections::HashSet<&str> = c
                .iter()
                .filter_map(|r| cell(r, "GENE"))
                .filter(|g| !g.is_empty())
                .collect();
            m.insert("compound_het_variants".into(), int(c.len()));
            m.insert("compound_het_genes".into(), int(genes.len()));
        }
        comphet_phase(
            &crate::join(dir, &format!("{s}_compound_het_pairs.tsv")),
            s,
            &mut m,
            hide,
            index,
        )?;
        let codons = crate::join(dir, &format!("{s}_same_codon.tsv"));
        same_codon(&codons, s, &mut m, hide, index)?;
        Ok(Slivar(Value::Object(m)))
    }

    pub fn to_json(&self) -> Value {
        self.0.clone()
    }
}

/// Step 31's pairs table: the pairs by phase from the reads, and the trans
/// ones (both copies of the gene hit) by name. A run from before the table
/// adds none of these keys.
fn comphet_phase(
    path: &str,
    sample: &str,
    m: &mut IndexMap<String, Value>,
    hide: bool,
    index: &super::scan::FolderIndex,
) -> Result<(), String> {
    if !index.is_file(path) {
        return Ok(());
    }
    let rows = visible_rows(path, &["GENE"], hide)?;
    let has_current_reads = |row: &DictRow| cell(row, PROVENANCE_COLUMN) == Some(sample);
    let is_phase = |row: &DictRow, phase| {
        if has_current_reads(row) {
            cell(row, "PHASE") == Some(phase)
        } else {
            phase == "unknown"
        }
    };
    let phase = obj(["trans", "cis", "unknown"]
        .map(|k| (k, int(rows.iter().filter(|r| is_phase(r, k)).count()))));
    let py = |r: &DictRow, k: &str| cell(r, k).unwrap_or("None").to_owned();
    let n = |r: &DictRow, k: &str| digits(cell(r, k)).unwrap_or(0);
    let trans: Vec<Value> = rows
        .iter()
        .filter(|r| is_phase(r, "trans"))
        .take(COMPHET_TRANS_SHOWN)
        .map(|r| {
            let gene = match r.get("GENE") {
                None => Value::Str(String::new()),
                Some(v) => v.map_or(Value::Null, |g| Value::Str(g.to_owned())),
            };
            obj([
                ("gene", gene),
                (
                    "variants",
                    Value::Str(format!(
                        "{}:{} {}>{} + {}:{} {}>{}",
                        py(r, "CHROM"),
                        py(r, "POS_1"),
                        py(r, "REF_1"),
                        py(r, "ALT_1"),
                        py(r, "CHROM"),
                        py(r, "POS_2"),
                        py(r, "REF_2"),
                        py(r, "ALT_2")
                    )),
                ),
                (
                    "reads",
                    Value::Str(format!(
                        "{} of {}",
                        py(r, "TRANS_READS"),
                        n(r, "TRANS_READS") + n(r, "CIS_READS")
                    )),
                ),
            ])
        })
        .collect();
    m.insert("compound_het_pairs".into(), int(rows.len()));
    m.insert("compound_het_phase".into(), phase);
    m.insert("compound_het_trans".into(), Value::Array(trans));
    Ok(())
}

/// The order of the effects `og comphet codons` names, the ones a report must
/// not miss first; `None` for a codon that reads as VEP says.
fn effect_order(effect: &str) -> Option<usize> {
    [
        "stop_gained",
        "stop_lost",
        "stop_removed",
        "stop_loss_removed",
        "other_amino_acid",
        "amino_acid_restored",
    ]
    .iter()
    .position(|e| *e == effect)
}

/// One checked row of step 31's same-codon table.
struct CodonRow<'a> {
    /// The cells of [`codon::COLUMNS`], then the sample.
    cells: Vec<&'a str>,
    /// The contig of the codon.
    contig: &'a str,
    /// The position of each SNV.
    places: Vec<u64>,
}

impl<'a> CodonRow<'a> {
    /// The cells of a line, or what is wrong with it.
    fn new(line: &'a str) -> Result<CodonRow<'a>, &'static str> {
        let cells: Vec<&str> = line.split('\t').collect();
        if cells.len() != codon::COLUMNS.len() + 1 {
            return Err("another number of cells than the header");
        }
        let mut row = CodonRow {
            cells,
            contig: "",
            places: Vec::new(),
        };
        // They are shown as they are, so they may hold a name and no more.
        let name = |cell: &str| cell.bytes().all(|b| b.is_ascii_graphic());
        let (gene, transcript) = (row.get("GENE"), row.get("TRANSCRIPT"));
        if !name(gene) || !name(transcript) || matches!(transcript, "" | "." | "-") {
            return Err("no gene or transcript");
        }
        let effect = row.get("EFFECT");
        let known = match (row.get("PHASE"), row.get("COPIES")) {
            ("cis", "one" | "every") | ("unknown", ".") => {
                effect == "as_alone" || effect_order(effect).is_some()
            }
            // On two copies there is no shared codon.
            ("trans", ".") => effect == "as_alone",
            _ => false,
        };
        if !known {
            return Err("an unknown effect, phase or number of copies");
        }
        if !matches!(row.get("FREQ_TIER"), "rare" | "common" | "unknown" | "none") {
            return Err("an unknown frequency tier");
        }
        let at = row.get("PROTEIN_POSITION");
        let alone: Vec<&str> = row.get("PROTEIN_ALONE").split(" + ").collect();
        // Only SNVs that share no copy, or that no two copies can hold, give
        // no codon.
        let together = match row.get("PROTEIN_TOGETHER") {
            "." if row.get("PHASE") != "cis" && effect == "as_alone" => false,
            protein if protein_change(protein, at) => true,
            _ => return Err("no protein change of its codon"),
        };
        if positive(at).is_none() || !alone.iter().all(|p| protein_change(p, at)) {
            return Err("no protein change of its codon");
        }
        (row.contig, row.places) = codon_places(row.get("VARIANTS"), together)
            .filter(|(_, places)| places.len() == alone.len())
            .ok_or("no list of variants of one codon")?;
        Ok(row)
    }

    fn get(&self, column: &str) -> &'a str {
        let i = codon::COLUMNS.iter().position(|c| *c == column);
        self.cells[i.expect("a column of the table")]
    }

    fn sample(&self) -> &'a str {
        self.cells[codon::COLUMNS.len()]
    }

    fn variants(&self) -> impl Iterator<Item = &'a str> + use<'a> {
        self.get("VARIANTS").split(" + ")
    }

    /// Which codon it is: a codon can have several rows.
    fn codon(&self) -> [&'a str; 4] {
        let [gene, transcript, at] =
            ["GENE", "TRANSCRIPT", "PROTEIN_POSITION"].map(|c| self.get(c));
        [self.contig, gene, transcript, at]
    }

    fn hidden(&self) -> bool {
        hides(self.get("GENE")) || self.places.iter().any(|p| hides_position(self.contig, *p))
    }
}

/// A whole number from 1, in digits alone, as og writes one.
fn positive(text: &str) -> Option<u64> {
    let plain = !text.starts_with('0') && text.bytes().all(|b| b.is_ascii_digit());
    plain.then(|| text.parse().ok())?
}

/// Whether `text` is a protein change at `at`: `p.Arg141Ter` or `p.Arg141=`.
fn protein_change(text: &str, at: &str) -> bool {
    let amino_acid = |s: &str| {
        let b = s.as_bytes();
        b.len() == 3 && b[0].is_ascii_uppercase() && b[1..].iter().all(u8::is_ascii_lowercase)
    };
    text.strip_prefix("p.")
        .and_then(|s| s.split_at_checked(3))
        .filter(|(from, _)| amino_acid(from))
        .and_then(|(_, rest)| rest.strip_prefix(at))
        .is_some_and(|to| to == "=" || amino_acid(to))
}

/// The contig and the positions of `chr1:101 C>T + chr1:103 T>A`: two or more
/// different SNVs of one contig, and when they stand `together` in one codon,
/// at most three and each of another base. `None` for anything else.
fn codon_places(variants: &str, together: bool) -> Option<(&str, Vec<u64>)> {
    let base = |b: &str| matches!(b, "A" | "C" | "G" | "T");
    let mut contig = "";
    let mut seen: Vec<(u64, &str, &str)> = Vec::new();
    for v in variants.split(" + ") {
        let (place, change) = v.split_once(' ')?;
        let (chrom, pos) = place.split_once(':')?;
        let (r, a) = change.split_once('>')?;
        let pos = positive(pos)?;
        let name = !chrom.is_empty() && chrom.bytes().all(|b| b.is_ascii_graphic());
        if !name || !base(r) || !base(a) || r == a || (!contig.is_empty() && chrom != contig) {
            return None;
        }
        // Two changes of one position are of one base, and not the same.
        let clash = |s: &(u64, &str, &str)| s.0 == pos && (together || s.1 != r || s.2 == a);
        if seen.iter().any(clash) {
            return None;
        }
        contig = chrom;
        seen.push((pos, r, a));
    }
    let fits = seen.len() > 1 && (!together || seen.len() < 4);
    fits.then(|| (contig, seen.iter().map(|s| s.0).collect()))
}

/// The rows of the table, or why it says nothing: og's own reason, or what is
/// wrong with it. One bad row is enough, because a table that is not as og
/// writes it can hide a finding, or show one of a gene the user opted out of or
/// of another person. No text of a damaged file is in the answer.
fn codon_rows(lines: &[String]) -> Result<Vec<CodonRow<'_>>, String> {
    let damaged = |what: &str| format!("damaged table: {what}");
    let mut lines = lines.iter().map(String::as_str).enumerate();
    let mut next = || lines.next().map_or("", |(_, line)| line);
    let first = next();
    let why = first.strip_prefix(codon::UNAVAILABLE);
    if why.is_some_and(|why| !og_vcf::codon::is_reason(why)) {
        return Err(damaged("an unknown reason for no result"));
    }
    let header = if why.is_some() { next() } else { first };
    if header != codon::header() {
        return Err(damaged("not the columns og writes"));
    }
    if let Some(why) = why {
        return Err(match lines.next() {
            None => why.to_owned(),
            Some(_) => damaged("rows after a reason for no result"),
        });
    }
    lines
        .map(|(n, line)| {
            CodonRow::new(line).map_err(|what| damaged(&format!("line {} has {what}", n + 1)))
        })
        .collect()
}

/// Step 31's table of the codons with two or more SNVs: how many read
/// differently on one copy than VEP says of each SNV, how many more would if
/// their unknown phase were cis, and the ways to read them. A row of another
/// sample is never this sample's. A run from before the table adds none of
/// these keys; a table that says nothing adds the reason alone.
fn same_codon(
    path: &str,
    sample: &str,
    m: &mut IndexMap<String, Value>,
    hide: bool,
    index: &super::scan::FolderIndex,
) -> Result<(), String> {
    if !index.is_file(path) {
        return Ok(());
    }
    let lines = text::lines(path).map_err(|e| e.note())?;
    let own = codon_rows(&lines).and_then(|mut rows| {
        let all = rows.len();
        rows.retain(|r| r.sample() == sample);
        if rows.is_empty() && all > 0 {
            return Err("the table is of another sample".to_owned());
        }
        Ok(rows)
    });
    let mut rows = match own {
        Ok(rows) => rows,
        Err(why) => {
            m.insert("same_codon".into(), obj([("unavailable", Value::Str(why))]));
            return Ok(());
        }
    };
    // Every change of each codon: a row can be a way to read some of them.
    let mut changes: BTreeMap<_, BTreeSet<&str>> = BTreeMap::new();
    for r in &rows {
        changes.entry(r.codon()).or_default().extend(r.variants());
    }
    if hide {
        rows.retain(|r| !r.hidden());
    }
    let mut differ: Vec<(bool, usize, &CodonRow)> = rows
        .iter()
        .filter_map(|r| Some((r.get("PHASE") != "cis", effect_order(r.get("EFFECT"))?, r)))
        .collect();
    let codons = |open: bool| -> BTreeSet<_> {
        let of = differ.iter().filter(|(o, ..)| *o == open);
        of.map(|(.., r)| r.codon()).collect()
    };
    let (certain, open) = (codons(false), codons(true));
    let all: BTreeSet<_> = rows.iter().map(CodonRow::codon).collect();
    m.insert(
        "same_codon".into(),
        obj([
            ("codons", int(all.len())),
            ("changed", int(certain.len())),
            ("changed_if_cis", int(open.difference(&certain).count())),
        ]),
    );
    // The frequency of the rarest SNV is only the most the codon can have, so
    // it never hides a stop gained or lost.
    let is_stop = |effect: usize| effect < 2;
    let all = differ.len();
    differ.retain(|(_, effect, r)| is_stop(*effect) || r.get("FREQ_TIER") != "common");
    m.insert("same_codon_common".into(), int(all - differ.len()));
    // Stable: rows of one phase and effect stay in the order of the genome.
    differ.sort_by_key(|(open, effect, _)| (*open, *effect));
    let all = differ.len();
    let shown: Vec<Value> = differ
        .iter()
        .enumerate()
        .filter(|(i, (_, effect, _))| *i < SAME_CODON_SHOWN || is_stop(*effect))
        .map(|(_, (.., r))| {
            let of = |k: &str| Value::Str(r.get(k).to_owned());
            // The phase right after the effect: a reader that takes the first
            // cells of a row must not take the effect for a fact without it.
            let mut row = IndexMap::from([
                ("gene", of("GENE")),
                ("transcript", of("TRANSCRIPT")),
                ("protein", of("PROTEIN_TOGETHER")),
                ("effect", of("EFFECT")),
                ("phase", of("PHASE")),
                ("alone", of("PROTEIN_ALONE")),
                ("variants", of("VARIANTS")),
                ("copies", of("COPIES")),
                ("frequency", of("FREQ_TIER")),
            ]);
            if !hide && listed_phenotype(r.get("GENE")).is_some() {
                row.insert("acmg_sf", Value::Bool(true));
            }
            let others = changes[&r.codon()].len() - r.places.len();
            if others > 0 {
                row.insert("other_changes", int(others));
            }
            obj(row)
        })
        .collect();
    m.insert("same_codon_more".into(), int(all - shown.len()));
    m.insert("same_codon_shown".into(), Value::Array(shown));
    Ok(())
}
