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
use crate::secondary_findings::{VcfGenes, hides, hides_position, hides_table_row};
use indexmap::IndexMap;
use og_bam::comphet::PROVENANCE_COLUMN;
use og_steps::sv::chrom_key;
use og_vcf::codon::{CodonRow, Effect, Status, Table, parse_table};
use pycompat::csv::DictRow;
use pycompat::json::Value;
use std::collections::BTreeSet;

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
            // The table of pairs gives two places.
            ![("POS", "REF"), ("POS_1", "REF_1"), ("POS_2", "REF_2")]
                .into_iter()
                .any(|(pos, reference)| {
                    hides_table_row(row, gene_columns, ("CHROM", pos, reference))
                })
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
            text::each_vcf_line(v, |l| {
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

/// Display order of conditional effects: stop changes first, then amino-acid
/// changes; `None` for `as_alone`.
fn effect_order(effect: Effect) -> Option<usize> {
    match effect {
        Effect::StopGained => Some(0),
        Effect::StopLost => Some(1),
        Effect::StopRemoved => Some(2),
        Effect::StopLossRemoved => Some(3),
        Effect::OtherAminoAcid => Some(4),
        Effect::AminoAcidRestored => Some(5),
        Effect::AsAlone => None,
    }
}

/// Canonical codon identity across gene synonyms and contig spelling.
fn codon_place(r: &CodonRow) -> (String, String, u64) {
    (
        chrom_key(r.chrom()).to_ascii_uppercase(),
        r.transcript.clone(),
        r.codon_pos,
    )
}

/// Whether any gene name or variant position (including an excluded third SNV)
/// belongs to a secondary-finding gene or non-nuclear contig withheld by
/// `hides_position`.
fn row_hidden(r: &CodonRow) -> bool {
    hides(&r.gene)
        || r.variants.iter().any(|v| hides_position(&v.chrom, v.pos))
        || r.excluded_in_codon
            .as_ref()
            .is_some_and(|ex| hides_position(&ex.variant.chrom, ex.variant.pos))
}

/// Step 31's same-codon table (`slivar/<sample>_same_codon.tsv`).
/// When the file is absent, adds no `same_codon` key (keeping pre-feature
/// `report-summary` goldens intact); `og-render` and `og-live` show the
/// missing-table message unconditionally when a step 31 result exists.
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
    let lines = match index.open(path) {
        Ok(file) => match og_io::reader(file)
            .map_err(|e| text::ReadError::Os(e.to_string()))
            .and_then(text::lines_from)
        {
            Ok(lines) => lines,
            Err(_) => {
                m.insert(
                    "same_codon".into(),
                    obj([("unavailable", Value::Str("unreadable table".to_owned()))]),
                );
                return Ok(());
            }
        },
        Err(err) => {
            let why = if err.contains("outside the sample folder") {
                "outside the sample folder"
            } else {
                "unreadable table"
            };
            m.insert(
                "same_codon".into(),
                obj([("unavailable", Value::Str(why.to_owned()))]),
            );
            return Ok(());
        }
    };
    let mut rows = match parse_table(&lines) {
        Ok(Table::Unavailable(why)) => {
            m.insert("same_codon".into(), obj([("unavailable", Value::Str(why))]));
            return Ok(());
        }
        Err(why) => {
            m.insert(
                "same_codon".into(),
                obj([("unavailable", Value::Str(format!("damaged table: {why}")))]),
            );
            return Ok(());
        }
        Ok(Table::Rows(mut rows)) => {
            let total = rows.len();
            rows.retain(|r| r.sample == sample);
            if rows.is_empty() && total > 0 {
                m.insert(
                    "same_codon".into(),
                    obj([(
                        "unavailable",
                        Value::Str("the table is of another sample".to_owned()),
                    )]),
                );
                return Ok(());
            }
            rows
        }
    };
    if hide {
        let withheld: BTreeSet<_> = rows
            .iter()
            .filter(|r| row_hidden(r))
            .map(codon_place)
            .collect();
        rows.retain(|r| !withheld.contains(&codon_place(r)));
    }
    fn codon_key(r: &CodonRow) -> (&str, &str, &str, u64) {
        (
            r.chrom(),
            r.gene.as_str(),
            r.transcript.as_str(),
            r.codon_pos,
        )
    }
    let all_codons: BTreeSet<_> = rows.iter().map(codon_key).collect();
    let not_read_codons: BTreeSet<_> = rows
        .iter()
        .filter(|r| r.status == Status::NotRead)
        .map(codon_key)
        .collect();
    let mut eligible: Vec<(usize, &CodonRow)> = rows
        .iter()
        .filter(|r| r.status == Status::Conditional)
        .filter_map(|r| Some((effect_order(r.effect?)?, r)))
        .collect();
    // Common-only filter: omit eligible rows whose changes are all common alone,
    // except rows involving a stop change (stop_gained, stop_lost, stop_removed, stop_loss_removed).
    let involves_stop = |ord: usize| ord < 4;
    let before_common = eligible.len();
    eligible.retain(|(ord, r)| involves_stop(*ord) || r.freq_tier != "common");
    let common_omitted = before_common - eligible.len();
    // Stable sort by effect priority.
    eligible.sort_by_key(|(ord, _)| *ord);
    // Display cap of 20 rows, plus any stop_gained (0) or stop_lost (1) past the cap.
    let stop_gain_or_loss = |ord: usize| ord < 2;
    let total_eligible = eligible.len();
    let shown: Vec<Value> = eligible
        .iter()
        .enumerate()
        .filter(|(i, (ord, _))| *i < SAME_CODON_SHOWN || stop_gain_or_loss(*ord))
        .map(|(_, (_, r))| {
            let mut row = IndexMap::from([
                ("gene", Value::Str(r.gene.clone())),
                ("transcript", Value::Str(r.transcript.clone())),
                ("codon_pos", Value::Str(r.codon_pos.to_string())),
                ("reading", Value::Str(r.reading.clone())),
                ("phase_words", Value::Str(r.caller_phase_sentences())),
                ("genotypes", Value::Str(r.genotypes_text())),
                ("reads", Value::Str(r.read_display())),
                ("variants", Value::Str(r.variants_text())),
            ]);
            if let Some(ex) = &r.excluded_in_codon {
                row.insert("excluded", Value::Str(ex.format()));
            }
            if r.in_file_note != "." {
                row.insert("in_file_note", Value::Str(r.in_file_note.clone()));
            }
            obj(row)
        })
        .collect();
    m.insert(
        "same_codon".into(),
        obj([
            ("codons", int(all_codons.len())),
            ("shown", int(shown.len())),
            ("not_read", int(not_read_codons.len())),
        ]),
    );
    m.insert("same_codon_common".into(), int(common_omitted));
    m.insert("same_codon_more".into(), int(total_eligible - shown.len()));
    m.insert("same_codon_shown".into(), Value::Array(shown));
    Ok(())
}
