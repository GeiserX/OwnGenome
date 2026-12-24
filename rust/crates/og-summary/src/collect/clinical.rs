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
use og_bam::codon::UNAVAILABLE;
use og_bam::comphet::PROVENANCE_COLUMN;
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

/// The columns of step 31's same-codon table the summary reads.
const CODON_COLUMNS: [&str; 10] = [
    "GENE",
    "TRANSCRIPT",
    "PROTEIN_POSITION",
    "VARIANTS",
    "PROTEIN_ALONE",
    "PROTEIN_TOGETHER",
    "EFFECT",
    "COPIES",
    "PHASE",
    "FREQ_TIER",
];

/// One checked row of that table.
struct CodonRow<'a> {
    /// The cells of [`CODON_COLUMNS`].
    cells: [&'a str; CODON_COLUMNS.len()],
    /// The sample the row names, `None` in a table without that column.
    sample: Option<&'a str>,
    /// The contig and position of each SNV.
    loci: Vec<(&'a str, u64)>,
}

impl<'a> CodonRow<'a> {
    fn get(&self, column: &str) -> &'a str {
        let i = CODON_COLUMNS.iter().position(|c| *c == column);
        self.cells[i.expect("a column of the table")]
    }

    /// The phase, which holds only for the reads of the sample itself.
    fn phase(&self) -> &'a str {
        if self.sample.is_some() {
            self.get("PHASE")
        } else {
            "unknown"
        }
    }

    /// Where the codon is: a codon can have several rows.
    fn codon(&self) -> (&'a str, &'a str) {
        (self.get("TRANSCRIPT"), self.get("PROTEIN_POSITION"))
    }

    fn hidden(&self) -> bool {
        hides(self.get("GENE")) || self.loci.iter().any(|(c, p)| hides_position(c, *p))
    }
}

/// `chr1:101 C>T + chr1:103 T>A` as places; `None` for anything else.
fn codon_loci(variants: &str) -> Option<Vec<(&str, u64)>> {
    let base = |b: &str| matches!(b, "A" | "C" | "G" | "T");
    let loci: Vec<_> = variants
        .split(" + ")
        .map(|v| {
            let (place, change) = v.split_once(' ')?;
            let (chrom, pos) = place.rsplit_once(':')?;
            let (r, a) = change.split_once('>')?;
            let pos = pos.parse().ok().filter(|&p: &u64| p > 0)?;
            (!chrom.is_empty() && base(r) && base(a)).then_some((chrom, pos))
        })
        .collect::<Option<_>>()?;
    (loci.len() > 1).then_some(loci)
}

/// The rows of the table, or why it says nothing: og's own reason, or what is
/// wrong with it. One bad row is enough, because a table that is not as og
/// writes it can hide a finding, or show one of a gene the user opted out of.
fn codon_rows(lines: &[String]) -> Result<Vec<CodonRow<'_>>, String> {
    let mut lines = lines.iter().map(String::as_str);
    let header = lines.next().unwrap_or("");
    if let Some(why) = header.strip_prefix(UNAVAILABLE) {
        return Err(why.to_owned());
    }
    let header: Vec<&str> = header.split('\t').collect();
    let find = |name: &str| {
        let mut at = (0..header.len()).filter(|&i| header[i] == name);
        at.next().filter(|_| at.next().is_none())
    };
    let mut at = [0; CODON_COLUMNS.len()];
    for (i, name) in CODON_COLUMNS.iter().enumerate() {
        at[i] = find(name).ok_or_else(|| format!("damaged table: no single {name} column"))?;
    }
    let sample = find(PROVENANCE_COLUMN);
    if sample.is_none() && header.contains(&PROVENANCE_COLUMN) {
        return Err(format!("damaged table: two {PROVENANCE_COLUMN} columns"));
    }
    let mut out = Vec::new();
    for (n, line) in lines.enumerate() {
        let row: Vec<&str> = line.split('\t').collect();
        let bad = |what: &str| format!("damaged table: line {} has {what}", n + 2);
        if row.len() != header.len() {
            return Err(bad("another number of cells than the header"));
        }
        let row = CodonRow {
            cells: at.map(|i| row[i]),
            sample: sample.map(|i| row[i]),
            loci: codon_loci(row[at[3]]).ok_or_else(|| bad("no list of variants"))?,
        };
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
            return Err(bad("an unknown effect, phase or number of copies"));
        }
        if !matches!(row.get("FREQ_TIER"), "rare" | "common" | "unknown" | "none") {
            return Err(bad("an unknown frequency tier"));
        }
        let place = row.get("PROTEIN_POSITION").parse::<u64>();
        if row.get("TRANSCRIPT").is_empty() || !place.is_ok_and(|p| p > 0) {
            return Err(bad("no codon"));
        }
        out.push(row);
    }
    Ok(out)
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
        rows.retain(|r| r.sample.is_none_or(|s| s == sample));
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
    if hide {
        rows.retain(|r| !r.hidden());
    }
    let mut differ: Vec<(bool, usize, &CodonRow)> = rows
        .iter()
        .filter_map(|r| Some((r.phase() != "cis", effect_order(r.get("EFFECT"))?, r)))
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
                ("phase", Value::Str(r.phase().to_owned())),
                ("alone", of("PROTEIN_ALONE")),
                ("variants", of("VARIANTS")),
                ("copies", of("COPIES")),
                ("frequency", of("FREQ_TIER")),
            ]);
            if !hide && listed_phenotype(r.get("GENE")).is_some() {
                row.insert("acmg_sf", Value::Bool(true));
            }
            obj(row)
        })
        .collect();
    m.insert("same_codon_more".into(), int(all - shown.len()));
    m.insert("same_codon_shown".into(), Value::Array(shown));
    Ok(())
}
