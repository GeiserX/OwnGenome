//! The ClinVar screen (step 06): each P/LP hit with its review stars, its
//! call quality against step 06's floor, gnomAD AF and rsIDs from step 13's
//! VEP output, and the cDNA read check, the cDNA scan and the always-report
//! deep intronic sites when step 06 wrote them. The conflicting records some
//! labs call pathogenic (step 06's `<s>_clinvar_conflicting.tsv`) go under
//! `conflicting`, apart from the hits: no count, tier or other section reads
//! them, and the key is there only when step 06 wrote the table.
//!
//! The hits VCF is small and three sections read it (this one, the ACMG
//! tier of the clinical section and the carrier list), so it is read once
//! ([`HitsVcf`]) and each section parses the rows it needs.

use super::cdna_check::{Cdna, CdnaCheck};
use super::genes;
use super::model::{obj, opt_s};
use super::text::{self, ReadError, digits, format_map, gt_of, info_map, py_max};
use indexmap::IndexMap;
pub use og_clinvar::array_source;
use og_clinvar::hap::unphased_by_psl;
use og_clinvar::text::info_flag;
use og_clinvar::{
    ReviewStatus, SHARED_COPY, combined_note, phase_unresolved, record_doubt, unverified_call,
    zygosity,
};
pub use og_clinvar::{
    linked_note_where, neighbour_fact_note, neighbour_note_beyond, neighbour_note_for_gene,
    neighbour_note_scoped, neighbour_note_where, neighbour_plain_sentence, part_doubt_where,
};
use pycompat::json::Value;
use std::collections::HashMap;

/// gnomAD AF above which a P/LP hit is marked common.
pub const COMMON_AF: f64 = 0.01;

/// Step 06's call floor: a hit whose GQ or DP is below it is low confidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Floor {
    pub gq: i128,
    pub dp: i128,
}

impl Default for Floor {
    fn default() -> Self {
        Floor { gq: 30, dp: 10 }
    }
}

impl Floor {
    fn to_json(self) -> Value {
        obj([("GQ", Value::Int(self.gq)), ("DP", Value::Int(self.dp))])
    }
}

/// `(GQ|DP)=(\d+)` over a header line: every match, the last one wins.
pub fn floor_values(line: &str, word_start: bool, floor: &mut Floor) {
    let b = line.as_bytes();
    for key in ["GQ=", "DP="] {
        let mut from = 0;
        while let Some(i) = line[from..].find(key).map(|i| i + from) {
            from = i + 1;
            if word_start && i > 0 && (b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_') {
                continue;
            }
            let rest = &line[i + 3..];
            let n = rest.bytes().take_while(u8::is_ascii_digit).count();
            if n > 0
                && let Ok(v) = crate::int(&rest[..n])
            {
                // Python takes the matches in text order; with one key per
                // pass, the last of each key is the one that stays.
                if key == "GQ=" {
                    floor.gq = v;
                } else {
                    floor.dp = v;
                }
            }
        }
    }
}

/// A variant as `(chrom, pos, ref, alt)`.
pub type VarKey = (String, i128, String, String);
/// The hits VCF's call floor and data lines.
pub type HitRecords = (Floor, Vec<Vec<String>>);

// Carry a file-level array declaration with the parsed hits. This internal
// token keeps HitRecords and all published VCF/TSV fields compatible.
const ARRAY_ROW: &str = "PGP_OWNGENOME_ARRAY";
// Marks a record whose allele step 06's cDNA read check flagged, on the
// copy of the hits the ACMG and carrier collectors read.
const CDNA_ROW: &str = "PGP_OWNGENOME_CDNA_FLAGGED";
// The state of the same check for every record of that copy: `clear`,
// `flagged`, or `not_checked` and why.
const CDNA_STATE: &str = "PGP_OWNGENOME_CDNA_STATE";

/// Drop our own marks from a record read from a file. No step writes them:
/// one that is there came with the user's VCF, and says nothing about its
/// reads or its source.
fn drop_own_marks(info: &mut String) {
    let ours = |item: &&str| {
        matches!(
            item.split('=').next(),
            Some(ARRAY_ROW | CDNA_ROW | CDNA_STATE)
        )
    };
    if info.split(';').any(|item| ours(&item)) {
        let kept: Vec<&str> = info.split(';').filter(|item| !ours(item)).collect();
        *info = if kept.is_empty() {
            ".".to_owned()
        } else {
            kept.join(";")
        };
    }
}

/// Why a call the cDNA read check flagged is held for review.
pub const CDNA_REVIEW: &str = "The cDNA read check flagged this allele as a possible artefact: at least 2 reads carry it, at least half of them are clipped at an exon edge, and at most 20% of the reference reads are, as spliced cDNA or a transgene gives. Confirm with clinical testing";

/// [`CDNA_REVIEW`] with the read counts of the check table, when it has
/// them all (`alt_clipped`, `alt_reads`, `ref_clipped`, `ref_reads`).
fn cdna_review(counts: &str) -> Option<String> {
    let n: Vec<i128> = counts.split(',').filter_map(|v| v.parse().ok()).collect();
    let [ac, a, rc, r] = n[..] else { return None };
    Some(format!(
        "The cDNA read check flagged this allele as a possible artefact: {ac} of the {a} reads \
         that carry it are clipped at an exon edge, and {rc} of the {r} reference reads are \
         (a flag needs at least 2 reads with the allele, at least half of them clipped, and at \
         most 20% of the reference reads clipped), as spliced cDNA or a transgene gives. \
         Confirm with clinical testing"
    ))
}

/// REASON for a held call, then the cDNA hold TEXT, which is a reason of its
/// own.
pub(super) fn with_cdna_reason(reason: &str, text: &str) -> String {
    format!(
        "{}. {text}",
        reason.trim_end_matches(". Confirm with clinical testing")
    )
}

/// ClinVar's variation id of the CFTR 5T allele, `NM_000492.3(CFTR):c.1210-12T[5]`.
pub const CFTR_5T_ID: &str = "242535";

/// What a CFTR 5T hit needs beside its ClinVar classification: its effect
/// depends on the TG repeat on the same copy and on the other copy
/// (ACMG CFTR technical standard, Deignan et al. 2020, PMID 32404922).
pub const CFTR_5T_NOTE: &str = "CFTR 5T (c.1210-12T[5]) is a variable-penetrance allele: its effect depends on the TG repeat on the same copy (TG12 or TG13 raise the risk, TG11 less) and on what the other copy carries. Step 09's CFTR TG and poly-T row says which TG sits on the 5T copy when it can be read; when that row is not sized, or its counts leave the pairing open, the TG on this copy is not known.";

/// The hits VCF, read once: its call floor and its data lines.
#[derive(Debug, Clone)]
pub struct HitsVcf {
    /// The path (full) and the path relative to the sample folder.
    pub path: String,
    pub rel: String,
    /// The floor and the records, or the note of a file that cannot be read.
    pub read: Result<HitRecords, String>,
}

impl HitsVcf {
    pub fn read(path: String, rel: String) -> HitsVcf {
        let mut rows = text::EvidenceRows::default();
        let mut hits = Self::read_with_rows(path, rel, &mut rows);
        if hits.read.is_ok()
            && let Some(reason) = rows.diagnostic()
        {
            hits.read = Err(format!("{}: {reason}", crate::basename(&hits.path)));
        }
        hits
    }

    pub(super) fn read_with_rows(
        path: String,
        rel: String,
        rows: &mut text::EvidenceRows,
    ) -> HitsVcf {
        use og_vcf::envelope::{self, Line};
        let mut floor = Floor::default();
        let mut array = false;
        let mut recs = Vec::new();
        let bad = |why: &str| format!("{}: {why}", crate::basename(&path));
        let read = envelope::read(&path, og_io::Utf8::Replace, bad, |line| {
            match line {
                Line::Metadata(l) => {
                    array |= array_source(l);
                    if l.starts_with("##PGP_CALL_FLOOR=") {
                        floor_values(l, false, &mut floor);
                    }
                }
                Line::Samples(samples) => {
                    if samples.len() != 1 {
                        return Err(bad("expected one sample in the ClinVar hits VCF"));
                    }
                }
                Line::Record { text: l, width, .. } => {
                    let Some(fields) = rows.row(text::vcf_fields(l).and_then(|fields| {
                        (fields.len() == width)
                            .then_some(fields)
                            .ok_or("wrong number of VCF fields")
                    })) else {
                        return Ok(());
                    };
                    let mut record: Vec<String> = fields.into_iter().map(str::to_owned).collect();
                    let info = &mut record[7];
                    drop_own_marks(info);
                    if array {
                        if info == "." {
                            info.clear();
                        } else if !info.is_empty() {
                            info.push(';');
                        }
                        info.push_str(ARRAY_ROW);
                    }
                    recs.push(record);
                }
            }
            Ok(())
        })
        .map(|()| (floor, recs));
        HitsVcf { path, rel, read }
    }
}

/// The `##fileDate` of the ClinVar file step 06 matched the sample against,
/// as step 06 stamps it in the hits VCF (`##PGP_CLINVAR_FILEDATE=`); none for
/// a hits VCF without the stamp (written before step 06 stamped it, or from a
/// ClinVar file without a `##fileDate`).
pub fn clinvar_file_date(path: &str) -> Option<String> {
    use std::io::BufRead;
    og_io::open(path)
        .ok()?
        .lines()
        .map_while(Result::ok)
        .take_while(|line| line.starts_with("##"))
        .find_map(|line| {
            line.strip_prefix("##PGP_CLINVAR_FILEDATE=")
                .map(str::trim)
                .filter(|d| !d.is_empty())
                .map(str::to_owned)
        })
}

/// Check source metadata without reading a whole sample VCF.
pub(super) fn has_array_header(path: &str) -> bool {
    use std::io::BufRead;
    let Ok(reader) = og_io::open(path) else {
        return false;
    };
    reader
        .lines()
        .map_while(Result::ok)
        .take_while(|line| line.starts_with("##"))
        .any(|line| array_source(&line))
}

/// One ClinVar hit as the summary collector reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    pub stars: u8,
    pub chrom: String,
    pub pos: i128,
    pub reference: String,
    pub alt: String,
    pub genotype: String,
    pub gene: String,
    pub significance: String,
    pub review_status: String,
    pub combined_allele: String,
    /// REF,ALT depths for a single allele, never pooled across alternatives.
    pub ad: Option<String>,
    /// Step 06's `PGP_NEIGHBOUR` in words ([`neighbour_note_for_gene`]): a called
    /// variant a few bases away that may share the hit's allele, so the
    /// single record's classification may not describe it. `None` when the
    /// hit has no such neighbour.
    pub neighbour: Option<String>,
    /// Raw `PGP_NEIGHBOUR` INFO value for per-gene filtering in carrier, ACMG and couple readers.
    pub neighbour_raw: Option<String>,
    pub dp: Option<i128>,
    pub gq: Option<i128>,
    pub low_confidence: bool,
    pub call_evidence: Option<&'static str>,
    /// Why the call is low confidence beside its GQ and DP: a failed
    /// FORMAT/FT or a skewed FORMAT/AD, its own or that of a part of a
    /// combined allele ([`record_doubt`]).
    pub call_doubt: Option<String>,
    /// A combined allele: step 06 put it together from separate calls, so it
    /// has no read count of its own.
    pub joined: bool,
    /// A combined allele no phase supports ([`phase_unresolved`]).
    pub phase_unresolved: bool,
    /// The cDNA hold of an allele step 06's cDNA read check flagged, with
    /// the check's read counts when it has them, on the copy of the hits the
    /// ACMG and carrier collectors read. It is kept whatever other reason
    /// holds the call (a missing GQ and DP, say); see [`Hit::evidence`].
    pub cdna_review: Option<String>,
    /// What the cDNA read check says of the hit, on that same copy. The rows
    /// of the ACMG and carrier cards carry it (`Hit::put_cdna_state`).
    pub cdna_state: Option<Cdna>,
    pub frequency: Option<Frequency>,
    pub cdna: Option<Value>,
    /// The conditions ClinVar names for the allele; `None` when the record
    /// carries neither `CLNDN` nor `CLNDISDB` (a hits VCF written before
    /// step 06 kept them, or a hand-built ClinVar file without them).
    pub conditions: Option<Vec<Condition>>,
    /// A note the allele needs beside its classification ([`CFTR_5T_NOTE`]).
    pub allele_note: Option<&'static str>,
}

/// Whether the condition labels ClinVar gives for an allele explicitly name
/// dominant or semidominant inheritance.
pub fn names_dominant_condition(condition: &str) -> bool {
    condition
        .split(|c: char| !c.is_ascii_alphanumeric())
        .any(|word| {
            word.eq_ignore_ascii_case("dominant") || word.eq_ignore_ascii_case("semidominant")
        })
}

/// One condition ClinVar names for an allele: its name (`CLNDN`, `_` read
/// as a space) and its database ids (`CLNDISDB`, such as `OMIM:171400` or
/// `MedGen:C0025269`), paired by their place in the `|` lists.
#[derive(Debug, Clone, PartialEq)]
pub struct Condition {
    pub name: String,
    pub ids: Vec<String>,
}

impl Condition {
    /// ClinVar's placeholders for a submission that names no condition.
    pub fn placeholder(&self) -> bool {
        matches!(
            self.name.to_ascii_lowercase().as_str(),
            "" | "not provided" | "not specified"
        )
    }
}

/// The conditions of one INFO field, `None` without `CLNDN` and `CLNDISDB`.
pub fn conditions(info: &HashMap<&str, &str>) -> Option<Vec<Condition>> {
    let (names, dbs) = (info.get("CLNDN"), info.get("CLNDISDB"));
    if names.is_none() && dbs.is_none() {
        return None;
    }
    let split = |v: Option<&&str>| -> Vec<String> {
        v.filter(|v| !v.is_empty() && **v != ".")
            .map(|v| v.split('|').map(str::to_owned).collect())
            .unwrap_or_default()
    };
    let (names, dbs) = (split(names), split(dbs));
    Some(
        (0..names.len().max(dbs.len()))
            .map(|i| Condition {
                name: names
                    .get(i)
                    .map(|n| n.replace('_', " ").trim().to_owned())
                    .filter(|n| n != ".")
                    .unwrap_or_default(),
                ids: dbs
                    .get(i)
                    .map(|d| {
                        d.split(',')
                            .map(str::trim)
                            .filter(|x| !x.is_empty() && *x != ".")
                            .map(str::to_owned)
                            .collect()
                    })
                    .unwrap_or_default(),
            })
            .collect(),
    )
}

/// The two summary fields of a hit's conditions: `clinvar_condition`, the
/// names ClinVar gives joined by " / " (its placeholders "not provided" and
/// "not specified" left out; null when no name is left), and
/// `clinvar_condition_ids`, the database ids of those conditions and of a
/// condition `CLNDISDB` gives ids for and `CLNDN` no name.
pub fn condition_fields(c: &[Condition]) -> [(&'static str, Value); 2] {
    let named: Vec<&Condition> = c.iter().filter(|x| !x.placeholder()).collect();
    let mut ids: Vec<Value> = Vec::new();
    let kept = c.iter().filter(|x| x.name.is_empty() || !x.placeholder());
    for id in kept.flat_map(|x| &x.ids) {
        let v = Value::Str(id.clone());
        if !ids.contains(&v) {
            ids.push(v);
        }
    }
    let names: Vec<&str> = named.iter().map(|x| x.name.as_str()).collect();
    [
        (
            "clinvar_condition",
            if names.is_empty() {
                Value::Null
            } else {
                Value::Str(names.join(" / "))
            },
        ),
        ("clinvar_condition_ids", Value::Array(ids)),
    ]
}

/// gnomAD and rsIDs of one hit from VEP.
#[derive(Debug, Clone, PartialEq)]
pub struct Frequency {
    pub exome: Option<f64>,
    pub genome: Option<f64>,
    pub rsids: Vec<String>,
    /// The highest AF of [`GNOMAD_GROUPS`] in gnomAD's exomes or genomes,
    /// with its group; `None` when the CSQ has no group field or no value.
    pub group: Option<(f64, &'static str)>,
}

/// gnomAD's outbred continental groups, the ones its grpmax reads:
/// African/African American, Admixed American, East Asian, non-Finnish
/// European and South Asian. The bottlenecked groups (Ashkenazi Jewish,
/// Finnish, Amish, Middle Eastern) and "remaining" are left out.
pub const GNOMAD_GROUPS: [&str; 5] = ["AFR", "AMR", "EAS", "NFE", "SAS"];

impl Hit {
    /// Read a record of [`HitsVcf`], with the marks the collector set. An
    /// error is the collector's note (a POS that is no integer).
    pub fn parse(r: &[String], floor: Floor) -> Result<Hit, String> {
        Self::parse_record(r, floor, false, true)
    }

    /// Read a standalone VCF hit using the original file's array provenance.
    /// The record comes straight from a file, so a mark on it is not ours.
    pub fn parse_with_source(r: &[String], floor: Floor, array: bool) -> Result<Hit, String> {
        Self::parse_record(r, floor, array, false)
    }

    fn parse_record(r: &[String], floor: Floor, array: bool, marked: bool) -> Result<Hit, String> {
        if r.len() < 8 {
            return Err("a ClinVar hit has fewer than eight VCF fields".into());
        }
        let info = if r.len() > 7 {
            info_map(&r[7])
        } else {
            HashMap::new()
        };
        let get = |k: &str| info.get(k).copied().unwrap_or("");
        let rev = get("CLNREVSTAT");
        let mut symbols: Vec<&str> = Vec::new();
        for gene in get("GENEINFO").split('|').filter(|g| !g.is_empty()) {
            let gene = genes::symbol(gene.split(':').next().unwrap_or(""));
            if gene.is_empty() || !symbols.contains(&gene) {
                symbols.push(gene);
            }
        }
        let gt = gt_of(r);
        let fmt = if r.len() > 9 {
            format_map(&r[8], &r[9])
        } else {
            HashMap::new()
        };
        let dp = digits(fmt.get("DP").copied());
        // A fractional GQ (FreeBayes writes GQ as a Float) keeps its whole
        // part ([`text::gq`]).
        let gq = text::gq(fmt.get("GQ").copied());
        // Per-allele phase sets (PSL) are not read: such a GT's `|` gives
        // the combined-allele note no phase, as step 06's join reads it.
        let phase_gt = if r.len() > 9 && unphased_by_psl(r[8].as_bytes(), r[9].as_bytes()) {
            gt.replace('|', "/")
        } else {
            gt.to_string()
        };
        let array = array || marked && r[7].split(';').any(|item| item == ARRAY_ROW);
        let cdna_mark = r[7].split(';').find(|item| {
            marked && (*item == CDNA_ROW || item.starts_with(&format!("{CDNA_ROW}=")))
        });
        let call_evidence = unverified_call(array, gq.is_some(), dp.is_some())
            .or_else(|| cdna_mark.map(|_| CDNA_REVIEW));
        let cdna_review = cdna_mark.map(|m| {
            m.strip_prefix(&format!("{CDNA_ROW}="))
                .and_then(cdna_review)
                .unwrap_or_else(|| CDNA_REVIEW.to_owned())
        });
        let cdna_state = r[7]
            .split(';')
            .filter(|_| marked)
            .find_map(|item| item.strip_prefix(CDNA_STATE)?.strip_prefix('='))
            .map(|state| match state.split_once(':') {
                Some((_, why)) => Cdna::NotChecked(why.to_owned()),
                None if state == Cdna::Clear.code() => Cdna::Clear,
                None => Cdna::Flagged,
            });
        let call_doubt = match (r.get(8), r.get(9)) {
            (Some(format), Some(sample)) => {
                record_doubt(r[7].as_bytes(), format.as_bytes(), sample.as_bytes())
            }
            _ => None,
        };
        let pos = text::pos(r)?;
        let s = |v: &str| v.replace('_', " ");
        let or_dot = |v: String| if v.is_empty() { ".".to_owned() } else { v };
        Ok(Hit {
            stars: ReviewStatus::parse(rev.as_bytes()).stars(),
            chrom: r[0].clone(),
            pos,
            reference: r[3].clone(),
            alt: r[4].clone(),
            genotype: String::from_utf8_lossy(&zygosity(gt.as_bytes())).into_owned(),
            gene: or_dot(symbols.join(",")),
            significance: or_dot(s(get("CLNSIG"))),
            review_status: or_dot(s(rev)),
            combined_allele: String::from_utf8_lossy(&combined_note(
                get("PGP_JOINED_FROM").as_bytes(),
                get("PGP_PART_OF").as_bytes(),
                get("PGP_ONE_ALLELE").as_bytes(),
                info_flag(r[7].as_bytes(), SHARED_COPY),
                phase_gt.as_bytes(),
            ))
            .into_owned(),
            ad: if r[4].contains(',') || !get("PGP_JOINED_FROM").is_empty() {
                None
            } else {
                fmt.get("AD").map(|v| (*v).to_owned())
            },
            neighbour: neighbour_note_for_gene(get("PGP_NEIGHBOUR").as_bytes(), None),
            neighbour_raw: (!get("PGP_NEIGHBOUR").is_empty())
                .then(|| get("PGP_NEIGHBOUR").to_owned()),
            dp,
            gq,
            low_confidence: call_evidence.is_some()
                || call_doubt.is_some()
                || gq.is_some_and(|v| v < floor.gq)
                || dp.is_some_and(|v| v < floor.dp),
            call_evidence,
            call_doubt,
            joined: !get("PGP_JOINED_FROM").is_empty(),
            phase_unresolved: phase_unresolved(
                get("PGP_JOINED_FROM").as_bytes(),
                info_flag(r[7].as_bytes(), SHARED_COPY),
                phase_gt.as_bytes(),
            ),
            cdna_review,
            cdna_state,
            frequency: None,
            cdna: None,
            conditions: conditions(&info),
            allele_note: (symbols.contains(&"CFTR") && r[2].split(';').any(|id| id == CFTR_5T_ID))
                .then_some(CFTR_5T_NOTE),
        })
    }

    /// Neighbour note scoped to a single gene `gene` (for per-gene rows in
    /// carrier, ACMG and couple outputs), returning `None` when the neighbour
    /// only lay in another gene of a multi-gene `GENEINFO`.
    pub fn neighbour_for_gene(&self, gene: &str) -> Option<String> {
        match &self.neighbour_raw {
            Some(raw) => neighbour_note_for_gene(raw.as_bytes(), Some(gene)),
            None => self.neighbour.clone(),
        }
    }

    /// Why the call is held, as the ACMG and carrier cards show it: the
    /// cDNA hold with its read counts when the check table has them, after
    /// any other reason, since the read pattern is a reason of its own.
    pub fn evidence(&self) -> Option<String> {
        match (&self.cdna_review, self.call_evidence) {
            (Some(text), None | Some(CDNA_REVIEW)) => Some(text.clone()),
            (Some(text), Some(reason)) => Some(with_cdna_reason(reason, text)),
            (None, reason) => reason.map(str::to_owned),
        }
    }

    /// Puts what the cDNA read check says of the hit on a card's row. A row
    /// without the field was not checked: only `clear` says it was.
    pub(super) fn put_cdna_state(state: Option<&Cdna>, row: &mut IndexMap<String, Value>) {
        let Some(state) = state else { return };
        row.insert("cdna_check".into(), Value::Str(state.code().into()));
        if let Some(why) = state.why() {
            row.insert("cdna_note".into(), Value::Str(why.to_owned()));
        }
    }

    pub fn key(&self) -> (String, i128, String, String) {
        (
            self.chrom.clone(),
            self.pos,
            self.reference.clone(),
            self.alt.clone(),
        )
    }

    /// `chrom:pos ref>alt`.
    pub fn variant(&self) -> String {
        format!(
            "{}:{} {}>{}",
            self.chrom, self.pos, self.reference, self.alt
        )
    }

    fn to_json(&self) -> Value {
        let mut m = IndexMap::new();
        let put = |m: &mut IndexMap<String, Value>, k: &str, v: Value| {
            m.insert(k.to_owned(), v);
        };
        put(&mut m, "stars", Value::Int(self.stars.into()));
        put(&mut m, "chrom", Value::Str(self.chrom.clone()));
        put(&mut m, "pos", Value::Int(self.pos));
        put(&mut m, "ref", Value::Str(self.reference.clone()));
        put(&mut m, "alt", Value::Str(self.alt.clone()));
        put(&mut m, "genotype", Value::Str(self.genotype.clone()));
        put(&mut m, "gene", Value::Str(self.gene.clone()));
        for (key, value) in super::acmg::origin_fields(&self.gene, self.ad.as_deref()) {
            put(&mut m, key, value);
        }
        // A named gene that the position rules out, and why.
        if let Some((genes, note)) = self.elsewhere() {
            let genes = genes.into_iter().map(|g| Value::Str(g.to_owned()));
            put(&mut m, "genes_elsewhere", Value::Array(genes.collect()));
            put(&mut m, "gene_note", Value::Str(note));
        }
        put(
            &mut m,
            "significance",
            Value::Str(self.significance.clone()),
        );
        put(
            &mut m,
            "review_status",
            Value::Str(self.review_status.clone()),
        );
        put(
            &mut m,
            "combined_allele",
            Value::Str(self.combined_allele.clone()),
        );
        if let Some(n) = &self.neighbour {
            put(&mut m, "neighbour", Value::Str(n.clone()));
        }
        put(&mut m, "dp", opt_int(self.dp));
        put(&mut m, "gq", opt_int(self.gq));
        put(&mut m, "low_confidence", Value::Bool(self.low_confidence));
        if let Some(evidence) = self.call_evidence {
            put(&mut m, "call_evidence", Value::Str(evidence.to_owned()));
        }
        if let Some(doubt) = &self.call_doubt {
            put(&mut m, "call_doubt", Value::Str(doubt.clone()));
        }
        if self.joined {
            put(&mut m, "joined", Value::Bool(true));
        }
        if self.phase_unresolved {
            put(&mut m, "phase_unresolved", Value::Bool(true));
        }
        if let Some(note) = self.allele_note {
            put(&mut m, "allele_note", Value::Str(note.to_owned()));
        }
        if let Some(c) = &self.conditions {
            for (k, v) in condition_fields(c) {
                put(&mut m, k, v);
            }
        }
        if let Some(f) = &self.frequency {
            let af = py_max(f.exome.into_iter().chain(f.genome));
            put(&mut m, "gnomad_exome_af", opt_f(f.exome));
            put(&mut m, "gnomad_genome_af", opt_f(f.genome));
            put(
                &mut m,
                "rsids",
                Value::Array(f.rsids.iter().cloned().map(Value::Str).collect()),
            );
            put(&mut m, "af", opt_f(af));
            put(
                &mut m,
                "common",
                Value::Bool(af.is_some_and(|a| a > COMMON_AF)),
            );
            if let Some((group_af, group)) = f.group {
                put(&mut m, "group_af", Value::Float(group_af));
                put(&mut m, "group_af_pop", Value::Str(group.to_owned()));
            }
        }
        if let Some(c) = &self.cdna {
            put(&mut m, "cdna", c.clone());
        }
        Value::Object(m)
    }
}

pub fn opt_int(x: Option<i128>) -> Value {
    x.map_or(Value::Null, Value::Int)
}

pub fn opt_f(x: Option<f64>) -> Value {
    x.map_or(Value::Null, Value::Float)
}

// --- the cDNA read check, the scan, the deep intronic sites ----------------------

/// A row key of a cDNA check table: chrom and the alleles may be missing.
pub type CdnaKey = (Option<String>, i128, Option<String>, Option<String>);

/// `clinvar_cdna_checks`: the read check of each variant. Of two rows of one
/// variant the more doubtful one counts, as in [`CdnaCheck`], with its own read
/// counts.
pub fn cdna_checks(path: &str) -> Result<HashMap<CdnaKey, Value>, String> {
    let rows = text::rows(path).map_err(|e| match e {
        ReadError::Os(_) => e.unreadable(path),
        ReadError::Other(n) => n,
    })?;
    let doubt = |check: &Value| match check_word(check) {
        Some("clear") => 0,
        Some("flagged") => 2,
        _ => 1,
    };
    let mut out: HashMap<CdnaKey, Value> = HashMap::new();
    for r in &rows {
        let Some(pos) = digits(text::cell(r, "pos")) else {
            continue;
        };
        let c = |k: &str| text::cell(r, k).map(str::to_owned);
        let or = |k: &str, d: &str| {
            Value::Str(
                text::cell(r, k)
                    .filter(|v| !v.is_empty())
                    .unwrap_or(d)
                    .to_owned(),
            )
        };
        let n = |k: &str| opt_int(digits(text::cell(r, k)));
        let key = (c("chrom"), pos, c("ref"), c("alt"));
        let check = obj([
            ("check", or("cdna_check", "not_checked")),
            ("note", or("cdna_note", "")),
            ("alt_reads", n("alt_reads")),
            ("alt_clipped", n("alt_clipped")),
            ("ref_reads", n("ref_reads")),
            ("ref_clipped", n("ref_clipped")),
            (
                "construct",
                opt_s(text::cell(r, "construct_site").filter(|v| !v.is_empty())),
            ),
        ]);
        if out.get(&key).is_none_or(|old| doubt(old) < doubt(&check)) {
            out.insert(key, check);
        }
    }
    Ok(out)
}

/// The hits with what the cDNA read check says of each record, so the ACMG
/// and carrier collectors show it, and hold a flagged one for review. `None`
/// when the hits cannot be read.
pub(super) fn with_cdna_flags(
    hits: &HitsVcf,
    side: &dyn Fn(&str) -> Option<(String, String)>,
    s: &str,
) -> Option<HitsVcf> {
    let path = side(&format!("clinvar/{s}_clinvar_cdna_check.tsv")).map(|(p, _)| p);
    let checks = path
        .as_deref()
        .map_or_else(CdnaCheck::missing, CdnaCheck::read);
    let table = path.and_then(|p| cdna_checks(&p).ok()).unwrap_or_default();
    let (floor, recs) = hits.read.as_ref().ok()?;
    let mut recs = recs.clone();
    for r in &mut recs {
        if r.len() < 8 {
            continue;
        }
        let Ok(pos) = text::pos(r) else { continue };
        let state = checks.of(&(r[0].clone(), pos, r[3].clone(), r[4].clone()));
        let mut marks = Vec::new();
        if state == Cdna::Flagged {
            // The read counts go with the mark, so the hold can give them.
            let check = table
                .get(&cdna_key(&r[0], pos, &r[3], &r[4]))
                .filter(|c| check_word(c) == Some("flagged"));
            let count = |k: &str| match check {
                Some(Value::Object(m)) => match m.get(k) {
                    Some(Value::Int(n)) => n.to_string(),
                    _ => ".".to_owned(),
                },
                _ => ".".to_owned(),
            };
            let counts = ["alt_clipped", "alt_reads", "ref_clipped", "ref_reads"].map(count);
            marks.push(format!("{CDNA_ROW}={}", counts.join(",")));
        }
        // `;` ends an INFO item.
        let why = state.why().map(|why| format!(":{}", why.replace(';', ",")));
        marks.push(format!(
            "{CDNA_STATE}={}{}",
            state.code(),
            why.unwrap_or_default()
        ));
        let info = &mut r[7];
        if info.as_str() == "." {
            info.clear();
        } else if !info.is_empty() {
            info.push(';');
        }
        info.push_str(&marks.join(";"));
    }
    Some(HitsVcf {
        path: hits.path.clone(),
        rel: hits.rel.clone(),
        read: Ok((*floor, recs)),
    })
}

/// The words of a flagged row that gives none.
const CDNA_FLAG_NOTE: &str = "possible cDNA/transgene contamination: check the reads";

/// The check of a variant the table does not hold.
pub fn not_in_table() -> Value {
    obj([
        ("check", Value::Str("not_checked".into())),
        ("note", Value::Str("not in the read-check table".into())),
        ("alt_reads", Value::Null),
        ("alt_clipped", Value::Null),
        ("ref_reads", Value::Null),
        ("ref_clipped", Value::Null),
    ])
}

pub fn cdna_key(chrom: &str, pos: i128, r: &str, a: &str) -> CdnaKey {
    (
        Some(chrom.to_owned()),
        pos,
        Some(r.to_owned()),
        Some(a.to_owned()),
    )
}

pub fn check_word(c: &Value) -> Option<&str> {
    match c {
        Value::Object(m) => match m.get("check") {
            Some(Value::Str(s)) => Some(s),
            _ => None,
        },
        _ => None,
    }
}

fn has_construct(c: &Value) -> bool {
    matches!(c, Value::Object(m) if m.get("construct").is_some_and(pycompat::value::truthy))
}

/// `clinvar_cdna_scan`: the scan's note and loci.
fn cdna_scan(path: &str) -> Result<Value, String> {
    let lines = text::lines(path).map_err(|e| e.unreadable(path))?;
    let note = lines
        .first()
        .and_then(|l| l.strip_prefix("# cdna_scan: "))
        .unwrap_or("")
        .to_owned();
    let body = lines
        .iter()
        .filter(|l| !l.starts_with('#'))
        .map(|l| Ok::<_, std::io::Error>(l.clone()));
    let mut loci = Vec::new();
    for r in pycompat::csv::DictReader::new(body, '\t', pycompat::csv::Quoting::Minimal) {
        let r = r.map_err(|e| format!("{}: {e}", e.exception()))?;
        let Some(start) = digits(text::cell(&r, "start")) else {
            continue;
        };
        let int0 = |k: &str| -> Result<Value, String> {
            match text::cell(&r, k).filter(|v| !v.is_empty()) {
                None => Ok(Value::Int(0)),
                Some(v) => crate::int(v)
                    .map(Value::Int)
                    .map_err(|e| format!("ValueError: {e}")),
            }
        };
        loci.push(obj([
            ("chrom", opt_s(text::cell(&r, "chrom"))),
            ("start", Value::Int(start)),
            ("end", int0("end")?),
            ("junctions", int0("junctions")?),
            ("reads", int0("reads")?),
            (
                "junction_list",
                Value::Str(text::cell_or(&r, "junction_list").to_owned()),
            ),
        ]));
    }
    Ok(obj([
        ("note", Value::Str(note)),
        ("loci", Value::Array(loci)),
    ]))
}

/// `clinvar_deep_intronic`: one row per always-report site.
fn deep_intronic(path: &str, hide: bool) -> Result<Value, String> {
    let rows = text::rows(path).map_err(|e| match e {
        ReadError::Os(_) => e.unreadable(path),
        ReadError::Other(n) => n,
    })?;
    let mut out = Vec::new();
    for r in &rows {
        if hide && crate::secondary_findings::hides_table_row(r, &["gene"], ("chrom", "pos", "ref"))
        {
            continue;
        }
        let Some(pos) = digits(text::cell(r, "pos")) else {
            continue;
        };
        let or = |k: &str, d: &str| {
            Value::Str(
                text::cell(r, k)
                    .filter(|v| !v.is_empty())
                    .unwrap_or(d)
                    .to_owned(),
            )
        };
        out.push(obj([
            ("chrom", opt_s(text::cell(r, "chrom"))),
            ("pos", Value::Int(pos)),
            ("ref", opt_s(text::cell(r, "ref"))),
            ("alt", opt_s(text::cell(r, "alt"))),
            ("gene", or("gene", ".")),
            ("hgvs", or("hgvs", "")),
            ("clinvar_id", or("clinvar_id", "")),
            ("call", or("call", "no call")),
            ("detail", or("detail", "")),
        ]));
    }
    Ok(Value::Array(out))
}

/// The submissions a submitter split counts: `Pathogenic(2),
/// Uncertain_significance(1)` is 3, and a class without a count is one
/// submission, as `og clinvar conflicting-hits` counts them. None for an
/// empty split.
fn submission_total(split: &str) -> Option<i128> {
    let total = split
        .split(", ")
        .map(str::trim)
        .filter(|p| !p.is_empty() && *p != ".")
        .map(|p| {
            p.strip_suffix(')')
                .and_then(|r| r.rsplit_once('('))
                .and_then(|(_, n)| digits(Some(n)))
                .unwrap_or(1)
        })
        .sum::<i128>();
    (total > 0).then_some(total)
}

/// The list's order: confident calls first, then the larger share of
/// submissions that are P/LP, then more P/LP submissions; ties keep the
/// table's order (the VCF's, by chromosome and position). A row whose share
/// or count is unknown goes after the rows that have one. The order only
/// decides which rows fit before a report's row cap; it is not a clinical
/// ranking.
fn conflicting_order(
    a: &(bool, Option<i128>, Option<i128>),
    b: &(bool, Option<i128>, Option<i128>),
) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let share = |(_, plp, total): &(bool, Option<i128>, Option<i128>)| plp.zip(*total);
    a.0.cmp(&b.0)
        .then_with(|| match (share(a), share(b)) {
            // a's share is larger when plp_a / total_a > plp_b / total_b.
            (Some((pa, ta)), Some((pb, tb))) => (pb * ta).cmp(&(pa * tb)),
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => Ordering::Equal,
        })
        .then_with(|| match (a.1, b.1) {
            (Some(x), Some(y)) => y.cmp(&x),
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => Ordering::Equal,
        })
}

/// `<s>_clinvar_conflicting.tsv`: the conflicting records the sample carries
/// that some labs call pathogenic, in [`conflicting_order`], so the rows a
/// report shows before its cap are not just the first chromosomes. A first
/// line `# not checked: ...` (no subset was installed) gives `checked` false
/// with that note and a null count, so it never reads as zero records. So
/// does a table without the header line both producers write (an empty or cut
/// copy): zero rows there are no evidence of zero records. Columns a later
/// step 06 adds after the known ones are ignored, so a rollback reads its table.
fn conflicting(path: &str, hide: bool) -> Result<Value, String> {
    let lines = text::lines(path).map_err(|e| e.unreadable(path))?;
    let header = lines.iter().find(|l| !l.starts_with('#'));
    let note = lines
        .first()
        .and_then(|l| l.strip_prefix("# "))
        .filter(|n| n.starts_with("not checked"))
        .map(str::to_owned)
        .or_else(|| {
            let valid = header.map(String::as_str).is_some_and(|h| {
                let base = og_clinvar::conflicting::COLUMNS
                    .strip_suffix("\tcall_evidence\tcombined_allele")
                    .unwrap_or(og_clinvar::conflicting::COLUMNS);
                h == og_clinvar::conflicting::COLUMNS
                    || h.starts_with(&format!("{}\t", og_clinvar::conflicting::COLUMNS))
                    || h == format!("{base}\tcall_evidence")
                    || h == format!("{base}\tcombined_allele")
                    || h == base
            });
            (!valid).then(|| "not checked: the table is empty or has no header line".to_owned())
        });
    let checked = note.is_none();
    let mut ranked = Vec::new();
    if checked {
        let body = lines
            .iter()
            .filter(|l| !l.starts_with('#'))
            .map(|l| Ok::<_, std::io::Error>(l.clone()));
        for r in pycompat::csv::DictReader::new(body, '\t', pycompat::csv::Quoting::Minimal) {
            let r = r.map_err(|e| format!("{}: {e}", e.exception()))?;
            if hide
                && crate::secondary_findings::hides_table_row(
                    &r,
                    &["gene"],
                    ("chrom", "pos", "ref"),
                )
            {
                continue;
            }
            let Some(pos) = digits(text::cell(&r, "pos")) else {
                continue;
            };
            let s = |k: &str| Value::Str(text::cell_or(&r, k).to_owned());
            let n = |k: &str| opt_int(digits(text::cell(&r, k)));
            let dot = |k: &str| text::cell(&r, k).filter(|v| !v.is_empty() && *v != ".");
            let ids = dot("condition_ids")
                .map(|v| v.split(',').map(|x| Value::Str(x.to_owned())).collect())
                .unwrap_or_default();
            let low = text::cell(&r, "low_confidence") == Some("yes");
            let key = (
                low,
                digits(text::cell(&r, "plp_submissions")),
                text::cell(&r, "submissions").and_then(submission_total),
            );
            let mut row = obj([
                ("chrom", s("chrom")),
                ("pos", Value::Int(pos)),
                ("ref", s("ref")),
                ("alt", s("alt")),
                ("genotype", s("genotype")),
                ("gene", s("gene")),
                ("clinvar_id", s("clinvar_id")),
                ("stars", n("stars")),
                ("review_status", s("review_status")),
                ("submissions", s("submissions")),
                ("plp_submissions", n("plp_submissions")),
                ("clinvar_condition", opt_s(dot("condition"))),
                ("clinvar_condition_ids", Value::Array(ids)),
                ("dp", n("dp")),
                // A fractional GQ keeps its whole part ([`text::gq`]), as on
                // the hits; DP stays a whole number.
                ("gq", opt_int(text::gq(text::cell(&r, "gq")))),
                ("low_confidence", Value::Bool(low)),
            ]);
            // Why the call needs confirmation (an array call, or no GQ and no
            // DP), so the report says it instead of an empty "GQ, DP" mark.
            // Tables written before the column have none.
            if let (Value::Object(m), Some(why)) = (&mut row, dot("call_evidence")) {
                m.insert("call_evidence".to_owned(), Value::Str(why.to_owned()));
            }
            // A combined allele of two neighbouring calls keeps its note (an
            // unphased pair may sit on two haplotypes); a table written before
            // the column has none.
            if let (Value::Object(m), Some(note)) = (&mut row, dot("combined_allele")) {
                m.insert("combined_allele".into(), Value::Str(note.to_owned()));
            }
            ranked.push((key, row));
        }
    }
    // A stable sort: equal rows keep the table's order.
    ranked.sort_by(|(a, _), (b, _)| conflicting_order(a, b));
    let rows: Vec<Value> = ranked.into_iter().map(|(_, v)| v).collect();
    Ok(obj([
        ("checked", Value::Bool(checked)),
        ("note", opt_s(note.as_deref())),
        (
            "count",
            if checked {
                Value::Int(rows.len() as i128)
            } else {
                Value::Null
            },
        ),
        ("hits", Value::Array(rows)),
    ]))
}

// --- gnomAD AF and rsIDs from step 13's VEP output -----------------------------------

/// Where the frequencies came from, or why there are none.
#[derive(Debug, Clone, PartialEq)]
pub struct FrequencySource {
    pub source: Option<String>,
    pub note: Option<String>,
}

/// The VEP output's frequencies of every hit, in one pass per contig over
/// the hits sorted by position: one indexed query per hit position, served
/// by the reader's block cache when hits share a block.
pub fn vep_frequencies(vep: &str, keys: &[VarKey]) -> Result<HashMap<VarKey, Frequency>, String> {
    let mut fmt: Option<Vec<String>> = None;
    {
        let mut lines = og_io::Lines::new(
            og_io::open(vep).map_err(|e| crate::os_error(&e, vep))?,
            og_io::Utf8::Replace,
        );
        let mut line = String::new();
        while lines.read_line(&mut line).map_err(|e| e.to_string())? {
            if !line.starts_with('#') {
                break;
            }
            if line.starts_with("##INFO=<ID=CSQ") {
                fmt = line.split_once("Format: ").map(|(_, f)| {
                    f.split('"')
                        .next()
                        .unwrap_or("")
                        .split('|')
                        .map(str::to_owned)
                        .collect()
                });
                // `([^"]+)` needs one character: an empty format is none.
                if fmt
                    .as_ref()
                    .is_some_and(|f| f.len() == 1 && f[0].is_empty())
                {
                    fmt = None;
                }
            }
        }
    }
    let Some(fmt) = fmt.filter(|f| f.iter().any(|c| c == "Allele")) else {
        if keys.is_empty() {
            return Ok(HashMap::new());
        }
        return Err("no CSQ header line, so its frequencies are not known".to_owned());
    };
    let index = |c: &str| fmt.iter().position(|x| x == c);
    let cols = [index("gnomADe_AF"), index("gnomADg_AF")];
    let group_cols: Vec<(usize, &'static str)> = ["gnomADe", "gnomADg"]
        .iter()
        .flat_map(|set| GNOMAD_GROUPS.iter().map(move |g| (*set, *g)))
        .filter_map(|(set, g)| index(&format!("{set}_{g}_AF")).map(|i| (i, g)))
        .collect();
    let ev = index("Existing_variation");
    let allele_ix = index("Allele").unwrap_or(0);
    let mut sorted: Vec<&VarKey> = keys.iter().collect();
    sorted.sort();
    sorted.dedup();
    let mut out = HashMap::new();
    if sorted.is_empty() {
        return Ok(out);
    }
    // Never the index beside the file: og's own, or one built now.
    let mut reader =
        og_io::owned_index::open_or_build(std::path::Path::new(vep)).map_err(|e| e.to_string())?;
    for key in sorted {
        let (chrom, pos, reference, alt) = key;
        let Ok(p) = u64::try_from(*pos) else { continue };
        if p == 0 {
            continue;
        }
        let lines: Vec<Vec<u8>> = reader
            .query(chrom, p - 1, p)
            .collect::<Result<_, _>>()
            .map_err(|e| e.to_string())?;
        for raw in lines {
            let line = String::from_utf8_lossy(&raw);
            let r: Vec<&str> = line.split('\t').collect();
            if r.len() < 3 || r[1].parse::<i128>().ok() != Some(*pos) {
                continue;
            }
            let alts: Vec<&str> = if r.len() > 7 {
                r[4].split(',').collect()
            } else {
                Vec::new()
            };
            if r.get(3) != Some(&reference.as_str()) || !alts.contains(&alt.as_str()) {
                continue;
            }
            // VEP's Allele drops the base an indel's alleles share.
            let first = |s: &str| s.chars().next();
            let snv = reference.chars().count() == 1 && alts.iter().all(|a| a.chars().count() == 1);
            let allele = if snv || alts.iter().any(|a| first(a) != first(reference)) {
                alt.clone()
            } else {
                let rest: String = alt.chars().skip(1).collect();
                if rest.is_empty() {
                    "-".to_owned()
                } else {
                    rest
                }
            };
            let mut got = [None, None];
            let mut group: Option<(f64, &'static str)> = None;
            let mut ids: Vec<String> = Vec::new();
            for tr in info_map(r[7]).get("CSQ").copied().unwrap_or("").split(',') {
                let v: Vec<&str> = tr.split('|').collect();
                if v.len() != fmt.len() || (alts.len() > 1 && v[allele_ix] != allele) {
                    continue;
                }
                for (i, c) in cols.iter().enumerate() {
                    if let Some(c) = c
                        && got[i].is_none()
                    {
                        got[i] = py_max(
                            v[*c]
                                .split('&')
                                .filter_map(|x| pycompat::num::parse_float(x).ok()),
                        );
                    }
                }
                for &(c, g) in &group_cols {
                    for af in v[c]
                        .split('&')
                        .filter_map(|x| pycompat::num::parse_float(x).ok())
                    {
                        if group.is_none_or(|(best, _)| af > best) {
                            group = Some((af, g));
                        }
                    }
                }
                if let Some(e) = ev {
                    for x in v[e].split('&') {
                        if is_rsid(x) {
                            let x = x.to_lowercase();
                            if !ids.contains(&x) {
                                ids.push(x);
                            }
                        }
                    }
                }
            }
            ids.sort_by_key(|x| x[2..].parse::<u128>().unwrap_or(u128::MAX));
            out.insert(
                key.clone(),
                Frequency {
                    exome: got[0],
                    genome: got[1],
                    rsids: ids,
                    group,
                },
            );
        }
    }
    Ok(out)
}

/// `(?i)rs\d+`, the whole field.
fn is_rsid(x: &str) -> bool {
    let b = x.as_bytes();
    b.len() > 2 && b[..2].eq_ignore_ascii_case(b"rs") && b[2..].iter().all(u8::is_ascii_digit)
}

// --- the section --------------------------------------------------------------------

/// The data of the ClinVar section.
#[derive(Debug, Clone, PartialEq)]
pub struct ClinVar {
    pub hits: Vec<Hit>,
    pub floor: Floor,
    pub frequency: FrequencySource,
    pub cdna: bool,
    /// Why no hit was checked: the read-check table is missing or cannot be used.
    pub cdna_unread: Option<&'static str>,
    pub cdna_scan: Option<Value>,
    pub deep_intronic: Option<Value>,
    /// Step 06's conflicting records some labs call pathogenic, when it
    /// wrote their table.
    pub conflicting: Option<Value>,
}

impl ClinVar {
    /// `sec_clinvar` over the hits read once. `side(rel)` is the file of
    /// another of step 06's or 13's outputs, found in the folder.
    pub fn read(
        hits: &HitsVcf,
        _dir: &str,
        side: &dyn Fn(&str) -> Option<(String, String)>,
        s: &str,
    ) -> Result<ClinVar, String> {
        Self::read_with_visibility(hits, side, s, false, &super::scan::FolderIndex::default())
    }

    pub(super) fn read_with_visibility(
        hits: &HitsVcf,
        side: &dyn Fn(&str) -> Option<(String, String)>,
        s: &str,
        hide: bool,
        index: &super::scan::FolderIndex,
    ) -> Result<ClinVar, String> {
        let (floor, recs) = match &hits.read {
            Ok((f, r)) => (*f, r),
            Err(e) => return Err(e.clone()),
        };
        let mut rows = Vec::new();
        for r in recs {
            rows.push(Hit::parse(r, floor)?);
        }
        rows.sort_by(|a, b| {
            b.stars
                .cmp(&a.stars)
                .then_with(|| a.chrom.cmp(&b.chrom))
                .then_with(|| a.pos.cmp(&b.pos))
        });
        let frequency = frequencies(side, s, &mut rows, index);
        let check_at = side(&format!("clinvar/{s}_clinvar_cdna_check.tsv")).map(|(p, _)| p);
        let checks = check_at
            .as_deref()
            .map_or_else(CdnaCheck::missing, CdnaCheck::read);
        let cdna = check_at.is_some();
        // A table that cannot be read takes no hit away: they are not checked.
        // A table that is there but cannot be used is said even with no hits.
        let cdna_unread = checks.unread().filter(|_| cdna || !rows.is_empty());
        if let Some(p) = check_at {
            let table = cdna_checks(&p).unwrap_or_default();
            for x in &mut rows {
                let mut check = table
                    .get(&cdna_key(&x.chrom, x.pos, &x.reference, &x.alt))
                    .cloned()
                    .unwrap_or_else(not_in_table);
                // One rule for every reader: a row cut short, a word step 06
                // does not write and a second, more doubtful row are not clear.
                // A table that cannot be used gives its own reason, not "no row".
                let state = checks.of(&x.key());
                let other_row = check_word(&check) != Some(state.code());
                if (cdna_unread.is_some() || other_row)
                    && let Value::Object(m) = &mut check
                {
                    // The counts of a row with another result do not belong to this one.
                    if other_row {
                        for k in ["alt_reads", "alt_clipped", "ref_reads", "ref_clipped"] {
                            m.insert(k.into(), Value::Null);
                        }
                    }
                    m.insert("check".into(), Value::Str(state.code().into()));
                    let note = state.why().unwrap_or(CDNA_FLAG_NOTE);
                    m.insert("note".into(), Value::Str(note.to_owned()));
                }
                x.cdna = Some(check);
            }
        }
        let cdna_scan = match side(&format!("clinvar/{s}_clinvar_cdna_scan.tsv")) {
            Some((p, _)) => Some(cdna_scan(&p)?),
            None => None,
        };
        let deep_intronic = match side(&format!("clinvar/{s}_clinvar_deep_intronic.tsv")) {
            Some((p, _)) => Some(deep_intronic(&p, hide)?),
            None => None,
        };
        let conflicting = match side(&format!("clinvar/{s}_clinvar_conflicting.tsv")) {
            Some((p, _)) => Some(conflicting(&p, hide)?),
            None => None,
        };
        Ok(ClinVar {
            hits: rows,
            floor,
            frequency,
            cdna,
            cdna_unread,
            cdna_scan,
            deep_intronic,
            conflicting,
        })
    }

    pub fn to_json(&self) -> Value {
        let sure: Vec<&Hit> = self.hits.iter().filter(|x| !x.low_confidence).collect();
        let by = (0..=4u8)
            .rev()
            .map(|k| {
                (
                    k.to_string(),
                    Value::Int(sure.iter().filter(|x| x.stars == k).count() as i128),
                )
            })
            .collect();
        let mut m: IndexMap<String, Value> = IndexMap::new();
        m.insert("count".into(), Value::Int(sure.len() as i128));
        m.insert("by_stars".into(), Value::Object(by));
        m.insert(
            "hits".into(),
            Value::Array(self.hits.iter().map(Hit::to_json).collect()),
        );
        m.insert(
            "low_confidence".into(),
            Value::Int((self.hits.len() - sure.len()) as i128),
        );
        m.insert("call_floor".into(), self.floor.to_json());
        m.insert(
            "frequency".into(),
            obj([
                ("source", opt_s(self.frequency.source.as_deref())),
                ("note", opt_s(self.frequency.note.as_deref())),
                ("common_af", Value::Float(COMMON_AF)),
            ]),
        );
        if self.cdna {
            let checks: Vec<&Value> = self.hits.iter().filter_map(|x| x.cdna.as_ref()).collect();
            m.insert(
                "cdna_flagged".into(),
                Value::Int(
                    checks
                        .iter()
                        .filter(|c| check_word(c) == Some("flagged"))
                        .count() as i128,
                ),
            );
            m.insert(
                "construct_sites".into(),
                Value::Int(checks.iter().filter(|c| has_construct(c)).count() as i128),
            );
        }
        if let Some(why) = self.cdna_unread {
            m.insert("cdna_unread".into(), Value::Str(why.to_owned()));
        }
        if let Some(v) = &self.cdna_scan {
            m.insert("cdna_scan".into(), v.clone());
        }
        if let Some(v) = &self.deep_intronic {
            m.insert("deep_intronic".into(), v.clone());
        }
        if let Some(v) = &self.conflicting {
            m.insert("conflicting".into(), v.clone());
        }
        Value::Object(m)
    }
}

/// `clinvar_frequencies`: puts the frequencies on each hit and says where
/// they came from.
fn frequencies(
    side: &dyn Fn(&str) -> Option<(String, String)>,
    s: &str,
    rows: &mut [Hit],
    index: &super::scan::FolderIndex,
) -> FrequencySource {
    let vep = side(&format!("vep/{s}_vep.vcf.gz"));
    let mut note = None;
    let mut found = HashMap::new();
    match &vep {
        None => note = Some("no VEP output (step 13) in this folder".to_owned()),
        Some((p, rel))
            if {
                let tbi = format!("{p}.tbi");
                !index.allows(&tbi) || !std::path::Path::new(&tbi).exists()
            } =>
        {
            note = Some(format!("{rel} has no .tbi index"));
        }
        Some((p, rel)) => {
            let keys: Vec<_> = rows.iter().map(Hit::key).collect();
            match vep_frequencies(p, &keys) {
                Ok(f) => found = f,
                Err(e) => note = Some(format!("{rel} could not be read: {e}")),
            }
        }
    }
    for x in rows.iter_mut() {
        x.frequency = Some(found.get(&x.key()).cloned().unwrap_or(Frequency {
            exome: None,
            genome: None,
            rsids: Vec::new(),
            group: None,
        }));
    }
    FrequencySource {
        source: if note.is_none() {
            vep.map(|(_, rel)| rel)
        } else {
            None
        },
        note,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::Dir;

    #[test]
    fn a_pooled_af_keeps_the_highest_continental_group_af_beside_it() {
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("og-summary-group-af-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let vep = dir.join("S_vep.vcf.gz");
        // Pooled AF 0.1%, AFR 3%, ASJ 20% (a bottlenecked group, never read).
        let text = "##fileformat=VCFv4.2\n\
            ##contig=<ID=chr1,length=1000000>\n\
            ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations. Format: \
            Allele|SYMBOL|Existing_variation|gnomADe_AF|gnomADe_AFR_AF|gnomADe_ASJ_AF|gnomADe_NFE_AF|gnomADg_AF|gnomADg_AFR_AF\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr1\t100\t.\tC\tT\t50\tPASS\tCSQ=T|GENEA|rs1|0.001|0.03|0.2|0.0002|0.0008|0.02\n\
            chr1\t200\t.\tG\tA\t50\tPASS\tCSQ=A|GENEB|rs2|0.0001|||0.00005||\n";
        let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
        bgzf.write_all(text.as_bytes()).unwrap();
        let bytes = bgzf.finish().unwrap();
        let index = og_io::tabix_write::build(bytes.as_slice()).unwrap();
        std::fs::write(&vep, &bytes).unwrap();
        index
            .write_tbi(&dir.join("S_vep.vcf.gz.tbi"), false) // index-gate: not-an-open
            .unwrap();
        let key =
            |pos: i128, r: &str, a: &str| ("chr1".to_owned(), pos, r.to_owned(), a.to_owned());
        let got = vep_frequencies(
            vep.to_str().unwrap(),
            &[key(100, "C", "T"), key(200, "G", "A")],
        )
        .unwrap();
        let a = &got[&key(100, "C", "T")];
        assert_eq!((a.exome, a.genome), (Some(0.001), Some(0.0008)));
        assert_eq!(a.group, Some((0.03, "AFR")));
        let b = &got[&key(200, "G", "A")];
        assert_eq!(b.group, Some((0.00005, "NFE")));
        // In the summary: the group beside the pooled AF; `common` still
        // reads the pooled AF.
        let mut hit = Hit::parse(
            &"chr1 100 rs1 C T 50 PASS GENEINFO=GENEA:1;CLNSIG=Pathogenic GT 0/1"
                .split(' ')
                .map(str::to_owned)
                .collect::<Vec<_>>(),
            Floor::default(),
        )
        .unwrap();
        hit.frequency = Some(a.clone());
        let Value::Object(m) = hit.to_json() else {
            panic!("a hit is an object")
        };
        assert_eq!(m["group_af"], Value::Float(0.03));
        assert_eq!(m["group_af_pop"], Value::Str("AFR".into()));
        assert_eq!(m["common"], Value::Bool(false));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// A VEP output that lost its CSQ line gives no frequency, and the
    /// section says why instead of naming the file as the source.
    #[test]
    fn a_vep_output_without_its_csq_line_is_no_frequency_source() {
        let dir = Dir::new("vep-no-csq");
        dir.put(
            "vep.vcf",
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t100\t.\tC\tT\t50\tPASS\tCSQ=T|GENEA|rs1|0.2\n",
        );
        dir.put("vep.vcf.tbi", ""); // index-gate: not-an-open
        let vep = dir.path("vep.vcf");
        let side = |_: &str| Some((vep.clone(), "vep/S_vep.vcf.gz".to_owned()));
        let row = "chr1 100 rs1 C T 50 PASS GENEINFO=GENEA:1;CLNSIG=Pathogenic GT 0/1"
            .split(' ')
            .map(str::to_owned)
            .collect::<Vec<_>>();
        let mut hits = [Hit::parse(&row, Floor::default()).unwrap()];
        let index = super::super::scan::FolderIndex::default();
        let got = frequencies(&side, "S", &mut hits, &index);
        assert_eq!(got.source, None);
        assert!(
            got.note
                .as_deref()
                .is_some_and(|n| n.contains("no CSQ header line")),
            "{got:?}"
        );
        // With no hit there is no frequency to miss.
        assert_eq!(frequencies(&side, "S", &mut [], &index).note, None);
    }

    #[test]
    fn standalone_clinvar_keeps_origin_and_only_allele_specific_depths() {
        let read = |gene: &str, ad: &str| {
            let line = format!(
                "chr17 7670000 . C T 50 PASS GENEINFO={gene}:1;CLNSIG=Pathogenic GT:AD:DP:GQ 0/1:{ad}:40:60"
            );
            let row = line
                .split_whitespace()
                .map(str::to_owned)
                .collect::<Vec<_>>();
            let hit = Hit::parse(&row, Floor::default()).unwrap();
            let Value::Object(fields) = hit.to_json() else {
                panic!()
            };
            fields
        };
        let hit = read("TP53", "31,9");
        assert_eq!(hit["origin_unresolved"], Value::Bool(true));
        assert_eq!(hit["fraction_source"], Value::Str("FORMAT/AD".into()));
        assert_eq!(hit["allele_fraction"], Value::Float(0.225));
        assert_eq!(hit["low_confidence"], Value::Bool(false));
        for ad in [".", "0,0", "1,2,3"] {
            let hit = read("OTHER:2|TP53", ad);
            assert_eq!(hit["origin_unresolved"], Value::Bool(true));
            assert!(!hit.contains_key("allele_fraction"));
        }
        assert!(!read("TP53BP1", "31,9").contains_key("origin_unresolved"));
    }

    #[test]
    fn per_allele_phase_sets_keep_the_unphased_note() {
        let row = |fmt: &str, smp: &str| -> Vec<String> {
            [
                "chr1",
                "101",
                "1",
                "G",
                "A",
                "50",
                "PASS",
                "GENEINFO=SYNTH:1;CLNSIG=Pathogenic;PGP_PART_OF=chr1:101:GCCAT:ACCATGGG",
                fmt,
                smp,
            ]
            .map(str::to_owned)
            .to_vec()
        };
        let note = |fmt: &str, smp: &str| {
            Hit::parse(&row(fmt, smp), Floor::default())
                .unwrap()
                .combined_allele
        };
        let caveat = "unphased, so the parts may sit on different haplotypes";
        assert!(note("GT:PSL", "0|1:.,7").ends_with(caveat));
        assert!(!note("GT:PS", "0|1:7").ends_with(caveat));
        assert!(!note("GT:PSL", "0|1:.,.").ends_with(caveat));
        // A hom alt part shares a copy with its het neighbour, phased or not.
        assert!(note("GT", "0/1").ends_with(caveat));
        let mut shared = row("GT", "0/1");
        shared[7].push_str(";PGP_SHARED_COPY");
        assert_eq!(
            Hit::parse(&shared, Floor::default())
                .unwrap()
                .combined_allele,
            "part of a combined allele: chr1:101 GCCAT>ACCATGGG"
        );
        assert_eq!(
            Hit::parse(&row("GT:PSL", "0|1:.,7"), Floor::default())
                .unwrap()
                .genotype,
            "het"
        );
    }

    /// `og couple` splits the hits file itself and parses each line here, so
    /// the mark of a user's own record is not trusted on this path either.
    #[test]
    fn a_raw_record_cannot_carry_our_cdna_mark() {
        let row = |info: &str| -> Vec<String> {
            let info = format!("CLNSIG=Pathogenic;{info}GENEINFO=GENE1:1");
            [
                "chr1",
                "100",
                ".",
                "G",
                "A",
                "50",
                "PASS",
                &info,
                "GT:GQ:DP",
                "0/1:60:40",
            ]
            .map(str::to_owned)
            .to_vec()
        };
        let plain = Hit::parse_with_source(&row(""), Floor::default(), false).unwrap();
        assert!(!plain.low_confidence && plain.cdna_review.is_none());
        for mark in [format!("{CDNA_ROW};"), format!("{CDNA_ROW}=18,20,0,20;")] {
            let raw = Hit::parse_with_source(&row(&mark), Floor::default(), false).unwrap();
            assert_eq!(raw, plain, "{mark}");
            // Control: the same mark on a record the collector marked holds it.
            let ours = Hit::parse(&row(&mark), Floor::default()).unwrap();
            assert!(ours.low_confidence && ours.cdna_review.is_some(), "{mark}");
        }
        for (state, want) in [
            ("clear", Cdna::Clear),
            ("flagged", Cdna::Flagged),
            ("not_checked:no BAM", Cdna::NotChecked("no BAM".into())),
        ] {
            let mark = format!("{CDNA_STATE}={state};");
            let raw = Hit::parse_with_source(&row(&mark), Floor::default(), false).unwrap();
            assert_eq!(raw, plain, "{mark}");
            let ours = Hit::parse(&row(&mark), Floor::default()).unwrap();
            assert_eq!(ours.cdna_state, Some(want), "{mark}");
        }
    }

    #[test]
    fn a_cftr_5t_hit_says_its_effect_depends_on_the_tg_repeat() {
        // A synthetic hit row: only the ClinVar id and gene matter here.
        let row = |id: &str, gene: &str| -> Vec<String> {
            [
                "chr7",
                "117548628",
                id,
                "ATT",
                "A",
                "50",
                "PASS",
                &format!(
                    "GENEINFO={gene}:1080;CLNSIG=Pathogenic/Likely_pathogenic;\
                     CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
                ),
                "GT:GQ:DP",
                "0/1:40:30",
            ]
            .map(str::to_owned)
            .to_vec()
        };
        let hit = Hit::parse(&row(CFTR_5T_ID, "CFTR"), Floor::default()).unwrap();
        assert_eq!(hit.allele_note, Some(CFTR_5T_NOTE));
        let Value::Object(m) = hit.to_json() else {
            panic!("a hit is an object")
        };
        let Some(Value::Str(note)) = m.get("allele_note") else {
            panic!("no allele_note on a CFTR 5T hit: {m:?}")
        };
        assert!(note.contains("TG repeat on the same copy"), "{note}");
        assert!(note.contains("variable-penetrance allele"), "{note}");
        assert!(note.contains("the TG on this copy is not known"), "{note}");
        // Any other hit, in CFTR or with the id elsewhere, has no note.
        for (id, gene) in [("7105", "CFTR"), (CFTR_5T_ID, "BRCA2")] {
            let other = Hit::parse(&row(id, gene), Floor::default()).unwrap();
            assert_eq!(other.allele_note, None);
            let Value::Object(m) = other.to_json() else {
                panic!("a hit is an object")
            };
            assert!(!m.contains_key("allele_note"));
        }
    }

    #[test]
    fn floor_takes_the_last_value_of_each_key() {
        let mut f = Floor::default();
        floor_values("##PGP_CALL_FLOOR=GQ=20,DP=8,GQ=25", false, &mut f);
        assert_eq!(f, Floor { gq: 25, dp: 8 });
        let mut f = Floor::default();
        floor_values("##PGP_CALL_FLOOR=XGQ=5,DP=7", true, &mut f);
        assert_eq!(f, Floor { gq: 30, dp: 7 });
    }

    #[test]
    fn conditions_pair_names_with_their_ids() {
        let info = info_map(
            "GENEINFO=RET:5979;CLNDN=Hirschsprung_disease,_susceptibility_to,_1|not_provided;\
             CLNDISDB=MONDO:MONDO:0018309,OMIM:142623|MedGen:CN517202",
        );
        let c = conditions(&info).unwrap();
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].name, "Hirschsprung disease, susceptibility to, 1");
        assert_eq!(c[0].ids, ["MONDO:MONDO:0018309", "OMIM:142623"]);
        assert!(c[1].placeholder());
        let [(_, name), (_, ids)] = condition_fields(&c);
        assert_eq!(
            name,
            Value::Str("Hirschsprung disease, susceptibility to, 1".into())
        );
        assert_eq!(
            ids,
            Value::Array(vec![
                Value::Str("MONDO:MONDO:0018309".into()),
                Value::Str("OMIM:142623".into())
            ])
        );
        // Only placeholders: the field is there, with no name.
        let only = conditions(&info_map("CLNDN=not_provided;CLNDISDB=MedGen:CN517202")).unwrap();
        assert_eq!(condition_fields(&only)[0].1, Value::Null);
        assert_eq!(condition_fields(&only)[1].1, Value::Array(vec![]));
        // CLNDISDB without CLNDN: no name is made up, the ids are kept.
        let ids = conditions(&info_map("CLNDISDB=OMIM:142623")).unwrap();
        assert_eq!(
            condition_fields(&ids),
            [
                ("clinvar_condition", Value::Null),
                (
                    "clinvar_condition_ids",
                    Value::Array(vec![Value::Str("OMIM:142623".into())])
                ),
            ]
        );
        // Neither field: no conditions at all, so no new summary field.
        assert_eq!(conditions(&info_map("GENEINFO=RET:5979")), None);
        // CLNDN without CLNDISDB, as in a hand-built file.
        let bare = conditions(&info_map("CLNDN=Medullary_thyroid_carcinoma")).unwrap();
        assert_eq!(bare[0].name, "Medullary thyroid carcinoma");
        assert!(bare[0].ids.is_empty());
    }

    /// FreeBayes writes GQ as a Float: a GQ of 12.5 under the default floor
    /// of 30 is a low-confidence call, not a call judged on depth alone.
    #[test]
    fn a_fractional_gq_is_judged_against_the_floor() {
        let rec = |gq: &str| -> Vec<String> {
            format!(
                "chr1\t10\t5\tC\tT\t.\tPASS\tGENEINFO=A:1;CLNSIG=Pathogenic;\
                 CLNREVSTAT=reviewed_by_expert_panel\tGT:GQ:DP\t0/1:{gq}:35"
            )
            .split('\t')
            .map(str::to_owned)
            .collect()
        };
        let weak = Hit::parse(&rec("12.5"), Floor::default()).unwrap();
        assert_eq!(weak.gq, Some(12));
        assert!(weak.low_confidence);
        assert_eq!(weak.call_evidence, None);
        let edge = Hit::parse(&rec("29.9"), Floor::default()).unwrap();
        assert!(edge.low_confidence);
        // bcftools may re-encode 0.000025 as 2.5e-05.
        let tiny = Hit::parse(&rec("2.5e-05"), Floor::default()).unwrap();
        assert_eq!(tiny.gq, Some(0));
        assert!(tiny.low_confidence);
        let strong = Hit::parse(&rec("35.0"), Floor::default()).unwrap();
        assert_eq!(strong.gq, Some(35));
        assert!(!strong.low_confidence);
    }

    #[test]
    fn rsid_fields() {
        assert!(is_rsid("rs123"));
        assert!(is_rsid("RS9"));
        assert!(!is_rsid("rs"));
        assert!(!is_rsid("COSV1"));
    }

    const HEAD: &str = "chrom\tpos\tref\talt\tgenotype\tgene\tclinvar_id\tstars\treview_status\tsubmissions\tplp_submissions\tcondition\tcondition_ids\tdp\tgq\tlow_confidence\n";

    #[test]
    fn a_checked_table_lists_its_rows() {
        let d = Dir::new("conflicting-checked");
        let p = d.put(
            "checked.tsv",
            format!(
                "{HEAD}chr22\t100\tC\tT\thet\tNF2\t9900101\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\tNeurofibromatosis, type 2\tMONDO:MONDO:0007039,OMIM:101000\t30\t20\tyes\n"
            ),
        );
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        assert_eq!(v["checked"], Value::Bool(true));
        assert_eq!(v["note"], Value::Null);
        assert_eq!(v["count"], Value::Int(1));
        let Value::Array(h) = &v["hits"] else {
            panic!("no hits")
        };
        let Value::Object(r) = &h[0] else {
            panic!("no row")
        };
        assert_eq!(r["pos"], Value::Int(100));
        assert_eq!(r["plp_submissions"], Value::Int(2));
        assert_eq!(r["stars"], Value::Int(1));
        assert_eq!(
            r["clinvar_condition"],
            Value::Str("Neurofibromatosis, type 2".into())
        );
        assert_eq!(
            r["clinvar_condition_ids"],
            Value::Array(vec![
                Value::Str("MONDO:MONDO:0007039".into()),
                Value::Str("OMIM:101000".into())
            ])
        );
        assert_eq!(r["low_confidence"], Value::Bool(true));
        assert_eq!(r["gq"], Value::Int(20));
        assert!(
            !r.contains_key("combined_allele"),
            "a table without the column"
        );
        let note = "combined allele of chr22:100 C>T + chr22:105 G>A; unphased, so the parts may sit on different haplotypes";
        let p = d.put(
            "combined.tsv",
            format!(
                "{}\tcombined_allele\nchr22\t100\tCAAAAG\tTAAAAA\thet\tNF2\t9900101\t1\tcriteria provided, conflicting classifications\tPathogenic(1), Uncertain_significance(1)\t1\t.\t.\t30\t40\tno\t{note}\nchr22\t200\tC\tT\thet\tNF2\t9900102\t1\tcriteria provided, conflicting classifications\tPathogenic(1), Uncertain_significance(1)\t1\t.\t.\t30\t40\tno\t.\n",
                HEAD.trim_end()
            ),
        );
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        let Value::Array(h) = &v["hits"] else {
            panic!("no hits")
        };
        let (Value::Object(a), Value::Object(b)) = (&h[0], &h[1]) else {
            panic!("no rows")
        };
        assert_eq!(a["combined_allele"], Value::Str(note.into()));
        assert!(
            !b.contains_key("combined_allele"),
            "a plain record has no note"
        );
        // `og clinvar conflicting-hits` writes a FreeBayes Float GQ as it
        // stands: a low 12.5 is kept, so the report shows the GQ beside the
        // low-confidence mark, not the depth alone.
        let p = d.put(
            "float.tsv",
            format!(
                "{HEAD}chr22\t100\tC\tT\thet\tNF2\t9900101\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\t.\t.\t30\t12.5\tyes\n"
            ),
        );
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        let Value::Array(h) = &v["hits"] else {
            panic!("no hits")
        };
        let Value::Object(r) = &h[0] else {
            panic!("no row")
        };
        assert_eq!(r["gq"], Value::Int(12));
        assert_eq!(r["dp"], Value::Int(30));
        assert_eq!(r["low_confidence"], Value::Bool(true));
        let p = d.put("empty.tsv", HEAD);
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        assert_eq!(v["count"], Value::Int(0));
    }

    /// The reason step 06 holds a call for confirmation (an array call, or
    /// no GQ and no DP) reaches the summary, so the report names it.
    #[test]
    fn a_held_call_keeps_its_reason() {
        let head = HEAD.replace('\n', "\tcall_evidence\n");
        let row = "chr22\t100\tC\tT\thet\tNF2\t9900101\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\t.\t.";
        let d = Dir::new("conflicting-held");
        let p = d.put(
            "held.tsv",
            format!(
                "{head}{row}\t.\t.\tyes\t{}\n{row}\t30\t40\tno\t.\n",
                og_clinvar::MISSING_READ_QUALITY
            ),
        );
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        let Value::Array(h) = &v["hits"] else {
            panic!("no hits")
        };
        // Conflicting records are ranked, so find the two rows by their mark.
        let low = |want: bool| {
            h.iter().find_map(|r| match r {
                Value::Object(m) if m["low_confidence"] == Value::Bool(want) => Some(m),
                _ => None,
            })
        };
        let (Some(held), Some(sure)) = (low(true), low(false)) else {
            panic!("no rows")
        };
        assert_eq!(h.len(), 2);
        assert_eq!(
            held["call_evidence"],
            Value::Str(og_clinvar::MISSING_READ_QUALITY.into())
        );
        assert!(!sure.contains_key("call_evidence"));
    }

    /// A later step 06 may add columns after the ones known here. After a
    /// rollback this collector reads such a table by its known columns.
    #[test]
    fn a_table_with_columns_added_later_is_read_by_the_known_ones() {
        let row = "chr22\t100\tC\tT\thet\tNF2\t9900101\t1\tcriteria provided, conflicting classifications\tPathogenic(2), Uncertain_significance(1)\t2\t.\t.\t30\t40\tno\t.\t.";
        let d = Dir::new("conflicting-later-columns");
        let known = d.put(
            "known.tsv",
            format!("{}\n{row}\n", og_clinvar::conflicting::COLUMNS),
        );
        let later = d.put(
            "later.tsv",
            format!(
                "{}\tadded_later\n{row}\tx\n",
                og_clinvar::conflicting::COLUMNS
            ),
        );
        let want = conflicting(&known, false).unwrap();
        let Value::Object(v) = &want else {
            panic!("not an object")
        };
        assert_eq!(v["count"], Value::Int(1));
        assert_eq!(conflicting(&later, false).unwrap(), want);
    }

    #[test]
    fn an_empty_or_headerless_table_is_never_zero() {
        let d = Dir::new("conflicting-empty-header");
        for (name, body) in [
            ("zero-byte.tsv", String::new()),
            ("no-header.tsv", "chr22\t100\tC\tT\n".to_owned()),
            ("cut-header.tsv", "chrom\tpos\tref\n".to_owned()),
            (
                "cut-header-with-rows.tsv",
                "chrom\tpos\tref\nchr22\t100\tC\n".to_owned(),
            ),
        ] {
            let p = d.put(name, body);
            let Value::Object(v) = conflicting(&p, false).unwrap() else {
                panic!("not an object")
            };
            assert_eq!(v["checked"], Value::Bool(false), "{name}");
            assert_eq!(v["count"], Value::Null, "{name}");
            assert_eq!(v["hits"], Value::Array(vec![]), "{name}");
            assert_eq!(
                v["note"],
                Value::Str("not checked: the table is empty or has no header line".into()),
                "{name}"
            );
        }
    }

    #[test]
    fn the_rows_a_report_shows_first_are_the_best_supported_not_the_first_chromosomes() {
        let row = |chrom: &str, pos: u32, split: &str, plp: u32, low: &str| {
            format!(
                "{chrom}\t{pos}\tC\tT\thet\tG{pos}\t{pos}\t1\tcriteria provided, conflicting classifications\t{split}\t{plp}\t.\t.\t30\t20\t{low}\n"
            )
        };
        let mut body = HEAD.to_owned();
        // A low-confidence call with every submission P/LP.
        body += &row("chr1", 5, "Pathogenic(3)", 3, "yes");
        // Two P/LP of 22 submissions: more P/LP than the rows below, a smaller share.
        body += &row("chr1", 10, "Pathogenic(2), Benign(20)", 2, "no");
        for i in 0..56 {
            body += &row(
                "chr2",
                100 + i,
                "Pathogenic(1), Uncertain_significance(1)",
                1,
                "no",
            );
        }
        // The same share as the chr2 rows, with more P/LP submissions.
        body += &row(
            "chr9",
            50,
            "Likely_pathogenic(4), Uncertain_significance(4)",
            4,
            "no",
        );
        // Five P/LP of six, on the last chromosome of the table.
        body += &row("chr22", 7, "Pathogenic(5), Benign(1)", 5, "no");
        let d = Dir::new("conflicting-ranked");
        let p = d.put("ranked.tsv", body);
        let Value::Object(v) = conflicting(&p, false).unwrap() else {
            panic!("not an object")
        };
        assert_eq!(v["count"], Value::Int(60));
        let Value::Array(h) = &v["hits"] else {
            panic!("no hits")
        };
        let at = |i: usize| {
            let Value::Object(r) = &h[i] else {
                panic!("no row {i}")
            };
            (r["chrom"].clone(), r["pos"].clone())
        };
        let site = |c: &str, p: i128| (Value::Str(c.into()), Value::Int(p));
        assert_eq!(at(0), site("chr22", 7), "5 of 6 P/LP leads");
        assert_eq!(at(1), site("chr9", 50), "a share tie goes to more P/LP");
        // The tied chr2 rows keep the table's order.
        for i in 0..56 {
            assert_eq!(at(2 + i as usize), site("chr2", 100 + i));
        }
        assert_eq!(at(58), site("chr1", 10), "2 of 22 P/LP ranks below 1 of 2");
        assert_eq!(at(59), site("chr1", 5), "a low-confidence call goes last");
    }

    #[test]
    fn a_submitter_split_counts_a_class_without_a_count_once() {
        assert_eq!(
            submission_total("Pathogenic(2), Uncertain_significance(1)"),
            Some(3)
        );
        assert_eq!(submission_total("Pathogenic, Benign(4)"), Some(5));
        assert_eq!(
            submission_total("Pathogenic,_low_penetrance(2), Benign(1)"),
            Some(3)
        );
        assert_eq!(submission_total(""), None);
        assert_eq!(submission_total("."), None);
    }

    #[test]
    fn a_table_that_was_not_checked_is_never_zero() {
        let d = Dir::new("conflicting-skip");
        for (name, body) in [
            (
                "skip.tsv",
                format!("# not checked: run setup.sh --refresh clinvar\n{HEAD}"),
            ),
            (
                "skip-with-rows.tsv",
                format!(
                    "# not checked: run setup.sh --refresh clinvar\n{HEAD}chr22\t100\tC\tT\thet\tNF2\t9900101\t1\tcriteria provided\tPathogenic(2)\t2\t.\t.\t30\t20\tno\n"
                ),
            ),
        ] {
            let p = d.put(name, body);
            let Value::Object(v) = conflicting(&p, false).unwrap() else {
                panic!("not an object")
            };
            assert_eq!(v["checked"], Value::Bool(false), "{name}");
            assert_eq!(
                v["note"],
                Value::Str("not checked: run setup.sh --refresh clinvar".into()),
                "{name}"
            );
            assert_eq!(v["count"], Value::Null, "{name}");
            assert_eq!(v["hits"], Value::Array(vec![]), "{name}");
        }
    }
}
