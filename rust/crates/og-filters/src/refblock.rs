//! `og pgx refblock-fill [--min-gq 20] [--primary VCF] POSITIONS GVCF < expanded.vcf`:
//! PharmCAT's multi-base positions called 0/0 from the gVCF's reference
//! blocks (replaces `bin/pgx_refblock_fill.py`).
//!
//! Step 07 expands the gVCF's reference blocks over PharmCAT's regions
//! with `bcftools convert --gvcf2vcf`, one record per base. At a PharmCAT
//! position whose REF or ALT is longer than one base PharmCAT sets such a
//! record aside, so those alleles are uncallable even where the gVCF shows
//! confident reference over the whole span. This filter writes PharmCAT's
//! own record as 0/0 (INFO flag `PGX_REFBLOCK`) in place of the one-base
//! record at that position, when every base of the REF span lies in
//! confident reference blocks (ALT only `<*>`, `<X>`, `<NON_REF>` or `.`;
//! GT all 0; FILTER PASS or `.`; GQ `--min-gq` or more) and no other gVCF
//! record touches the span. GT is the block's at the first base, GQ the
//! lowest over the span. A summary goes to stderr; exit 2 on unreadable
//! input.
//!
//! PharmCAT ignores FILTER. Both input modes leave out calls that fail
//! FILTER or have GQ below `--min-gq`. An explicit reference call from a
//! regular VCF or an alternate call can lack GQ. Reference calls from the
//! gVCF still need GQ (issue #411). A rejected alternate also blocks any
//! overlapping reference call, including one written by block expansion.
//! `--input-kind vcf` filters an ordinary VCF without synthesizing calls.
//!
//! `--primary VCF` (gVCF input only) reads the VCF the gVCF is the companion
//! of, at PharmCAT's positions. A gVCF call there whose alleles match the
//! VCF's passing call takes the VCF's phased GT and its PS, so a phased VCF
//! keeps its phase when the gVCF beside it is unphased (PharmCAT reads PS
//! since 3.0: two TPMT variants on one copy are *1/*3A, on both copies
//! *3B/*3C). Where the two files call different alleles, or the VCF calls
//! a variant over a reference block, the position is left out, so PharmCAT
//! reads it as missing, and stderr names it. Two REF representations at one
//! position are compared as the changes they make (the bases they share at
//! either end trimmed); when those differ, or a VCF variant that starts
//! before the position covers it and the VCF has no matching call there, the
//! position is left out too. `--held FILE` writes each position left out
//! (`#chrom pos gene reason`), which `og pgx cpic-report --held` shows beside
//! the position in the CPIC report.
//!
//! Fixes against the Python, each with a golden in `tests/parity`:
//! - when the expanded stream had a record at a filled position that was
//!   not a one-base reference block, the Python wrote that record and then
//!   its 0/0 record as well: two records at one position. The gVCF's record
//!   is kept, the fill dropped, and a line says so;
//! - two PharmCAT positions with the same start shared one coverage count,
//!   so a short one could fail on the longer one's bases, or be filled on
//!   the longer one's success. Each position now has its own;
//! - a record after a last line without a newline was glued onto it;
//! - a malformed record on stdin, or a gVCF record without its 8 columns,
//!   was a traceback (exit 1); now a message naming the line, exit 2.

use std::collections::{HashMap, HashSet};
use std::fmt;
use std::io::{self, BufRead, Write};

use og_io::{Lines, Utf8};

use crate::args::{self, ArgError, Spec};

const SPEC: Spec = Spec {
    prog: "og pgx refblock-fill",
    usage: "usage: og pgx refblock-fill [--min-gq N] [--input-kind gvcf|vcf] [--primary VCF] [--held FILE] POSITIONS GVCF < input.vcf > out.vcf\n",
    options: &["--min-gq", "--input-kind", "--primary", "--held"],
    positionals: &["positions", "gvcf"],
    required: &[],
};

pub const MIN_GQ: i128 = 20;
const BLOCK_ALTS: [&str; 4] = ["<*>", "<X>", "<NON_REF>", "."];
const FLAG: &str = "PGX_REFBLOCK";
/// Declares the PGX_REFBLOCK flag and names the command that writes it.
const FLAG_HEADER: &str = "##INFO=<ID=PGX_REFBLOCK,Number=0,Type=Flag,Description=\"0/0 written by og pgx refblock-fill: reference blocks cover the whole REF span\">\n";
const PREFIX: &str = "pgx_refblock_fill";
/// Declares PS for the phase sets `--primary` copies from the VCF.
const PS_HEADER: &str = "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n";
/// Why `--primary` leaves a position out, as `--held` writes it.
pub const HELD_REASON: &str = "the VCF and the gVCF disagree";

/// A PharmCAT position left out because the VCF and the gVCF disagree.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HeldPosition {
    pub gene: String,
    pub chrom: String,
    pub pos: i128,
}

impl fmt::Display for HeldPosition {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}:{}", self.gene, self.chrom, self.pos)
    }
}

/// Why the inputs could not be read.
#[derive(Debug)]
pub enum RefblockError {
    Io(String, io::Error),
    /// A line the filter cannot read: file, line (1-based) and why.
    Line(String, u64, String),
    /// The gVCF's sample columns, when not one.
    Samples(usize),
    NoHeader,
}

impl fmt::Display for RefblockError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            RefblockError::Io(path, e) => write!(f, "{}", crate::os_error(e, path)),
            RefblockError::Line(path, line, why) => write!(f, "{path}:{line}: {why}"),
            RefblockError::Samples(n) => write!(f, "the gVCF must hold one sample, it holds {n}"),
            RefblockError::NoHeader => f.write_str("the gVCF has no #CHROM header line"),
        }
    }
}

/// One PharmCAT position whose REF or an ALT is longer than one base.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Target {
    pub start: i128,
    /// The last base of REF.
    pub end: i128,
    pub id: String,
    pub ref_: String,
    pub alt: String,
    pub gene: String,
}

/// The positions per chromosome (in the order first seen), each list
/// sorted, and how many there are.
pub struct Targets {
    chroms: Vec<(String, Vec<Target>)>,
    index: HashMap<String, usize>,
    pub count: usize,
    /// Every PharmCAT position, one base or longer: its gene (`?` without
    /// one).
    genes: HashMap<(String, i128), String>,
}

impl Targets {
    fn of(&self, chrom: &str) -> Option<&[Target]> {
        self.index.get(chrom).map(|&i| self.chroms[i].1.as_slice())
    }
}

fn lines_of(path: &str) -> Result<Lines<Box<dyn BufRead>>, RefblockError> {
    og_io::open(path)
        .map(|r| Lines::new(r, Utf8::Strict))
        .map_err(|e| RefblockError::Io(path.to_owned(), e))
}

fn int_at(path: &str, line: u64, what: &str, s: &str) -> Result<i128, RefblockError> {
    pycompat::num::parse_int(s).map_err(|_| {
        RefblockError::Line(
            path.to_owned(),
            line,
            format!("{what} {} is not a whole number", crate::py_repr(s)),
        )
    })
}

/// Reads PharmCAT's positions VCF (plain or bgzip).
pub fn read_positions(path: &str) -> Result<Targets, RefblockError> {
    let mut t = Targets {
        chroms: Vec::new(),
        index: HashMap::new(),
        count: 0,
        genes: HashMap::new(),
    };
    let mut number = 0;
    for line in lines_of(path)? {
        let line = line.map_err(|e| RefblockError::Io(path.to_owned(), e))?;
        number += 1;
        if line.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 5 {
            continue;
        }
        let ref_ = c[3];
        let gene = c
            .get(7)
            .and_then(|info| info.split(';').find_map(|kv| kv.strip_prefix("PX=")))
            .unwrap_or_default();
        if let Ok(pos) = pycompat::num::parse_int(c[1]) {
            t.genes
                .entry((c[0].to_owned(), pos))
                .or_insert_with(|| if gene.is_empty() { "?" } else { gene }.to_owned());
        }
        if crate::chars(ref_) == 1 && c[4].split(',').all(|a| crate::chars(a) == 1) {
            continue;
        }
        let start = int_at(path, number, "POS", c[1])?;
        let len = i128::try_from(crate::chars(ref_)).unwrap_or(i128::MAX);
        let target = Target {
            start,
            end: start + len - 1,
            id: c[2].to_owned(),
            ref_: ref_.to_owned(),
            alt: c[4].to_owned(),
            gene: gene.to_owned(),
        };
        let i = *t.index.entry(c[0].to_owned()).or_insert_with(|| {
            t.chroms.push((c[0].to_owned(), Vec::new()));
            t.chroms.len() - 1
        });
        t.chroms[i].1.push(target);
        t.count += 1;
    }
    for (_, v) in &mut t.chroms {
        v.sort();
    }
    Ok(t)
}

/// Why a gVCF record does or does not count as confident reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Block {
    /// A confident reference block (or one-base reference record).
    Confident {
        gq: i128,
    },
    NotConfident,
}

/// A confident reference block: ALT only block alleles, GT all 0, FILTER
/// PASS or `.`, GQ `min_gq` or more.
pub fn block(alt: &str, filter: &str, gt: &str, gq: Option<i128>, min_gq: i128) -> Block {
    let alts_ok = alt.split(',').all(|a| BLOCK_ALTS.contains(&a));
    let gt_ok = gt.split(['/', '|']).all(|a| a == "0");
    match gq {
        Some(gq) if alts_ok && gt_ok && (filter == "." || filter == "PASS") && gq >= min_gq => {
            Block::Confident { gq }
        }
        _ => Block::NotConfident,
    }
}

#[derive(PartialEq, Eq)]
enum Call {
    Reference,
    WeakReference,
    FilteredReference,
    FailedAlternate,
    Other,
}

fn call(c: &[&str], min_gq: i128, from_gvcf: bool) -> Call {
    let (Some(keys), Some(vals)) = (c.get(8), c.get(9)) else {
        return Call::Other;
    };
    let (mut gt, mut gq) = ("", None);
    for (key, value) in keys.split(':').zip(vals.split(':')) {
        match key {
            "GT" => gt = value,
            "GQ" if !matches!(value, "." | "") => gq = Some(value),
            _ => {}
        }
    }
    let weak = gq.is_some_and(|gq| {
        gq.parse::<f64>()
            .map_or(true, |value| !value.is_finite() || value < min_gq as f64)
    });
    let pass = matches!(c[6], "." | "PASS");
    let alleles = || gt.split(['/', '|']);
    if alleles().all(|a| a == "0") {
        if !pass && c[6] != "RefCall" {
            return Call::FilteredReference;
        }
        if weak || (from_gvcf && gq.is_none()) {
            return Call::WeakReference;
        }
        return Call::Reference;
    }
    if (!pass || weak) && alleles().any(|a| a.parse::<u32>().is_ok_and(|n| n > 0)) {
        return Call::FailedAlternate;
    }
    Call::Other
}

/// What the gVCF shows over one target.
#[derive(Debug, Clone)]
struct Coverage {
    /// One bit per base of the REF span.
    covered: Vec<u64>,
    bad: bool,
    gt_at_start: Option<String>,
    min_gq: Option<i128>,
}

impl Coverage {
    fn new(span: usize) -> Self {
        Coverage {
            covered: vec![0; span.div_ceil(64)],
            bad: false,
            gt_at_start: None,
            min_gq: None,
        }
    }

    fn cover(&mut self, from: usize, to: usize) {
        for k in from..=to {
            self.covered[k / 64] |= 1 << (k % 64);
        }
    }

    fn count(&self) -> usize {
        self.covered.iter().map(|w| w.count_ones() as usize).sum()
    }
}

/// `(?:^|;)END=(\d+)` searched in INFO.
fn info_end(info: &str) -> Option<&str> {
    let b = info.as_bytes();
    let mut from = 0;
    while let Some(k) = info[from..].find("END=") {
        let at = from + k;
        if at == 0 || b[at - 1] == b';' {
            let digits = b[at + 4..]
                .iter()
                .take_while(|c| c.is_ascii_digit())
                .count();
            if digits > 0 {
                return Some(&info[at + 4..at + 4 + digits]);
            }
        }
        from = at + 1;
    }
    None
}

/// The gVCF's contig order and, per target that the gVCF shows reference
/// over, its fill: `(chrom index, target index) -> (GT, lowest GQ)`.
type Filled = HashMap<(usize, usize), (String, i128)>;

/// Reference calls overlapping these spans cannot replace the rejected ALT.
type Held = HashMap<String, Vec<(i128, i128)>>;

fn scan_calls(
    path: &str,
    targets: &Targets,
    min_gq: i128,
    from_gvcf: bool,
) -> Result<(Vec<String>, Filled, Held), RefblockError> {
    let mut order: Vec<String> = Vec::new();
    let mut known: HashSet<String> = HashSet::new();
    let mut state: HashMap<(usize, usize), Coverage> = HashMap::new();
    let mut held = Held::new();
    let mut samples = false;
    let mut number = 0;
    let line_err = |line: u64, why: String| RefblockError::Line(path.to_owned(), line, why);
    for line in lines_of(path)? {
        let line = line.map_err(|e| RefblockError::Io(path.to_owned(), e))?;
        number += 1;
        if let Some(rest) = line.strip_prefix("##contig=<ID=") {
            let id: String = rest.chars().take_while(|&c| c != ',' && c != '>').collect();
            if !id.is_empty() && known.insert(id.clone()) {
                order.push(id);
            }
            continue;
        }
        if line.starts_with("##") {
            continue;
        }
        if line.starts_with('#') {
            let n = line.split('\t').count().saturating_sub(9);
            if n != 1 {
                return Err(RefblockError::Samples(n));
            }
            samples = true;
            continue;
        }
        if !samples {
            return Err(RefblockError::NoHeader);
        }
        let c: Vec<&str> = line.split('\t').collect();
        let chrom = c[0];
        if known.insert(chrom.to_owned()) {
            order.push(chrom.to_owned());
        }
        if c.len() < 8 {
            if from_gvcf && !targets.index.contains_key(chrom) {
                continue;
            }
            return Err(line_err(
                number,
                format!("a record with {} columns, not 8 or more", c.len()),
            ));
        }
        let pos = int_at(path, number, "POS", c[1])?;
        let end = match info_end(c[7]) {
            Some(e) => int_at(path, number, "END", e)?,
            None => pos + i128::try_from(crate::chars(c[3])).unwrap_or(i128::MAX) - 1,
        };
        if call(&c, min_gq, from_gvcf) == Call::FailedAlternate {
            held.entry(chrom.to_owned()).or_default().push((pos, end));
        }
        let Some(ci) = targets.index.get(chrom).copied().filter(|_| from_gvcf) else {
            continue;
        };
        let ts = targets.of(chrom).unwrap_or_default();
        // Targets are sorted by start: those starting at or before END,
        // and ending at or after POS, overlap the record.
        let upto = ts.partition_point(|t| t.start <= end);
        let hits: Vec<usize> = (0..upto).filter(|&j| ts[j].end >= pos).collect();
        if hits.is_empty() {
            continue;
        }
        let mut fmt: HashMap<&str, &str> = HashMap::new();
        if let (Some(keys), Some(vals)) = (c.get(8), c.get(9)) {
            for (k, v) in keys.split(':').zip(vals.split(':')) {
                fmt.insert(k, v);
            }
        }
        let gt = fmt.get("GT").copied().unwrap_or(".");
        let gq = fmt.get("GQ").and_then(|g| pycompat::num::parse_int(g).ok());
        let kind = block(c[4], c[6], gt, gq, min_gq);
        for j in hits {
            let t = &ts[j];
            let span = usize::try_from(t.end - t.start + 1).unwrap_or(0);
            let s = state.entry((ci, j)).or_insert_with(|| Coverage::new(span));
            let Block::Confident { gq } = kind else {
                s.bad = true;
                continue;
            };
            let (lo, hi) = (pos.max(t.start), end.min(t.end));
            if lo <= hi {
                // Both inside the span: lo >= start and hi <= end.
                let off = |x: i128| usize::try_from(x - t.start).unwrap_or(0);
                s.cover(off(lo), off(hi));
            }
            if lo == t.start {
                s.gt_at_start = Some(gt.to_owned());
            }
            s.min_gq = Some(s.min_gq.map_or(gq, |m| m.min(gq)));
        }
    }
    if !samples {
        return Err(RefblockError::NoHeader);
    }
    let mut ok = Filled::new();
    for ((ci, j), s) in state {
        let t = &targets.chroms[ci].1[j];
        let span = usize::try_from(t.end - t.start + 1).unwrap_or(0);
        let covered = s.count();
        if let (false, Some(gt), Some(gq)) = (s.bad, s.gt_at_start, s.min_gq)
            && covered == span
            && !gt.is_empty()
        {
            ok.insert((ci, j), (gt, gq));
        }
    }
    // The source is position-sorted. Merge overlaps so both starts and ends
    // are ordered when we look up a reference record in the expanded stream.
    for spans in held.values_mut() {
        spans.sort_unstable();
        let mut merged: Vec<(i128, i128)> = Vec::new();
        for (start, end) in spans.drain(..) {
            if let Some(last) = merged.last_mut()
                && start <= last.1
            {
                last.1 = last.1.max(end);
            } else {
                merged.push((start, end));
            }
        }
        *spans = merged;
    }
    Ok((order, ok, held))
}

/// A passing call of the primary VCF at a PharmCAT position.
#[derive(Debug, Clone)]
struct Primary {
    ref_: String,
    /// The sequence of each allele of GT, in GT's order.
    alleles: Vec<String>,
    /// GT is phased (`|`) and holds more than one allele.
    phased: bool,
    ps: Option<String>,
}

impl Primary {
    fn variant(&self) -> bool {
        self.alleles.iter().any(|a| *a != self.ref_)
    }
}

/// The primary VCF's calls per PharmCAT position. A position with more
/// than one record holds `None`: which one to trust is unclear, so it is
/// not compared.
type Primaries = HashMap<(String, i128), Option<Primary>>;

/// The GT of a sample as allele sequences, with whether it is phased, or
/// `None` for a missing allele or an index with no allele.
fn gt_alleles(ref_: &str, alt: &str, gt: &str) -> Option<(Vec<String>, bool)> {
    let alts: Vec<&str> = alt.split(',').collect();
    let mut out = Vec::new();
    for a in gt.split(['/', '|']) {
        let k: usize = a.parse().ok()?;
        if k == 0 {
            out.push(ref_.to_owned());
        } else {
            let seq = alts.get(k - 1).copied().filter(|s| *s != ".")?;
            out.push(seq.to_owned());
        }
    }
    let phased = out.len() > 1 && gt.contains('|') && !gt.contains('/');
    Some((out, phased))
}

/// FORMAT keys and the sample's values, paired.
fn sample(c: &[&str]) -> Option<Vec<(String, String)>> {
    let (keys, vals) = (c.get(8)?, c.get(9)?);
    let mut vals = vals.split(':');
    Some(
        keys.split(':')
            .map(|k| (k.to_owned(), vals.next().unwrap_or(".").to_owned()))
            .collect(),
    )
}

/// The primary VCF's calls at PharmCAT positions, and the PharmCAT
/// positions inside a passing alternate call of the VCF that starts before
/// them or at them (its REF, or its INFO END when that reaches further): a
/// deletion that starts one base before a position removes it, so a gVCF
/// reference block there is not the sample's genotype.
fn read_primary(
    path: &str,
    targets: &Targets,
    min_gq: i128,
) -> Result<(Primaries, Spanned), RefblockError> {
    let mut out = Primaries::new();
    let mut spans: HashMap<String, Vec<(i128, i128)>> = HashMap::new();
    let mut number = 0;
    for line in lines_of(path)? {
        let line = line.map_err(|e| RefblockError::Io(path.to_owned(), e))?;
        number += 1;
        if line.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 10 {
            continue;
        }
        let pos = int_at(path, number, "POS", c[1])?;
        let key = (c[0].to_owned(), pos);
        // Only a call that passes FILTER and the GQ floor is compared.
        if !matches!(call(&c, min_gq, false), Call::Reference | Call::Other) {
            continue;
        }
        let fields = sample(&c).unwrap_or_default();
        let get = |k: &str| fields.iter().find(|(f, _)| f == k).map(|(_, v)| v.as_str());
        let Some((alleles, phased)) = get("GT").and_then(|gt| gt_alleles(c[3], c[4], gt)) else {
            continue;
        };
        if alleles.iter().any(|a| a != c[3]) {
            let end = c[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("END="))
                .and_then(|e| e.parse::<i128>().ok())
                .unwrap_or(0)
                .max(pos + crate::chars(c[3]) as i128 - 1);
            spans.entry(c[0].to_owned()).or_default().push((pos, end));
        }
        if !targets.genes.contains_key(&key) {
            continue;
        }
        let ps = get("PS")
            .filter(|v| !matches!(*v, "." | ""))
            .map(str::to_owned);
        let p = Primary {
            ref_: c[3].to_owned(),
            alleles,
            phased,
            ps,
        };
        out.entry(key).and_modify(|e| *e = None).or_insert(Some(p));
    }
    let inside = |strictly: bool| -> HashSet<(String, i128)> {
        targets
            .genes
            .keys()
            .filter(|(chrom, at)| {
                spans.get(chrom).is_some_and(|s| {
                    s.iter().any(|&(start, end)| {
                        start <= *at && *at <= end && !(strictly && start == *at)
                    })
                })
            })
            .cloned()
            .collect()
    };
    Ok((
        out,
        Spanned {
            any: inside(false),
            before: inside(true),
        },
    ))
}

/// The PharmCAT positions inside a passing alternate call of the primary
/// VCF: one that starts at or before them (`any`), and one that starts
/// before them (`before`).
#[derive(Default)]
struct Spanned {
    any: HashSet<(String, i128)>,
    before: HashSet<(String, i128)>,
}

/// An allele as the change it makes from `ref_`, the bases the two share at
/// the end trimmed and then those at the start, keeping one base each: two
/// REF representations of one change give the same key (`CAT>CT` and
/// `CA>C`). `None` for the reference allele.
fn change(ref_: &str, allele: &str) -> Option<(usize, String, String)> {
    if allele == ref_ {
        return None;
    }
    let (mut r, mut a) = (ref_.as_bytes(), allele.as_bytes());
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    let mut at = 0;
    while r.len() > 1 && a.len() > 1 && r[0] == a[0] {
        r = &r[1..];
        a = &a[1..];
        at += 1;
    }
    Some((
        at,
        String::from_utf8_lossy(r).into_owned(),
        String::from_utf8_lossy(a).into_owned(),
    ))
}

/// The changes of a genotype's alleles, sorted: equal for one genotype
/// written with two REF representations at one position.
fn changes(ref_: &str, alleles: &[String]) -> Vec<Option<(usize, String, String)>> {
    let mut out: Vec<_> = alleles.iter().map(|a| change(ref_, a)).collect();
    out.sort();
    out
}

/// A gVCF record with its own phase dropped: GT unphased, PS missing.
/// `None` when the record has no phased GT.
fn unphase(c: &[&str]) -> Option<String> {
    let fields = sample(c)?;
    let gt = fields
        .iter()
        .find(|(k, _)| k == "GT")
        .map(|(_, v)| v.as_str())?;
    if !gt.contains('|') {
        return None;
    }
    let values: Vec<String> = fields
        .iter()
        .map(|(k, v)| match k.as_str() {
            "GT" => v.replace('|', "/"),
            "PS" => ".".to_owned(),
            _ => v.clone(),
        })
        .collect();
    let mut cols: Vec<String> = c[..9].iter().map(|x| (*x).to_owned()).collect();
    cols.push(values.join(":"));
    cols.extend(c[10..].iter().map(|x| (*x).to_owned()));
    Some(cols.join("\t") + "\n")
}

/// What the primary VCF makes of one record of the stream.
enum Overlay {
    Keep,
    Phase(String),
    Conflict,
}

fn overlay(c: &[&str], p: Option<&Primary>) -> Overlay {
    let Some(p) = p else {
        return Overlay::Keep;
    };
    let Some(mut fields) = sample(c) else {
        return Overlay::Keep;
    };
    let Some((alleles, _)) = fields
        .iter()
        .find(|(k, _)| k == "GT")
        .and_then(|(_, gt)| gt_alleles(c[3], c[4], gt))
    else {
        return Overlay::Keep;
    };
    if p.ref_ != c[3] {
        // Another REF representation at the position: the two agree only
        // when their alleles make the same changes. A gVCF SNV where the
        // VCF calls a deletion or an MNV is not the VCF's call.
        return if changes(c[3], &alleles) == changes(&p.ref_, &p.alleles) {
            Overlay::Keep
        } else {
            Overlay::Conflict
        };
    }
    let (mut a, mut b) = (alleles.clone(), p.alleles.clone());
    a.sort();
    b.sort();
    if a != b {
        return Overlay::Conflict;
    }
    if !p.phased {
        return Overlay::Keep;
    }
    let alts: Vec<&str> = c[4].split(',').collect();
    let index = |seq: &str| {
        if seq == c[3] {
            Some(0)
        } else {
            alts.iter().position(|x| *x == seq).map(|i| i + 1)
        }
    };
    let Some(gt) = p
        .alleles
        .iter()
        .map(|seq| index(seq).map(|i| i.to_string()))
        .collect::<Option<Vec<_>>>()
    else {
        return Overlay::Keep;
    };
    let ps = p.ps.clone().unwrap_or_else(|| ".".to_owned());
    for (k, v) in &mut fields {
        if k == "GT" {
            *v = gt.join("|");
        } else if k == "PS" {
            v.clone_from(&ps);
        }
    }
    if p.ps.is_some() && !fields.iter().any(|(k, _)| k == "PS") {
        fields.push(("PS".to_owned(), ps));
    }
    let mut cols: Vec<String> = c[..8].iter().map(|x| (*x).to_owned()).collect();
    cols.push(
        fields
            .iter()
            .map(|(k, _)| k.as_str())
            .collect::<Vec<_>>()
            .join(":"),
    );
    cols.push(
        fields
            .iter()
            .map(|(_, v)| v.as_str())
            .collect::<Vec<_>>()
            .join(":"),
    );
    cols.extend(c[10..].iter().map(|x| (*x).to_owned()));
    Overlay::Phase(cols.join("\t") + "\n")
}

/// A 0/0 record to write: its place in the stream, the line and its label
/// in the summary.
#[derive(Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Fill {
    key: (usize, i128),
    line: String,
    label: String,
}

/// What [`run`] wrote: the labels of the records it filled, the positions
/// where it kept the stream's own record instead, and the reference calls
/// below the GQ floor it left out (how many, and the labels of those at
/// PharmCAT positions).
#[derive(Debug, Default)]
pub struct Outcome {
    pub filled: Vec<String>,
    pub kept: Vec<String>,
    pub weak: usize,
    pub weak_at: Vec<String>,
    pub rejected_alternates: usize,
    pub filtered_references: usize,
    pub held_references: usize,
    /// Calls that took the primary VCF's phase (`--primary`).
    pub phased: usize,
    /// Positions where the primary VCF and the gVCF disagree, left out.
    pub conflicts: Vec<HeldPosition>,
    /// gVCF calls whose own phase was dropped: the primary VCF is the only
    /// source of phase once it phases a call (`--primary`).
    pub unphased: usize,
}

/// Fills the expanded VCF from `input` into `out`.
pub fn run(
    positions: &str,
    gvcf: &str,
    min_gq: i128,
    input: impl BufRead,
    out: impl Write,
) -> Result<(usize, Outcome), RefblockError> {
    filter(positions, gvcf, None, min_gq, true, input, out)
}

fn filter(
    positions: &str,
    calls: &str,
    primary: Option<&str>,
    min_gq: i128,
    from_gvcf: bool,
    input: impl BufRead,
    mut out: impl Write,
) -> Result<(usize, Outcome), RefblockError> {
    let targets = read_positions(positions)?;
    let (order, ok, held) = scan_calls(calls, &targets, min_gq, from_gvcf)?;
    let (primaries, spanned) = match primary {
        Some(path) => {
            let (p, s) = read_primary(path, &targets, min_gq)?;
            (Some(p), s)
        }
        None => (None, Spanned::default()),
    };
    // Phase sets of two independently phased files share one number space:
    // the same PS in both does not put two calls on one copy. Once the VCF
    // phases a call, it is the only source of phase.
    let primary_phase = primaries
        .as_ref()
        .is_some_and(|m| m.values().flatten().any(|p| p.phased));
    let primary_at = |chrom: &str, pos: i128| {
        primaries
            .as_ref()
            .and_then(|m| m.get(&(chrom.to_owned(), pos)))
            .and_then(Option::as_ref)
    };
    let label_at = |chrom: &str, pos: i128| HeldPosition {
        gene: targets
            .genes
            .get(&(chrom.to_owned(), pos))
            .map_or("?", String::as_str)
            .to_owned(),
        chrom: chrom.to_owned(),
        pos,
    };
    let mut conflicts: Vec<HeldPosition> = Vec::new();
    let rank: HashMap<&str, usize> = order
        .iter()
        .enumerate()
        .map(|(i, c)| (c.as_str(), i))
        .collect();
    let mut fills = Vec::new();
    for (ci, (chrom, ts)) in targets.chroms.iter().enumerate() {
        for (j, t) in ts.iter().enumerate() {
            if let Some((gt, gq)) = ok.get(&(ci, j)) {
                // The VCF calls a variant where the gVCF shows reference,
                // or a VCF variant that starts before reaches this position.
                if primary_at(chrom, t.start).is_some_and(Primary::variant)
                    || spanned.any.contains(&(chrom.clone(), t.start))
                {
                    conflicts.push(label_at(chrom, t.start));
                    continue;
                }
                fills.push(Fill {
                    key: (
                        rank.get(chrom.as_str()).copied().unwrap_or(rank.len()),
                        t.start,
                    ),
                    line: format!(
                        "{chrom}\t{}\t{}\t{}\t{}\t.\tPASS\t{FLAG}\tGT:GQ\t{gt}:{gq}\n",
                        t.start, t.id, t.ref_, t.alt
                    ),
                    label: format!(
                        "{} {chrom}:{}",
                        if t.gene.is_empty() { "?" } else { &t.gene },
                        t.start
                    ),
                });
            }
        }
    }
    fills.sort();

    let stdin_name = "<stdin>";
    let w = |e| RefblockError::Io("<stdout>".to_owned(), e);
    let mut outcome = Outcome {
        conflicts,
        ..Outcome::default()
    };
    let mut ps_header = false;
    // The key of the last record written as it was: a fill at that key
    // would be a second record at one position.
    let mut kept_key = None;
    // Whether the last line written ended without a newline.
    let mut open_line = false;
    let emit = |f: &Fill,
                kept_key: Option<(usize, i128)>,
                open_line: &mut bool,
                out: &mut dyn Write,
                o: &mut Outcome|
     -> io::Result<()> {
        if kept_key == Some(f.key) {
            o.kept.push(
                f.label
                    .split_once(' ')
                    .map_or(&*f.label, |(_, p)| p)
                    .to_owned(),
            );
            return Ok(());
        }
        if *open_line {
            out.write_all(b"\n")?;
            *open_line = false;
        }
        out.write_all(f.line.as_bytes())?;
        o.filled.push(f.label.clone());
        Ok(())
    };
    let mut lines = crate::TextLines::stdin(input);
    let mut line = String::new();
    let mut i = 0;
    let mut number = 0;
    while lines
        .read_line(&mut line)
        .map_err(|e| RefblockError::Io(stdin_name.to_owned(), e))?
    {
        number += 1;
        if line.starts_with('#') {
            ps_header |= line.starts_with("##FORMAT=<ID=PS,");
            if from_gvcf && line.starts_with("#CHROM") {
                if primaries.is_some() && !ps_header {
                    out.write_all(PS_HEADER.as_bytes()).map_err(w)?;
                }
                out.write_all(FLAG_HEADER.as_bytes()).map_err(w)?;
            }
            out.write_all(line.as_bytes()).map_err(w)?;
            open_line = !line.ends_with('\n');
            continue;
        }
        let c: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        let short = |need: usize| {
            RefblockError::Line(
                stdin_name.to_owned(),
                number,
                format!("a record with {} columns, not {need} or more", c.len()),
            )
        };
        if c.len() < 2 {
            return Err(short(2));
        }
        let key = (
            rank.get(c[0]).copied().unwrap_or(rank.len()),
            int_at(stdin_name, number, "POS", c[1])?,
        );
        while i < fills.len() && fills[i].key < key {
            emit(&fills[i], kept_key, &mut open_line, &mut out, &mut outcome).map_err(w)?;
            i += 1;
        }
        if i < fills.len() && fills[i].key == key && c.len() < 5 {
            return Err(short(5));
        }
        let call = call(&c, min_gq, from_gvcf);
        if call == Call::FailedAlternate {
            outcome.rejected_alternates += 1;
            // Keep this position occupied even if the expanded stream and
            // the source used to prepare the fills disagree about the ALT.
            kept_key = Some(key);
            continue;
        }
        if call == Call::Reference
            && held.get(c[0]).is_some_and(|spans| {
                let i = spans.partition_point(|&(_, end)| end < key.1);
                let end = key.1 + c[3].len() as i128 - 1;
                spans.get(i).is_some_and(|&(start, _)| start <= end)
            })
        {
            outcome.held_references += 1;
            continue;
        }
        if i < fills.len()
            && fills[i].key == key
            && crate::chars(c[3]) == 1
            && BLOCK_ALTS.contains(&c[4])
        {
            // The block record is dropped, and its fill waits for the first
            // record past this position (or the end): a gVCF record at this
            // position that is not a block, before or after this one, is
            // kept instead of it, so one position never gets two records.
            continue;
        }
        if call == Call::FilteredReference {
            outcome.filtered_references += 1;
            continue;
        }
        if call == Call::WeakReference {
            // A reference call below the floor: left out, so PharmCAT reads
            // the position as missing, as it reads a ./. block.
            outcome.weak += 1;
            if let Some(gene) = targets.genes.get(&(c[0].to_owned(), key.1)) {
                outcome.weak_at.push(format!("{gene} {}:{}", c[0], key.1));
            }
            continue;
        }
        if c.len() >= 10 {
            let reference = call == Call::Reference;
            let at = (c[0].to_owned(), key.1);
            // A gVCF alternate under a VCF variant that starts before it,
            // with no VCF call here to match: the two files disagree too.
            let uncovered =
                !reference && spanned.before.contains(&at) && primary_at(c[0], key.1).is_none();
            if (reference && spanned.any.contains(&at)) || uncovered {
                let label = label_at(c[0], key.1);
                if !outcome.conflicts.contains(&label) {
                    outcome.conflicts.push(label);
                }
                kept_key = Some(key);
                continue;
            }
            match overlay(&c, primary_at(c[0], key.1)) {
                Overlay::Keep => {}
                Overlay::Phase(phased) => {
                    outcome.phased += 1;
                    out.write_all(phased.as_bytes()).map_err(w)?;
                    open_line = false;
                    kept_key = Some(key);
                    continue;
                }
                Overlay::Conflict => {
                    let label = label_at(c[0], key.1);
                    if !outcome.conflicts.contains(&label) {
                        outcome.conflicts.push(label);
                    }
                    // Occupied: no fill is written here either.
                    kept_key = Some(key);
                    continue;
                }
            }
        }
        if primary_phase
            && c.len() >= 10
            && let Some(unphased) = unphase(&c)
        {
            outcome.unphased += 1;
            out.write_all(unphased.as_bytes()).map_err(w)?;
            open_line = false;
            kept_key = Some(key);
            continue;
        }
        out.write_all(line.as_bytes()).map_err(w)?;
        open_line = !line.ends_with('\n');
        kept_key = Some(key);
    }
    for f in &fills[i..] {
        emit(f, kept_key, &mut open_line, &mut out, &mut outcome).map_err(w)?;
    }
    out.flush().map_err(w)?;
    Ok((targets.count, outcome))
}

/// `og pgx refblock-fill`: exit 0, or 2 for a usage error or unreadable
/// input.
pub fn cli(argv: &[String]) -> u8 {
    type Parsed = (String, String, Option<String>, Option<String>, i128, bool);
    let parse = || -> Result<Parsed, ArgError> {
        let a = args::parse(&SPEC, argv)?;
        let min_gq = a.typed("--min-gq", MIN_GQ, "int", args::int)?;
        let from_gvcf = match a.get("--input-kind") {
            None | Some("gvcf") => true,
            Some("vcf") => false,
            Some(_) => return Err(ArgError::Usage("--input-kind must be gvcf or vcf".into())),
        };
        let primary = a.get("--primary").map(str::to_owned);
        if primary.is_some() && !from_gvcf {
            return Err(ArgError::Usage(
                "--primary needs --input-kind gvcf: the VCF input is the primary".into(),
            ));
        }
        Ok((
            a.pos[0].clone(),
            a.pos[1].clone(),
            primary,
            a.get("--held").map(str::to_owned),
            min_gq,
            from_gvcf,
        ))
    };
    let (positions, calls, primary, held, min_gq, from_gvcf) = match parse() {
        Ok(p) => p,
        Err(e) => return args::report(&SPEC, &e),
    };
    let stdin = io::stdin().lock();
    let stdout = io::BufWriter::with_capacity(1 << 16, io::stdout().lock());
    match filter(
        &positions,
        &calls,
        primary.as_deref(),
        min_gq,
        from_gvcf,
        stdin,
        stdout,
    ) {
        Ok((n, o)) => {
            for p in &o.kept {
                eprintln!(
                    "{PREFIX}: kept the gVCF's record at {p} (not a reference block), not a 0/0 record beside it"
                );
            }
            let list = if o.filled.is_empty() {
                String::new()
            } else {
                format!(": {}", o.filled.join(", "))
            };
            if from_gvcf {
                eprintln!(
                    "{PREFIX}: {} of {n} PharmCAT positions longer than one base called 0/0 from reference blocks with GQ >= {min_gq}{list}; the others stay as the gVCF has them (a variant call, or missing)",
                    o.filled.len()
                );
            }
            if o.weak > 0 {
                let at = if o.weak_at.is_empty() {
                    "; none at a PharmCAT position".to_owned()
                } else {
                    format!("; at PharmCAT positions: {}", o.weak_at.join(", "))
                };
                eprintln!(
                    "{PREFIX}: {} reference calls with GQ below {min_gq} (or none) left out, so PharmCAT reads them as missing{at}",
                    o.weak
                );
            }
            if o.filtered_references > 0 {
                eprintln!(
                    "{PREFIX}: {} reference calls rejected by FILTER",
                    o.filtered_references
                );
            }
            if o.rejected_alternates > 0 || o.held_references > 0 {
                eprintln!(
                    "{PREFIX}: {} alternate calls rejected by FILTER or GQ < {min_gq}; {} overlapping reference calls withheld",
                    o.rejected_alternates, o.held_references
                );
            }
            if primary.is_some() {
                eprintln!(
                    "{PREFIX}: {} gVCF calls took the phase (GT and PS) of the VCF's matching call",
                    o.phased
                );
                if o.unphased > 0 {
                    eprintln!(
                        "{PREFIX}: {} gVCF calls lost their own phase: the VCF is the only source of phase, and a gVCF phase set is not the VCF's",
                        o.unphased
                    );
                }
            }
            if !o.conflicts.is_empty() {
                eprintln!(
                    "{PREFIX}: WARNING: the VCF and the gVCF call different alleles at {} PharmCAT positions, left out so PharmCAT reads them as missing: {}",
                    o.conflicts.len(),
                    o.conflicts
                        .iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join(", ")
                );
            }
            if let Some(path) = &held {
                // Every run writes the file, so an old one never outlives it.
                let mut text = String::from("#chrom\tpos\tgene\treason\n");
                for h in &o.conflicts {
                    text.push_str(&format!(
                        "{}\t{}\t{}\t{HELD_REASON}\n",
                        h.chrom, h.pos, h.gene
                    ));
                }
                if let Err(e) = std::fs::write(path, text) {
                    eprintln!("{PREFIX}: cannot write {path}: {e}");
                    return 2;
                }
            }
            0
        }
        Err(e) => {
            eprintln!("{PREFIX}: ERROR: {e}");
            2
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn red_first_a_block_at_the_floor_counts() {
        assert_eq!(
            block("<*>", "PASS", "0/0", Some(20), 20),
            Block::Confident { gq: 20 }
        );
        assert_eq!(
            block("<*>", "PASS", "0/0", Some(19), 20),
            Block::NotConfident
        );
        assert_eq!(
            block("<NON_REF>,.", ".", "0", Some(30), 20),
            Block::Confident { gq: 30 }
        );
        assert_eq!(
            block("<*>", "PASS", "./.", Some(30), 20),
            Block::NotConfident
        );
        assert_eq!(
            block("<*>", "LowGQ", "0/0", Some(30), 20),
            Block::NotConfident
        );
        assert_eq!(
            block("T,<*>", "PASS", "0/0", Some(30), 20),
            Block::NotConfident
        );
        assert_eq!(block("<*>", "PASS", "0|0", None, 20), Block::NotConfident);
    }

    #[test]
    fn end_is_read_as_the_python_regex_reads_it() {
        assert_eq!(info_end("END=12;X=1"), Some("12"));
        assert_eq!(info_end("XEND=5;END=7x"), Some("7"));
        assert_eq!(info_end("END=;END=9"), Some("9"));
        assert_eq!(info_end("BLOCKEND=4"), None);
    }

    #[test]
    fn coverage_counts_each_base_once() {
        let mut c = Coverage::new(70);
        c.cover(0, 9);
        c.cover(5, 69);
        assert_eq!(c.count(), 70);
    }
}
