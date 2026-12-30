//! `og pgx refblock-fill [--min-gq 20] POSITIONS GVCF < expanded.vcf`:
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
//! GT all 0; FILTER PASS or `.`; GQ `--min-gq` or more; read depth
//! [`MIN_DP`] or more, MIN_DP for a block, else DP), or in one-site 0/0
//! calls that cover their own base only (FILTER PASS, `.` or `RefCall`
//! whatever the ALT, as a DeepVariant RefCall writes it; the same GQ and
//! depth), and no other gVCF record touches the span. GT is the block's at the first base, GQ the
//! lowest over the span. A summary goes to stderr; exit 2 on unreadable
//! input.
//!
//! PharmCAT ignores FILTER. Both input modes leave out calls that fail
//! FILTER or have GQ below `--min-gq`. An explicit reference call from a
//! regular VCF or an alternate call can lack GQ. Reference calls from the
//! gVCF still need GQ (issue #411), and a read depth of [`MIN_DP`] or more:
//! DeepVariant writes 0/0 blocks even where it saw few or no reads, so a
//! reference call without that depth is left out too. A rejected alternate
//! also blocks any overlapping reference call, including one written by
//! block expansion.
//! `--input-kind vcf` filters an ordinary VCF without synthesizing calls.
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
//! - a malformed record on stdin or in the gVCF, such as one without the 8
//!   columns every VCF record has, was a traceback (exit 1); now a message
//!   naming the line, exit 2.

use std::collections::{HashMap, HashSet};
use std::fmt;
use std::io::{self, BufRead, Write};

use og_io::{Lines, Utf8};

use crate::args::{self, ArgError, Spec};

const SPEC: Spec = Spec {
    prog: "og pgx refblock-fill",
    usage: "usage: og pgx refblock-fill [--min-gq N] [--input-kind gvcf|vcf] POSITIONS GVCF < input.vcf > out.vcf\n",
    options: &["--min-gq", "--input-kind"],
    positionals: &["positions", "gvcf"],
    required: &[],
};

pub const MIN_GQ: i128 = 20;
/// The read depth a gVCF reference call needs: FORMAT/MIN_DP for a block,
/// else FORMAT/DP. The same floor as the PRS and imputation sites
/// (`scripts/lib/gvcf-panel-sites.sh`).
pub const MIN_DP: i128 = 10;
const BLOCK_ALTS: [&str; 4] = ["<*>", "<X>", "<NON_REF>", "."];
const FLAG: &str = "PGX_REFBLOCK";
/// Declares the PGX_REFBLOCK flag and names the command that writes it.
const FLAG_HEADER: &str = "##INFO=<ID=PGX_REFBLOCK,Number=0,Type=Flag,Description=\"0/0 written by og pgx refblock-fill: reference blocks cover the whole REF span\">\n";
const PREFIX: &str = "pgx_refblock_fill";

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

/// A confident reference record: GT all 0, GQ `min_gq` or more, read depth
/// `depth` [`MIN_DP`] or more, and either a block (ALT only block alleles,
/// FILTER PASS or `.`) or a `single_site` call, judged as the one-base path
/// judges it: FILTER PASS, `.` or `RefCall`, whatever its ALT (a DeepVariant
/// RefCall names the candidate it rejected, as in `A,<*>`). A single-site
/// call covers its own base only.
pub fn block(
    alt: &str,
    filter: &str,
    gt: &str,
    gq: Option<i128>,
    depth: Option<i128>,
    single_site: bool,
    min_gq: i128,
) -> Block {
    let shape_ok = if single_site {
        matches!(filter, "." | "PASS" | "RefCall")
    } else {
        alt.split(',').all(|a| BLOCK_ALTS.contains(&a)) && matches!(filter, "." | "PASS")
    };
    let gt_ok = gt.split(['/', '|']).all(|a| a == "0");
    let deep = depth.is_some_and(|d| d >= MIN_DP);
    match gq {
        Some(gq) if shape_ok && gt_ok && deep && gq >= min_gq => Block::Confident { gq },
        _ => Block::NotConfident,
    }
}

/// The sample's own filter (FORMAT/FT) failed: a value other than `PASS`
/// or missing. VCF keeps it apart from the site FILTER, so a PASS site can
/// still hold a genotype its caller rejected.
fn sample_failed(ft: Option<&str>) -> bool {
    ft.is_some_and(|ft| !matches!(ft, "" | "." | "PASS"))
}

/// A record's read depth: FORMAT/MIN_DP, the lowest over a block. A
/// single-site call (no block over more than its own base) without one, such
/// as a DeepVariant RefCall, gives FORMAT/DP instead; a block over more bases
/// never does, as its DP need not hold at every base.
fn depth_of(min_dp: Option<&str>, dp: Option<&str>, single_site: bool) -> Option<i128> {
    let num = |v: Option<&str>| {
        v.filter(|v| !matches!(*v, "." | ""))
            .and_then(|v| pycompat::num::parse_int(v).ok())
    };
    num(min_dp).or_else(|| if single_site { num(dp) } else { None })
}

/// A record's GQ, MIN_DP and DP as written: the FORMAT values with one
/// number each, which `bcftools convert --gvcf2vcf` copies onto every base
/// of a block and `--trim-alt-alleles` leaves as they are. A base of the
/// expanded stream that came from a block carries the block's.
type DepthMark = [Option<String>; 3];

fn depth_mark(c: &[&str]) -> DepthMark {
    let (Some(keys), Some(vals)) = (c.get(8), c.get(9)) else {
        return [None, None, None];
    };
    let get = |name: &str| {
        keys.split(':')
            .zip(vals.split(':'))
            .find_map(|(k, v)| (k == name).then(|| v.to_owned()))
    };
    [get("GQ"), get("MIN_DP"), get("DP")]
}

/// The gVCF's reference blocks over more than one base (ALT only block
/// alleles, GT all 0), per contig: their span, whether their MIN_DP meets
/// [`MIN_DP`], and their [`DepthMark`]. The expanded stream writes one
/// record per base of such a block, with the block's FORMAT and no END, so
/// a base from one is judged by the block's MIN_DP alone. Each contig's
/// blocks are sorted by start once read, beside the running maximum of
/// their ends, so a lookup walks back only over blocks that can still reach
/// the position.
type Blocks = HashMap<String, (Vec<(i128, i128, bool, DepthMark)>, Vec<i128>)>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BlockDepth {
    Deep,
    Shallow,
    Ambiguous,
}

/// The depth a record of the expanded stream at `pos` takes from the block
/// it came from: `None` when no reference block over `pos` has the record's
/// [`DepthMark`] (a single-site call, such as a RefCall inside a block's
/// span, judged by its own depth). Two reference blocks over one base leave
/// it ambiguous which one the record came from, so that record is held.
fn block_depth(blocks: &Blocks, chrom: &str, pos: i128, mark: &DepthMark) -> Option<BlockDepth> {
    let (spans, reach) = blocks.get(chrom)?;
    let mut k = spans.partition_point(|(start, ..)| *start <= pos);
    let (mut over, mut from) = (0, None);
    while k > 0 && reach[k - 1] >= pos {
        k -= 1;
        let (_, end, deep, block_mark) = &spans[k];
        if *end >= pos {
            over += 1;
            if block_mark == mark {
                from = Some(*deep);
            }
        }
    }
    let deep = from?;
    Some(if over == 1 {
        if deep {
            BlockDepth::Deep
        } else {
            BlockDepth::Shallow
        }
    } else {
        BlockDepth::Ambiguous
    })
}

#[derive(PartialEq, Eq)]
enum Call {
    Reference,
    WeakReference,
    /// A gVCF reference call with read depth below [`MIN_DP`], or none.
    ShallowReference,
    /// A reference call that could have come from more than one block.
    AmbiguousReference,
    FilteredReference,
    FailedAlternate,
    Other,
}

/// `block` is [`block_depth`] at the record's position, for a record of the
/// expanded stream; `None` reads the record as a single-site call.
fn call(c: &[&str], min_gq: i128, from_gvcf: bool, block: Option<BlockDepth>) -> Call {
    let (Some(keys), Some(vals)) = (c.get(8), c.get(9)) else {
        return Call::Other;
    };
    let (mut gt, mut gq, mut ft, mut min_dp, mut dp) = ("", None, None, None, None);
    for (key, value) in keys.split(':').zip(vals.split(':')) {
        match key {
            "GT" => gt = value,
            "GQ" if !matches!(value, "." | "") => gq = Some(value),
            "FT" => ft = Some(value),
            "MIN_DP" => min_dp = Some(value),
            "DP" => dp = Some(value),
            _ => {}
        }
    }
    let sample_ok = !sample_failed(ft);
    let weak = gq.is_some_and(|gq| {
        gq.parse::<f64>()
            .map_or(true, |value| !value.is_finite() || value < min_gq as f64)
    });
    let pass = matches!(c[6], "." | "PASS");
    let alleles = || gt.split(['/', '|']);
    if alleles().all(|a| a == "0") {
        if (!pass && c[6] != "RefCall") || !sample_ok {
            return Call::FilteredReference;
        }
        if weak || (from_gvcf && gq.is_none()) {
            return Call::WeakReference;
        }
        let deep = match block {
            Some(BlockDepth::Deep) => true,
            Some(BlockDepth::Shallow) => false,
            Some(BlockDepth::Ambiguous) => return Call::AmbiguousReference,
            None => depth_of(min_dp, dp, true).is_some_and(|d| d >= MIN_DP),
        };
        if from_gvcf && !deep {
            return Call::ShallowReference;
        }
        return Call::Reference;
    }
    // A partial reference call (`0/.`) whose sample filter failed: the
    // caller rejected the genotype, so it is left out like a failed `0/0`.
    // PharmCAT reads a kept `0/.` as one reference allele.
    if !sample_ok && alleles().any(|a| a == "0") && alleles().all(|a| matches!(a, "0" | ".")) {
        return Call::FilteredReference;
    }
    if (!pass || !sample_ok || weak) && alleles().any(|a| a.parse::<u32>().is_ok_and(|n| n > 0)) {
        return Call::FailedAlternate;
    }
    Call::Other
}

/// What the gVCF shows over one target.
#[derive(Debug, Clone)]
struct Coverage {
    /// One bit per base of the REF span.
    covered: Vec<u64>,
    /// The covered bases a reference block covers.
    blocks: Vec<u64>,
    bad: bool,
    gt_at_start: Option<String>,
    min_gq: Option<i128>,
    overlap: bool,
}

impl Coverage {
    fn new(span: usize) -> Self {
        Coverage {
            covered: vec![0; span.div_ceil(64)],
            blocks: vec![0; span.div_ceil(64)],
            bad: false,
            gt_at_start: None,
            min_gq: None,
            overlap: false,
        }
    }

    /// Marks the bases a record covers. Two records over one base are an
    /// overlap when either is a reference block, whichever comes first.
    fn cover(&mut self, from: usize, to: usize, block: bool) {
        for k in from..=to {
            let (i, bit) = (k / 64, 1 << (k % 64));
            let before = if block { &self.covered } else { &self.blocks };
            self.overlap |= before[i] & bit != 0;
            self.covered[i] |= bit;
            if block {
                self.blocks[i] |= bit;
            }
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
) -> Result<(Vec<String>, Filled, Held, Blocks), RefblockError> {
    let mut order: Vec<String> = Vec::new();
    let mut blocks = Blocks::new();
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
        let ref_end = pos + i128::try_from(crate::chars(c[3])).unwrap_or(i128::MAX) - 1;
        let mut end = match info_end(c[7]) {
            Some(e) => int_at(path, number, "END", e)?.max(ref_end),
            None => ref_end,
        };
        if let Some(beg) = pos.checked_sub(1).and_then(|p| u64::try_from(p).ok()) {
            let svlen_end = og_io::tabix::vcf_svlen_end(beg, c[4].as_bytes(), c[7].as_bytes());
            if svlen_end > 0 {
                end = end.max(i128::from(svlen_end));
            }
        }
        if call(&c, min_gq, from_gvcf, None) == Call::FailedAlternate {
            held.entry(chrom.to_owned()).or_default().push((pos, end));
        }
        let format_value = |name: &str| {
            let (keys, vals) = (c.get(8)?, c.get(9)?);
            keys.split(':')
                .zip(vals.split(':'))
                .find_map(|(k, v)| (k == name).then_some(v))
        };
        let reference_block = c[4].split(',').all(|a| BLOCK_ALTS.contains(&a))
            && format_value("GT").is_some_and(|gt| gt.split(['/', '|']).all(|a| a == "0"));
        if from_gvcf && end > pos && reference_block {
            let deep = depth_of(format_value("MIN_DP"), None, false).is_some_and(|d| d >= MIN_DP);
            blocks
                .entry(chrom.to_owned())
                .or_default()
                .0
                .push((pos, end, deep, depth_mark(&c)));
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
        // A block whose sample filter failed is no confident reference.
        let depth = depth_of(
            fmt.get("MIN_DP").copied(),
            fmt.get("DP").copied(),
            end == pos,
        );
        let kind = if sample_failed(fmt.get("FT").copied()) {
            Block::NotConfident
        } else {
            block(c[4], c[6], gt, gq, depth, end == pos, min_gq)
        };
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
                s.cover(off(lo), off(hi), reference_block);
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
            && !s.overlap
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
    for (spans, reach) in blocks.values_mut() {
        spans.sort_unstable();
        *reach = spans
            .iter()
            .scan(i128::MIN, |m, &(_, end, ..)| {
                *m = (*m).max(end);
                Some(*m)
            })
            .collect();
    }
    Ok((order, ok, held, blocks))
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
/// PharmCAT positions), and the same for those below the depth floor.
#[derive(Debug, Default)]
pub struct Outcome {
    pub filled: Vec<String>,
    pub kept: Vec<String>,
    pub weak: usize,
    pub weak_at: Vec<String>,
    pub shallow: usize,
    pub shallow_at: Vec<String>,
    pub ambiguous: usize,
    pub ambiguous_at: Vec<String>,
    pub rejected_alternates: usize,
    pub filtered_references: usize,
    pub held_references: usize,
}

/// Fills the expanded VCF from `input` into `out` (`--input-kind gvcf`).
pub fn run(
    positions: &str,
    gvcf: &str,
    min_gq: i128,
    input: impl BufRead,
    out: impl Write,
) -> Result<(usize, Outcome), RefblockError> {
    filter(positions, gvcf, min_gq, true, input, out)
}

/// Filters a plain VCF stream from `input` into `out` (`--input-kind vcf`).
pub fn run_vcf(
    positions: &str,
    calls: &str,
    min_gq: i128,
    input: impl BufRead,
    out: impl Write,
) -> Result<(usize, Outcome), RefblockError> {
    filter(positions, calls, min_gq, false, input, out)
}

fn filter(
    positions: &str,
    calls: &str,
    min_gq: i128,
    from_gvcf: bool,
    input: impl BufRead,
    mut out: impl Write,
) -> Result<(usize, Outcome), RefblockError> {
    let targets = read_positions(positions)?;
    let (order, ok, held, blocks) = scan_calls(calls, &targets, min_gq, from_gvcf)?;
    let rank: HashMap<&str, usize> = order
        .iter()
        .enumerate()
        .map(|(i, c)| (c.as_str(), i))
        .collect();
    let mut fills = Vec::new();
    for (ci, (chrom, ts)) in targets.chroms.iter().enumerate() {
        for (j, t) in ts.iter().enumerate() {
            if let Some((gt, gq)) = ok.get(&(ci, j)) {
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
    let mut outcome = Outcome::default();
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
            if from_gvcf && line.starts_with("#CHROM") {
                out.write_all(FLAG_HEADER.as_bytes()).map_err(w)?;
            }
            out.write_all(line.as_bytes()).map_err(w)?;
            open_line = !line.ends_with('\n');
            continue;
        }
        let c: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
        if c.len() < 8 {
            return Err(RefblockError::Line(
                stdin_name.to_owned(),
                number,
                format!("a record with {} columns, not 8 or more", c.len()),
            ));
        }
        let key = (
            rank.get(c[0]).copied().unwrap_or(rank.len()),
            int_at(stdin_name, number, "POS", c[1])?,
        );
        while i < fills.len() && fills[i].key < key {
            emit(&fills[i], kept_key, &mut open_line, &mut out, &mut outcome).map_err(w)?;
            i += 1;
        }
        let block = (c[6] != "RefCall")
            .then(|| block_depth(&blocks, c[0], key.1, &depth_mark(&c)))
            .flatten();
        let call = call(&c, min_gq, from_gvcf, block);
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
        if matches!(
            call,
            Call::WeakReference | Call::ShallowReference | Call::AmbiguousReference
        ) {
            // A reference call below the floor, or whose block origin is
            // ambiguous, is left out so PharmCAT reads the position as missing.
            let (n, at) = match call {
                Call::WeakReference => (&mut outcome.weak, &mut outcome.weak_at),
                Call::ShallowReference => (&mut outcome.shallow, &mut outcome.shallow_at),
                Call::AmbiguousReference => (&mut outcome.ambiguous, &mut outcome.ambiguous_at),
                _ => unreachable!(),
            };
            *n += 1;
            if let Some(gene) = targets.genes.get(&(c[0].to_owned(), key.1)) {
                at.push(format!("{gene} {}:{}", c[0], key.1));
            }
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
    let parse = || -> Result<(String, String, i128, bool), ArgError> {
        let a = args::parse(&SPEC, argv)?;
        let min_gq = a.typed("--min-gq", MIN_GQ, "int", args::int)?;
        let from_gvcf = match a.get("--input-kind") {
            None | Some("gvcf") => true,
            Some("vcf") => false,
            Some(_) => return Err(ArgError::Usage("--input-kind must be gvcf or vcf".into())),
        };
        Ok((a.pos[0].clone(), a.pos[1].clone(), min_gq, from_gvcf))
    };
    let (positions, calls, min_gq, from_gvcf) = match parse() {
        Ok(p) => p,
        Err(e) => return args::report(&SPEC, &e),
    };
    let stdin = io::stdin().lock();
    let stdout = io::BufWriter::with_capacity(1 << 16, io::stdout().lock());
    match filter(&positions, &calls, min_gq, from_gvcf, stdin, stdout) {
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
                    "{PREFIX}: {} of {n} PharmCAT positions longer than one base called 0/0 from reference blocks with GQ >= {min_gq} and read depth >= {MIN_DP}{list}; the others stay as the gVCF has them (a variant call, or missing)",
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
            if o.ambiguous > 0 {
                let at = if o.ambiguous_at.is_empty() {
                    "; none at a PharmCAT position".to_owned()
                } else {
                    format!("; at PharmCAT positions: {}", o.ambiguous_at.join(", "))
                };
                eprintln!(
                    "{PREFIX}: {} reference calls overlapped more than one reference block and were left out, so PharmCAT reads them as missing{at}",
                    o.ambiguous
                );
            }
            if o.shallow > 0 {
                let at = if o.shallow_at.is_empty() {
                    "; none at a PharmCAT position".to_owned()
                } else {
                    format!("; at PharmCAT positions: {}", o.shallow_at.join(", "))
                };
                eprintln!(
                    "{PREFIX}: {} reference calls with read depth below {MIN_DP} (or none) left out, so PharmCAT reads them as missing{at}",
                    o.shallow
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
            block("<*>", "PASS", "0/0", Some(20), Some(30), false, 20),
            Block::Confident { gq: 20 }
        );
        assert_eq!(
            block("<*>", "PASS", "0/0", Some(19), Some(30), false, 20),
            Block::NotConfident
        );
        assert_eq!(
            block("<NON_REF>,.", ".", "0", Some(30), Some(30), false, 20),
            Block::Confident { gq: 30 }
        );
        assert_eq!(
            block("<*>", "PASS", "./.", Some(30), Some(30), false, 20),
            Block::NotConfident
        );
        assert_eq!(
            block("<*>", "LowGQ", "0/0", Some(30), Some(30), false, 20),
            Block::NotConfident
        );
        assert_eq!(
            block("T,<*>", "PASS", "0/0", Some(30), Some(30), false, 20),
            Block::NotConfident
        );
        assert_eq!(
            block("<*>", "PASS", "0|0", None, Some(30), false, 20),
            Block::NotConfident
        );
        // The depth floor: MIN_DP (else DP) of 10 or more.
        assert_eq!(
            block("<*>", "PASS", "0/0", Some(50), Some(10), false, 20),
            Block::Confident { gq: 50 }
        );
        for depth in [Some(9), Some(0), None] {
            assert_eq!(
                block("<*>", "PASS", "0/0", Some(50), depth, false, 20),
                Block::NotConfident,
                "depth {depth:?}"
            );
        }
        // A single-site call is judged as the one-base path judges it:
        // a DeepVariant RefCall, which names the candidate it rejected,
        // counts; a failed FILTER, a low GQ or depth, or GT 0/1 do not.
        assert_eq!(
            block("A,<*>", "RefCall", "0/0", Some(30), Some(25), true, 20),
            Block::Confident { gq: 30 }
        );
        assert_eq!(
            block("A,<*>", "RefCall", "0/0", Some(30), Some(25), false, 20),
            Block::NotConfident
        );
        for (filter, gt, gq, depth) in [
            ("LowQual", "0/0", 30, 25),
            ("RefCall", "0/0", 19, 25),
            ("RefCall", "0/0", 30, 9),
            ("RefCall", "0/1", 30, 25),
        ] {
            assert_eq!(
                block("A,<*>", filter, gt, Some(gq), Some(depth), true, 20),
                Block::NotConfident,
                "{filter} {gt} GQ {gq} depth {depth}"
            );
        }
        // MIN_DP first; DP only for a single-site call without a MIN_DP.
        assert_eq!(depth_of(Some("12"), Some("3"), true), Some(12));
        assert_eq!(depth_of(None, Some("3"), true), Some(3));
        assert_eq!(depth_of(Some("."), Some("30"), true), Some(30));
        assert_eq!(depth_of(None, Some("30"), false), None);
        assert_eq!(depth_of(Some("."), Some("30"), false), None);
        assert_eq!(depth_of(Some("12"), Some("30"), false), Some(12));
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
        c.cover(0, 9, false);
        c.cover(5, 69, false);
        assert_eq!(c.count(), 70);
    }
}
