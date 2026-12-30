//! `og qc sex-loss`: the share of blood cells that lost the Y (a man) or
//! one X (a woman), added as `mosaic_*` rows to step 33's key/value table.
//!
//! ```text
//! og qc sex-loss --table S_sample_qc.tsv [--regions S.regions.bed.gz] [--vcf S.vcf.gz]
//! ```
//!
//! The sex is the one somalier read from the reads (`inferred_sex` in the
//! table), else the declared one; with neither, nothing is estimated.
//!
//! **Depth.** mosdepth's 500 bp windows are grouped into 10 kb blocks; a
//! block is the median of its windows with reads, and needs 10 of them. The
//! ratio is the median block of the sex chromosome over the median block of
//! chr1-22. Only the single-copy part of the sex chromosome counts
//! ([`SINGLE_COPY_Y`], [`SINGLE_COPY_X`]): a whole-chromosome mean would
//! count chrY's gaps, its repeats and the copies of chrX it holds. One Y in
//! every cell reads 0.5, two X read 1.0. With a share `f` of the cells
//! missing a copy the ratio drops by `f / k` of its expected value (`k` the
//! normal number of copies), so `f = k (1 - ratio / expected)`.
//!
//! **Allele fractions (women only).** At heterozygous chrX SNVs, one X lost
//! in a share `f` of the cells moves the allele fraction from 0.5 to
//! `0.5 ± d`, `d = f / (2 (2 - f))`, so `f = 4d / (1 + 2d)`. Per site,
//! `u = (alt - ref)² / n` has mean `φ + 4 (n - 1) d²`, `φ` the library's
//! spread at that depth, which chr1-22 measure:
//! `d² = (mean u on chrX - mean u on chr1-22) / (4 (mean n - 1))`.
//! Only sites whose GT is still heterozygous count, and a germline caller
//! calls the most shifted ones homozygous, so the reason calls this
//! estimate a lower bound, and names depth the better guide when the low
//! end of its range is above the high end of this one.
//!
//! A small loss leaves the sites heterozygous, so there the allele
//! fractions are evidence too. When depth reads a loss whose whole range is
//! under [`SMALL_LOSS`] and the allele-fraction range lies wholly below
//! [`FLOOR`], the two disagree and the call is `inconclusive`.
//!
//! The same shift has other causes: one X lost and the other copied
//! (copy-neutral) in a share `f` moves it by `d = f / 2`, and an extra X by
//! `d = f / (2 (2 + f))`. Allele fractions alone cannot tell these apart,
//! and each reads `d` as a different share. When depth does not show a
//! loss, a shift counts only when the smallest of these readings, the
//! copy-neutral `2d`, has its low end above [`FLOOR`], and the call is
//! `imbalance`: copy state unresolved.
//!
//! **Extent (women only).** A loss of one X moves every part of chrX. A
//! change in one part, such as a deletion, moves only that part, and the
//! pooled estimates above cannot tell the two apart. So each estimate is
//! also made on five stretches along chrX ([`X_BINS`]: distal Xp, proximal Xp,
//! proximal Xq, mid Xq, distal Xq), each a shift read as the share of the
//! cells it would be if one X were lost there (`extent`). Once the pooled
//! estimate puts a shift above [`FLOOR`], depth gives `detected`, a loss of
//! one X, only when all five stretches have the data to read, each reads a
//! shift of its own (its 95% range lies above zero), their 95% ranges and the
//! pooled range share at least one value, and allele fractions (if present) do
//! not read as `regional`. When one stretch's range lies above [`FLOOR`] and
//! another's lies below [`FLOOR`], the call is `regional`: a regional shift in
//! chrX (the data do not show a loss along the whole X), and the share of the
//! cells is not given. Otherwise (a stretch with too little data, as in a sliced or
//! targeted input, a stretch whose range is too wide to show a shift or its
//! absence, or every stretch shifted by different amounts, as a whole-X
//! loss with a change in part would also give) the call is
//! `extent_unresolved`: the pooled shares stay, as what the shift would be
//! if it were a whole-X loss. The reason names each stretch's shift.
//!
//! **Uncertainty**, as a 95% range: each median's standard error
//! (`1.2533 × 1.4826 × MAD / √blocks`) and each mean's (from the sample
//! variance). Depth also drifts along the genome with GC content and
//! mappability, and neighbouring blocks share that drift, so the depth range
//! adds the spread (`1.4826 × MAD`) of the medians of 200 kb stretches of
//! chr1-22, over the square root of the number of stretches the sex
//! chromosome's blocks fill. A loss counts as detected only when the low end
//! of its range is above [`FLOOR`]: at 30x the sex-chromosome depth varies
//! by a few percent between libraries.
//!
//! The arithmetic is CPython's, step by step: the medians, `fmean` and the
//! exact `variance` of `pycompat::stats`, and every quotient correctly
//! rounded, so the rows match the Python this replaced to the last digit.

use og_io::{Lines, Utf8};
use pycompat::path::basename;
use pycompat::{fmt, json::Value, num, stats, text, value};
use std::collections::HashMap;
use std::io::{self, Write};

/// Below this share of the cells the depth estimate cannot tell a loss from
/// depth noise between libraries. The floor belongs to this method, not to
/// 30x data: phased allele-balance methods can see smaller losses.
pub const FLOOR: f64 = 0.10;
/// An excess of depth reads as an extra copy only when the whole 95% range
/// of the loss estimate is at or below minus this: a whole extra chrX in a
/// woman (47,XXX) or chrY in a man (47,XYY) reads -1. A smaller excess is a
/// gain in a share of the cells or a depth bias of the library, which moves
/// a sex chromosome's depth by a few percent.
pub const WHOLE_COPY: f64 = 0.70;
/// A loss in fewer of the cells than this leaves the heterozygous chrX sites
/// heterozygous for the caller (at half the cells the allele fractions are
/// 1/3 and 2/3), so allele fractions that show no loss are evidence against
/// one read from depth. Above it the most shifted sites drop out and the
/// allele-fraction estimate runs low.
pub const SMALL_LOSS: f64 = 0.50;
/// bp per block of mosdepth windows.
const BLOCK: i128 = 10_000;
/// bp per stretch, for the drift of depth along the genome.
const STRETCH: i128 = 200_000;
/// Blocks per stretch.
const PER: usize = 20;
/// Windows with reads a block needs (a block holds 20 at `--by 500`).
const MIN_WINDOWS: usize = 10;
/// Blocks the sex chromosome and the autosomes each need.
const MIN_BLOCKS: usize = 10;
/// Stretches of chr1-22 (with `MIN_BLOCKS` blocks each) the drift needs.
const MIN_STRETCHES: usize = 5;
/// Reads a heterozygous site needs.
const MIN_DP: i128 = 10;
/// Heterozygous chrX sites the allele-fraction estimate needs. An
/// `inconclusive` call has no floor of its own: it needs this estimate, with
/// its whole range below [`FLOOR`], which at 30x takes over a thousand sites.
const MIN_X_HETS: usize = 100;
/// Heterozygous autosomal sites it needs for the library's spread.
const MIN_AUTO_HETS: usize = 1000;
/// Heterozygous chrX sites one stretch of [`X_BINS`] needs.
const MIN_BIN_HETS: usize = 50;
const Z95: f64 = 1.96;

/// chrY's single-copy part on GRCh38, 0-based half-open: GIAB genome
/// stratifications v3.3 (GRCh38@all/XY), `chrY_nonPAR` minus `_XTR` and
/// `_ampliconic`, minus the centromere (10,316,944-10,544,039), pieces of
/// 200 kb or more.
pub const SINGLE_COPY_Y: &[(i128, i128)] = &[
    (2781479, 3050044),
    (6748713, 7574481),
    (11037032, 11592902),
    (11674123, 13984473),
    (14058733, 15875093),
    (15905214, 16159795),
    (16425965, 17456266),
    (18870334, 20207793),
    (20257793, 21305953),
    (26415435, 26673214),
];

/// chrX's single-copy part, the same way (centromere 58,100,000-61,000,000).
pub const SINGLE_COPY_X: &[(i128, i128)] = &[
    (2781479, 37099262),
    (37285837, 48343310),
    (48434604, 49157254),
    (49528394, 50228964),
    (50278964, 52032464),
    (52223402, 52489200),
    (52520537, 55437684),
    (55547739, 58100000),
    (61000000, 62412542),
    (62462542, 63185573),
    (63193371, 71674267),
    (71835832, 72721314),
    (73105236, 89140830),
    (93428068, 101563740),
    (101648990, 102180805),
    (102519463, 103940531),
    (104117650, 114281198),
    (114331198, 115738949),
    (115838949, 116557779),
    (116595566, 120879381),
    (120929381, 139870917),
    (139871081, 144425606),
    (144475606, 155701382),
];

/// chrX's single-copy part cut into five stretches, 0-based half-open:
/// distal and proximal Xp, and proximal, mid, and distal Xq, so an
/// interstitial change with an intact majority in an end stretch reads as
/// regional when two readable ranges fall on opposite sides of the 10% floor
/// (otherwise `extent_unresolved`).
pub const X_BINS: [(&str, i128, i128); 5] = [
    ("distal Xp", 0, 25_000_000),
    ("proximal Xp", 25_000_000, 58_100_000),
    ("proximal Xq", 61_000_000, 98_000_000),
    ("mid Xq", 98_000_000, 135_000_000),
    ("distal Xq", 135_000_000, i128::MAX),
];

/// The [`X_BINS`] stretch `pos` falls in.
fn x_bin(pos: i128) -> Option<usize> {
    X_BINS.iter().position(|&(_, s, e)| s <= pos && pos < e)
}

/// One stretch's estimate: the share and its 95% range, or `None` when the
/// stretch has too little data.
pub type BinRange = Option<(f64, f64, f64)>;

/// The rows this tool owns, in the order it writes them.
pub const KEYS: [&str; 16] = [
    "mosaic_sex",
    "mosaic_sex_from",
    "mosaic_chrom",
    "mosaic_depth_ratio",
    "mosaic_depth_ratio_expected",
    "mosaic_depth_blocks",
    "mosaic_loss_depth",
    "mosaic_loss_depth_low",
    "mosaic_loss_depth_high",
    "mosaic_x_het_sites",
    "mosaic_loss_af",
    "mosaic_loss_af_low",
    "mosaic_loss_af_high",
    "mosaic_floor",
    "mosaic_call",
    "mosaic_reason",
];

/// The sex whose sex chromosome is read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
}

impl Sex {
    fn parse(s: Option<&str>) -> Option<Sex> {
        match s {
            Some("male") => Some(Sex::Male),
            Some("female") => Some(Sex::Female),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Sex::Male => "male",
            Sex::Female => "female",
        }
    }

    /// The chromosome read, without `chr`.
    fn chrom(self) -> &'static str {
        match self {
            Sex::Male => "Y",
            Sex::Female => "X",
        }
    }

    /// Its depth ratio to chr1-22 with no loss.
    fn expected(self) -> f64 {
        match self {
            Sex::Male => 0.5,
            Sex::Female => 1.0,
        }
    }

    /// Its normal number of copies.
    fn copies(self) -> f64 {
        match self {
            Sex::Male => 1.0,
            Sex::Female => 2.0,
        }
    }

    fn pieces(self) -> &'static [(i128, i128)] {
        match self {
            Sex::Male => SINGLE_COPY_Y,
            Sex::Female => SINGLE_COPY_X,
        }
    }
}

/// True when `[start, end)` lies inside one piece of `pieces`.
fn single_copy(pieces: &[(i128, i128)], start: i128, end: i128) -> bool {
    let i = pieces.partition_point(|&(s, _)| s <= start);
    i > 0 && end <= pieces[i - 1].1
}

/// The chromosome's name without a leading `chr`.
fn bare(chrom: &str) -> &str {
    chrom.strip_prefix("chr").unwrap_or(chrom)
}

/// `1` to `22`, written as Python's `str(int)` writes them.
fn is_autosome(name: &str) -> bool {
    let b = name.as_bytes();
    match b {
        [d] => (b'1'..=b'9').contains(d),
        [a, d] => (*a == b'1' && d.is_ascii_digit()) || (*a == b'2' && (b'0'..=b'2').contains(d)),
        _ => false,
    }
}

/// Why an input could not be read, as the reason row names it: a Python
/// exception class and its message, the same text the Python wrote.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReadError {
    class: &'static str,
    message: String,
}

impl std::fmt::Display for ReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.class, self.message)
    }
}

/// `repr(s)` of a str.
fn repr(s: &str) -> String {
    value::py_repr(&Value::Str(s.to_owned())).unwrap_or_else(|_| format!("'{s}'"))
}

impl ReadError {
    fn value(message: String) -> Self {
        ReadError {
            class: "ValueError",
            message,
        }
    }

    /// An error opening or reading `path`, `line` the line being read.
    fn io(e: &io::Error, path: &str, line: u64) -> Self {
        if let Some(code) = e.raw_os_error() {
            let (class, text) = match code {
                2 => ("FileNotFoundError", "No such file or directory".to_owned()),
                13 => ("PermissionError", "Permission denied".to_owned()),
                21 => ("IsADirectoryError", "Is a directory".to_owned()),
                _ => {
                    let s = e.to_string();
                    let text = s.split(" (os error").next().unwrap_or(&s).to_owned();
                    ("OSError", text)
                }
            };
            return ReadError {
                class,
                message: format!("[Errno {code}] {text}: {}", repr(path)),
            };
        }
        let utf8 = e
            .get_ref()
            .is_some_and(|inner| inner.is::<std::str::Utf8Error>());
        match e.kind() {
            io::ErrorKind::UnexpectedEof => ReadError {
                class: "EOFError",
                message: "Compressed file ended before the end-of-stream marker was reached"
                    .to_owned(),
            },
            _ if utf8 => ReadError {
                class: "UnicodeDecodeError",
                message: format!("line {line} is not UTF-8"),
            },
            // Python's zlib.error; the text is the decoder's own.
            _ => ReadError {
                class: "error",
                message: format!("line {line}: {e}"),
            },
        }
    }
}

/// `int(s)`. Plain digits, as mosdepth writes them, skip the general parser.
fn int(s: &str) -> Result<i128, ReadError> {
    if (1..=18).contains(&s.len()) && s.bytes().all(|c| c.is_ascii_digit()) {
        return Ok(s.bytes().fold(0, |v, c| v * 10 + i128::from(c - b'0')));
    }
    num::parse_int(s).map_err(|e| match e {
        num::ParseError::Invalid => ReadError::value(format!(
            "invalid literal for int() with base 10: {}",
            repr(s)
        )),
        num::ParseError::TooLarge => {
            ReadError::value(format!("{} does not fit 128 bits", repr(s.trim())))
        }
    })
}

/// `float(s)`. `12.34` with or without a newline, as mosdepth writes it,
/// skips the general parser: Rust's own parse is correctly rounded too.
fn float(s: &str) -> Result<f64, ReadError> {
    let t = s.strip_suffix('\n').unwrap_or(s);
    let plain = |p: &str| !p.is_empty() && p.bytes().all(|c| c.is_ascii_digit());
    let fast = match t.split_once('.') {
        Some((a, b)) => plain(a) && plain(b),
        None => plain(t),
    };
    if fast && let Ok(v) = t.parse::<f64>() {
        return Ok(v);
    }
    num::parse_float(s)
        .map_err(|_| ReadError::value(format!("could not convert string to float: {}", repr(s))))
}

/// Opens `path` (plain, gzip or BGZF, as mosdepth and bcftools write it,
/// inflated on every core) as Python's text mode reads it.
fn lines(path: &str) -> Result<Lines<Box<dyn io::BufRead + Send>>, ReadError> {
    let r =
        og_io::bgzf::open(path, og_io::bgzf::workers()).map_err(|e| ReadError::io(&e, path, 0))?;
    Ok(Lines::new(r, Utf8::Strict))
}

/// `statistics.median`: the data here are never empty and always finite.
fn median(xs: impl IntoIterator<Item = f64>) -> f64 {
    stats::median(xs).unwrap_or(f64::NAN)
}

/// The median and its standard error (from the MAD).
fn median_se(xs: &[f64]) -> (f64, f64) {
    let m = median(xs.iter().copied());
    let mad = median(xs.iter().map(|x| (x - m).abs()));
    (m, 1.2533 * 1.4826 * mad / (xs.len() as f64).sqrt())
}

/// The block medians of a mosdepth regions file.
#[derive(Debug, Default)]
pub struct Blocks {
    /// chr1-22, in file order.
    pub auto: Vec<f64>,
    /// chr1-22 grouped by their 200 kb stretch.
    pub stretches: Vec<Vec<f64>>,
    /// The single-copy part of the sex chromosome.
    pub sex: Vec<f64>,
    /// The 200 kb stretches the sex chromosome's blocks lie in.
    pub sex_stretches: std::collections::BTreeSet<i128>,
    /// The start (bp) of each block of `sex`.
    pub sex_start: Vec<i128>,
    /// Windows of chr1-22, and those with reads.
    pub auto_windows: (u64, u64),
    /// Windows of the sex chromosome's single-copy part, and those with reads.
    pub sex_windows: (u64, u64),
}

/// The current block while the windows stream by.
struct Open {
    is_sex: bool,
    contig: String,
    block: i128,
    depths: Vec<f64>,
}

impl Blocks {
    /// The median of `open`'s windows, when it has enough of them.
    fn close(&mut self, open: &Open, index: &mut HashMap<(String, i128), usize>) {
        if open.depths.len() < MIN_WINDOWS {
            return;
        }
        let m = median(open.depths.iter().copied());
        if open.is_sex {
            self.sex.push(m);
            self.sex_stretches
                .insert((open.block * BLOCK).div_euclid(STRETCH));
            self.sex_start.push(open.block * BLOCK);
            return;
        }
        self.auto.push(m);
        let key = (
            open.contig.clone(),
            (open.block * BLOCK).div_euclid(STRETCH),
        );
        let next = self.stretches.len();
        let i = *index.entry(key).or_insert(next);
        if i == next {
            self.stretches.push(Vec::new());
        }
        self.stretches[i].push(m);
    }
}

/// Reads mosdepth's windows: block medians on chr1-22 and on the
/// single-copy part of `sex`'s chromosome. Windows with no reads are gaps,
/// or outside what a sliced or targeted BAM holds, and do not count.
pub fn depth_blocks(path: &str, sex: Sex) -> Result<Blocks, ReadError> {
    let mut lines = lines(path)?;
    let mut blocks = Blocks::default();
    let mut index = HashMap::new();
    let mut open: Option<Open> = None;
    let mut line = String::new();
    let mut n = 0u64;
    loop {
        match lines.read_line(&mut line) {
            Ok(true) => n += 1,
            Ok(false) => break,
            Err(e) => return Err(ReadError::io(&e, path, n + 1)),
        }
        let mut cols = line.splitn(5, '\t');
        let (Some(c), Some(s), Some(e), Some(d)) =
            (cols.next(), cols.next(), cols.next(), cols.next())
        else {
            let got = line.splitn(5, '\t').count();
            return Err(ReadError::value(format!(
                "not enough values to unpack (expected 4, got {got})"
            )));
        };
        let name = bare(c);
        let is_sex = if is_autosome(name) {
            false
        } else if name == sex.chrom() {
            let (start, end) = (int(s)?, int(e)?);
            if !single_copy(sex.pieces(), start, end) {
                continue;
            }
            true
        } else {
            continue;
        };
        let dp = float(d)?;
        let counts = if is_sex {
            &mut blocks.sex_windows
        } else {
            &mut blocks.auto_windows
        };
        counts.0 += 1;
        if dp <= 0.0 {
            continue;
        }
        counts.1 += 1;
        if !dp.is_finite() {
            return Err(ReadError::value(format!(
                "line {n}: a depth of {}, not a finite number",
                fmt::repr(dp)
            )));
        }
        let block = int(s)?.div_euclid(BLOCK);
        let same = open
            .as_ref()
            .is_some_and(|o| o.is_sex == is_sex && o.block == block && o.contig == c);
        if !same {
            if let Some(o) = open.as_mut() {
                blocks.close(o, &mut index);
                o.depths.clear();
                o.contig.clear();
                o.contig.push_str(c);
                o.is_sex = is_sex;
                o.block = block;
            } else {
                open = Some(Open {
                    is_sex,
                    contig: c.to_owned(),
                    block,
                    depths: Vec::with_capacity(32),
                });
            }
        }
        if let Some(o) = open.as_mut() {
            o.depths.push(dp);
        }
    }
    if let Some(o) = open.as_ref() {
        blocks.close(o, &mut index);
    }
    Ok(blocks)
}

/// The depth estimate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Depth {
    pub ratio: f64,
    pub blocks: usize,
    pub loss: f64,
    pub low: f64,
    pub high: f64,
}

/// Why there is no estimate when the sex chromosome's single-copy part is
/// in the windows but has almost no reads while the autosomes are read
/// across them (a whole genome, not a slice): `None` otherwise. Depth alone
/// cannot tell a near-complete loss in the blood from no such chromosome in
/// the sample or its reads left out of the BAM, so nothing is estimated.
fn no_reads_on_sex(b: &Blocks, sex: Sex) -> Option<String> {
    let ((at, ar), (st, sr)) = (b.auto_windows, b.sex_windows);
    let whole = at > 0 && ar * 5 >= at * 4;
    let empty = st >= 200 && sr * 10 <= st;
    (whole && empty).then(|| {
        let c = sex.chrom();
        format!(
            "chr{c}'s single-copy part has almost no reads ({sr} of its {st} windows) while \
             chr1-22 are read across the genome: a near-complete loss of chr{c} in the blood \
             cells, no chr{c} in the sample, or its reads left out of the BAM; depth cannot tell \
             these apart, so no loss is estimated"
        )
    })
}

/// The depth estimate, or why there is none.
pub fn depth_estimate(path: &str, sex: Sex) -> Result<Result<Depth, String>, ReadError> {
    Ok(depth_estimate_bins(path, sex)?.map(|(d, _)| d))
}

/// The depth estimate and, for a woman, the same estimate on each stretch
/// of [`X_BINS`] that has `MIN_BLOCKS` blocks.
pub fn depth_estimate_bins(
    path: &str,
    sex: Sex,
) -> Result<Result<(Depth, [BinRange; X_BINS.len()]), String>, ReadError> {
    let b = depth_blocks(path, sex)?;
    let (auto, sx) = (&b.auto, &b.sex);
    if auto.len() < MIN_BLOCKS || sx.len() < MIN_BLOCKS {
        if let Some(why) = no_reads_on_sex(&b, sex) {
            return Ok(Err(why));
        }
        return Ok(Err(format!(
            "too few 10 kb blocks with reads: {} on chr{}'s single-copy part and {} on chr1-22 \
             (each needs {MIN_BLOCKS}; a targeted or sliced BAM may have none)",
            sx.len(),
            sex.chrom(),
            auto.len()
        )));
    }
    // chrY's single-copy part is ten pieces over 24 Mb, and a slice of it
    // reads local dosage, not the chromosome's. (chrX's estimate also has
    // the allele fractions, and the test fixtures hold one slice of it.)
    if sex.chrom() == "Y" && b.sex_stretches.len() < MIN_STRETCHES {
        return Ok(Err(format!(
            "the {} 10 kb blocks with reads on chr{}'s single-copy part lie in {} stretches of \
             200 kb (needs {MIN_STRETCHES}): a slice of the chromosome cannot stand for all of it \
             (a targeted or sliced BAM)",
            sx.len(),
            sex.chrom(),
            b.sex_stretches.len()
        )));
    }
    Ok(depth_from_blocks_bins(&b, sex))
}

/// The estimate from blocks that passed the checks on how many there are
/// and how far the sex chromosome's spread, or why there is none.
#[cfg(test)]
pub(crate) fn depth_from_blocks(b: &Blocks, sex: Sex) -> Result<Depth, String> {
    depth_from_blocks_bins(b, sex).map(|(d, _)| d)
}

fn depth_from_blocks_bins(
    b: &Blocks,
    sex: Sex,
) -> Result<(Depth, [BinRange; X_BINS.len()]), String> {
    let (auto, sx) = (&b.auto, &b.sex);
    let (ma, sea) = median_se(auto);
    let (ms, ses) = median_se(sx);
    let levels: Vec<f64> = b
        .stretches
        .iter()
        .filter(|v| v.len() >= MIN_BLOCKS)
        .map(|v| median(v.iter().copied()) / ma)
        .collect();
    if levels.len() < MIN_STRETCHES {
        return Err(format!(
            "{} stretches of 200 kb with {MIN_BLOCKS} or more blocks on chr1-22 \
             (needs {MIN_STRETCHES} to measure how depth drifts along the genome)",
            levels.len()
        ));
    }
    let mid = median(levels.iter().copied());
    let drift = 1.4826 * median(levels.iter().map(|x| (x - mid).abs()));
    let per = PER as f64;
    let sq = |x: f64| x * x;
    // The ratio, the share and its standard error for blocks `n` of the sex
    // chromosome with median `ms` (standard error `ses`).
    let est = |ms: f64, ses: f64, n: usize| {
        let r = ms / ma;
        let se_r = if ms > 0.0 {
            r * (sq(ses / ms)
                + sq(sea / ma)
                + sq(drift) * (per / n.max(PER) as f64 + per / auto.len().max(PER) as f64))
                .sqrt()
        } else {
            0.0
        };
        let f = sex.copies() * (1.0 - r / sex.expected());
        (r, f, sex.copies() * se_r / sex.expected())
    };
    let (r, f, se_f) = est(ms, ses, sx.len());
    let mut bins: [BinRange; X_BINS.len()] = [None; X_BINS.len()];
    if sex == Sex::Female {
        for (i, bin) in bins.iter_mut().enumerate() {
            let part: Vec<f64> = sx
                .iter()
                .zip(&b.sex_start)
                .filter(|&(_, &s)| x_bin(s) == Some(i))
                .map(|(&m, _)| m)
                .collect();
            if part.len() >= MIN_BLOCKS {
                let (m, se) = median_se(&part);
                let (_, f, se_f) = est(m, se, part.len());
                *bin = Some((f, f - Z95 * se_f, f + Z95 * se_f));
            }
        }
    }
    Ok((
        Depth {
            ratio: r,
            blocks: sx.len(),
            loss: f,
            low: f - Z95 * se_f,
            high: f + Z95 * se_f,
        },
        bins,
    ))
}

/// `num / den` correctly rounded, as Python's int true division gives it.
/// `den` is at most 2^32 here.
fn ratio(num: u128, den: u128) -> f64 {
    if num < 1 << 53 {
        // Both exact as floats, so one division rounds once.
        return num as f64 / den as f64;
    }
    // Scale so the integer quotient has 55 bits or more, round it to 53
    // with the remainder as a sticky bit, then scale back (exact).
    let shift = (den.ilog2() + 56).saturating_sub(num.ilog2());
    let n = num << shift;
    let (q, rem) = (n / den, n % den);
    let drop = q.ilog2() + 1 - 53;
    let mut m = q >> drop;
    let rest = q & ((1 << drop) - 1);
    let half = 1 << (drop - 1);
    if rest > half || (rest == half && (rem != 0 || m & 1 == 1)) {
        m += 1;
    }
    m as f64 * 2f64.powi(drop as i32) / 2f64.powi(shift as i32)
}

/// The PASS heterozygous SNVs of chr1-22 and of chrX's single-copy part:
/// each site's read count `n` and `u = (alt - ref)² / n`.
#[derive(Debug, Default)]
pub struct Hets {
    pub auto_n: Vec<i64>,
    pub auto_u: Vec<f64>,
    pub x_n: Vec<i64>,
    pub x_u: Vec<f64>,
    /// The position (1-based) of each chrX site.
    pub x_pos: Vec<i128>,
}

/// One site's `(n, u)` from its first sample's `GT` and `AD`, or `None`
/// when it is not a heterozygous site with enough reads.
fn het(format: &str, sample: &str) -> Option<(i64, f64)> {
    let keys: Vec<&str> = format.split(':').collect();
    let vals: Vec<&str> = sample.split(':').collect();
    let gt = keys.iter().position(|&k| k == "GT")?;
    let ad = keys.iter().position(|&k| k == "AD")?;
    let gt_val = *vals.get(gt)?;
    let ad_val = *vals.get(ad)?;
    if !matches!(gt_val, "0/1" | "0|1" | "1/0" | "1|0") {
        return None;
    }
    let mut ad = ad_val.split(',');
    let r = num::parse_int(ad.next()?).ok()?;
    let a = num::parse_int(ad.next()?).ok()?;
    if r < 0 || a < 0 {
        return None;
    }
    let n = r.checked_add(a)?;
    // A read count past 32 bits is no read count: the Python stopped with
    // an OverflowError there, og skips the site.
    if n < MIN_DP || n > i128::from(u32::MAX) {
        return None;
    }
    let diff = a.checked_sub(r)?.unsigned_abs();
    if diff >> 64 != 0 {
        return None;
    }
    Some((n as i64, ratio(diff * diff, n as u128)))
}

/// Reads the heterozygous SNVs of a VCF.
pub fn het_sites(path: &str) -> Result<Hets, ReadError> {
    let mut lines = lines(path)?;
    let mut h = Hets::default();
    let mut line = String::new();
    let mut n = 0u64;
    loop {
        match lines.read_line(&mut line) {
            Ok(true) => n += 1,
            Ok(false) => break,
            Err(e) => return Err(ReadError::io(&e, path, n + 1)),
        }
        if line.starts_with('#') {
            continue;
        }
        let mut p = [""; 11];
        let mut k = 0;
        for (slot, col) in p.iter_mut().zip(line.splitn(11, '\t')) {
            *slot = col;
            k += 1;
        }
        if k < 10 {
            continue;
        }
        let name = bare(p[0]);
        let mut x_pos = 0;
        let to_x = if is_autosome(name) {
            false
        } else if name == "X" {
            let pos = int(p[1])?;
            if !single_copy(SINGLE_COPY_X, pos - 1, pos) {
                continue;
            }
            x_pos = pos;
            true
        } else {
            continue;
        };
        if !matches!(p[6], "PASS" | ".")
            || p[3].chars().count() != 1
            || p[4].chars().count() != 1
            || matches!(p[4], "." | "*")
        {
            continue;
        }
        let Some((dp, u)) = het(p[8], text::rstrip(p[9], Some("\n"))) else {
            continue;
        };
        let (ns, us) = if to_x {
            h.x_pos.push(x_pos);
            (&mut h.x_n, &mut h.x_u)
        } else {
            (&mut h.auto_n, &mut h.auto_u)
        };
        ns.push(dp);
        us.push(u);
    }
    Ok(h)
}

/// The allele-fraction estimate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Af {
    pub sites: usize,
    pub loss: f64,
    pub low: f64,
    pub high: f64,
    /// The low end of the copy-neutral reading, `2d`: the smallest share
    /// any copy state reads the shift as.
    pub neutral_low: f64,
}

/// `max(v, 0.0)` as Python takes it: `v` unless `0.0 > v` (so NaN and -0.0 stay).
fn py_max0(v: f64) -> f64 {
    if 0.0 > v { 0.0 } else { v }
}

/// The share of cells `f` that the allele-fraction shift `d²` reads as.
fn af_loss(d2: f64) -> f64 {
    let d = py_max0(d2).sqrt();
    4.0 * d / (1.0 + 2.0 * d)
}

/// The allele-fraction estimate, or why there is none.
pub fn af_estimate(path: &str) -> Result<Result<Af, String>, ReadError> {
    Ok(af_estimate_bins(path)?.map(|(a, _)| a))
}

/// The allele-fraction estimate and the same estimate on each stretch of
/// [`X_BINS`] that has `MIN_BIN_HETS` sites.
pub fn af_estimate_bins(
    path: &str,
) -> Result<Result<(Af, [BinRange; X_BINS.len()]), String>, ReadError> {
    let h = het_sites(path)?;
    if h.auto_n.len() < MIN_AUTO_HETS {
        return Ok(Err(format!(
            "{} heterozygous SNVs on chr1-22 with {MIN_DP} or more reads (needs {MIN_AUTO_HETS})",
            h.auto_n.len()
        )));
    }
    // Sites far deeper than the genome are collapsed copies; their allele
    // fractions are not one locus'.
    let cap = stats::median_int(h.auto_n.iter().copied()).unwrap_or(stats::Median::Float(0.0));
    let keep = |n: i64| match cap {
        stats::Median::Int(m) => i128::from(n) <= 2 * i128::from(m),
        stats::Median::Float(m) => (n as f64) <= 2.0 * m,
    };
    let a: Vec<f64> = h
        .auto_n
        .iter()
        .zip(&h.auto_u)
        .filter(|&(&n, _)| keep(n))
        .map(|(_, &u)| u)
        .collect();
    let (xn, xs): (Vec<i64>, Vec<f64>) = h
        .x_n
        .iter()
        .zip(&h.x_u)
        .filter(|&(&n, _)| keep(n))
        .map(|(&n, &u)| (n, u))
        .unzip();
    let xb: Vec<Option<usize>> = h
        .x_n
        .iter()
        .zip(&h.x_pos)
        .filter(|&(&n, _)| keep(n))
        .map(|(_, &p)| x_bin(p - 1))
        .collect();
    if xs.len() < MIN_X_HETS {
        return Ok(Err(format!(
            "{} heterozygous SNVs on chrX's single-copy part (needs {MIN_X_HETS})",
            xs.len()
        )));
    }
    // Never empty, never fewer than two, never overflowing here.
    let fmean = |v: &[f64]| stats::fmean(v.iter().copied()).unwrap_or(f64::NAN);
    let var = |v: &[f64]| stats::variance(v.iter().copied()).unwrap_or(f64::NAN);
    // The shift d² of sites `xs` with read counts `xn`, and its standard error.
    let est = |xn: &[i64], xs: &[f64]| {
        let mean_n = stats::fmean(xn.iter().map(|&n| n as f64)).unwrap_or(f64::NAN);
        let scale = 4.0 * (mean_n - 1.0);
        let d2 = (fmean(xs) - fmean(&a)) / scale;
        let se = (var(xs) / xs.len() as f64 + var(&a) / a.len() as f64).sqrt() / scale;
        (d2, se)
    };
    let (d2, se) = est(&xn, &xs);
    let mut bins: [BinRange; X_BINS.len()] = [None; X_BINS.len()];
    for (i, bin) in bins.iter_mut().enumerate() {
        let (bn, bs): (Vec<i64>, Vec<f64>) = xn
            .iter()
            .zip(&xs)
            .zip(&xb)
            .filter(|&(_, &b)| b == Some(i))
            .map(|((&n, &u), _)| (n, u))
            .unzip();
        if bs.len() >= MIN_BIN_HETS {
            let (d2, se) = est(&bn, &bs);
            *bin = Some((af_loss(d2), af_loss(d2 - Z95 * se), af_loss(d2 + Z95 * se)));
        }
    }
    Ok(Ok((
        Af {
            sites: xs.len(),
            loss: af_loss(d2),
            low: af_loss(d2 - Z95 * se),
            high: af_loss(d2 + Z95 * se),
            neutral_low: 2.0 * py_max0(d2 - Z95 * se).sqrt(),
        },
        bins,
    )))
}

/// How far along chrX the change a pooled estimate reads runs, from its
/// [`X_BINS`] stretches.
#[derive(Debug)]
enum Extent {
    /// Every stretch has the data to read, each reads a shift of its own (its
    /// 95% range lies above zero), and their 95% ranges and the pooled
    /// `[low, high]` share a common value: a loss of one X.
    Whole,
    /// One stretch reads a shift whose low end is above [`FLOOR`] and
    /// another one whose high end is below it: a change in part of chrX.
    Part(String),
    /// Neither: a stretch has too little data, a stretch's range is too wide
    /// to show a shift or its absence, or the stretches are shifted by
    /// different amounts with none clearly unshifted. The extent is not
    /// known. Each holds each stretch's shift in words, for the reason.
    Unresolved(String),
}

/// The [`Extent`] of a pooled estimate with 95% range `[low, high]`.
fn extent(bins: &[BinRange; X_BINS.len()], low: f64, high: f64) -> Extent {
    let read: Vec<(f64, f64, f64)> = bins.iter().flatten().copied().collect();
    let shifted = read.iter().any(|&(_, lo, _)| lo > FLOOR);
    let flat = read.iter().any(|&(_, _, hi)| hi < FLOOR);
    let each = || {
        X_BINS
            .iter()
            .zip(bins)
            .map(|(&(name, _, _), b)| match b {
                Some((f, lo, hi)) => format!(
                    "{name} {} ({} to {})",
                    fmt::percent(*f, 0),
                    fmt::percent(*lo, 0),
                    fmt::percent(*hi, 0)
                ),
                None => format!("{name} too little data"),
            })
            .collect::<Vec<_>>()
            .join(", ")
    };
    // Overlap with a wide pooled range alone can hide mutually incompatible shifts.
    let common_low = read.iter().fold(low, |left, &(_, lo, _)| left.max(lo));
    let common_high = read.iter().fold(high, |right, &(_, _, hi)| right.min(hi));
    if shifted && flat {
        Extent::Part(each())
    } else if read.len() == X_BINS.len()
        && read.iter().all(|&(_, lo, _)| lo > 0.0)
        && common_low <= common_high
    {
        Extent::Whole
    } else {
        Extent::Unresolved(each())
    }
}

fn fmt3(v: f64) -> String {
    fmt::fixed(v, 3)
}

/// The mosaic rows for one sample, in [`KEYS`] order, from its table's
/// other rows and the two inputs (`None` or empty when there is none).
pub fn estimate(
    table: &[(String, String)],
    regions: Option<&str>,
    vcf: Option<&str>,
) -> Vec<(&'static str, String)> {
    let mut row: Vec<(&'static str, String)> = KEYS.iter().map(|&k| (k, String::new())).collect();
    let mut set = |key: &str, v: String| {
        if let Some(slot) = row.iter_mut().find(|(k, _)| *k == key) {
            slot.1 = v;
        }
    };
    // The last row of a key wins, as dict() keeps it.
    let get = |key: &str| {
        table
            .iter()
            .rev()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    };
    let (sex, source) = match Sex::parse(get("inferred_sex")) {
        Some(s) => (Some(s), "reads"),
        None => (Sex::parse(get("declared_sex")), "declared"),
    };
    set("mosaic_floor", fmt3(FLOOR));
    let Some(sex) = sex else {
        set("mosaic_call", "not_estimated".to_owned());
        set(
            "mosaic_reason",
            "no sex: none declared and somalier could not tell it from the reads".to_owned(),
        );
        return row;
    };
    let chrom = sex.chrom();
    set("mosaic_sex", sex.name().to_owned());
    set("mosaic_sex_from", source.to_owned());
    set("mosaic_chrom", format!("chr{chrom}"));
    set("mosaic_depth_ratio_expected", fmt::fixed(sex.expected(), 1));
    let mut why: Vec<String> = Vec::new();
    let (mut dep_lo, mut dep_hi, mut af_lo, mut af_neutral_lo) = (None, None, None, None);
    let mut af_refutes = false;
    let mut depth_better_guide = false;
    // Men's chrY is not cut into stretches: its call reads the pooled range.
    let (mut dep_extent, mut af_extent) = (Extent::Whole, Extent::Whole);
    match regions.filter(|p| !p.is_empty()) {
        None => why.push(
            "no mosdepth windows (step 16b's <sample>.regions.bed.gz): depth not read".to_owned(),
        ),
        Some(path) => match depth_estimate_bins(path, sex) {
            Ok(Ok((d, bins))) => {
                if sex == Sex::Female {
                    dep_extent = extent(&bins, d.low, d.high);
                }
                set("mosaic_depth_ratio", fmt3(d.ratio));
                set("mosaic_depth_blocks", d.blocks.to_string());
                set("mosaic_loss_depth", fmt3(d.loss));
                set("mosaic_loss_depth_low", fmt3(d.low));
                set("mosaic_loss_depth_high", fmt3(d.high));
                (dep_lo, dep_hi) = (Some(d.low), Some(d.high));
            }
            Ok(Err(reason)) => why.push(format!("depth not estimated: {reason}")),
            Err(e) => why.push(format!(
                "depth not estimated: could not read {}: {e}",
                basename(path)
            )),
        },
    }
    if sex == Sex::Female {
        match vcf.filter(|p| !p.is_empty()) {
            None => why.push("no VCF: chrX allele fractions not read".to_owned()),
            Some(path) => match af_estimate_bins(path) {
                Ok(Ok((a, bins))) => {
                    af_extent = extent(&bins, a.low, a.high);
                    set("mosaic_x_het_sites", a.sites.to_string());
                    set("mosaic_loss_af", fmt3(a.loss));
                    set("mosaic_loss_af_low", fmt3(a.low));
                    set("mosaic_loss_af_high", fmt3(a.high));
                    af_lo = Some(a.low);
                    af_neutral_lo = Some(a.neutral_low);
                    // Only sites still called 0/1 count, and the sites that
                    // move most are the ones a germline caller calls
                    // homozygous, so a large loss reads smaller.
                    why.push(
                        "the allele-fraction estimate is a lower bound: sites the caller no longer calls \
                         heterozygous are left out, so a large loss reads smaller"
                            .to_owned(),
                    );
                    af_refutes = a.high < FLOOR
                        && dep_lo.is_some_and(|l| l > FLOOR)
                        && dep_hi.is_some_and(|h| h < SMALL_LOSS);
                    if !af_refutes && dep_lo.is_some_and(|l| l > a.high) {
                        depth_better_guide = true;
                    }
                }
                Ok(Err(reason)) => why.push(format!("allele fractions not estimated: {reason}")),
                Err(e) => why.push(format!(
                    "allele fractions not estimated: could not read {}: {e}",
                    basename(path)
                )),
            },
        }
    }
    let what = match sex {
        Sex::Male => "the Y",
        Sex::Female => "one X",
    };
    let floor = fmt::percent(FLOOR, 0);
    let call = if dep_lo.is_none() && af_lo.is_none() {
        "not_estimated"
    } else if dep_hi.is_some_and(|h| h < -FLOOR) {
        // An extra copy also shifts chrX allele fractions (1/3 and 2/3 in
        // 47,XXX), so an excess is read before them.
        let (copies, karyotype) = match sex {
            Sex::Male => ("one copy", "47,XYY"),
            Sex::Female => ("two copies", "47,XXX"),
        };
        if dep_hi.is_some_and(|h| h <= -WHOLE_COPY) {
            why.insert(
                0,
                format!(
                    "more chr{chrom} depth than {copies}, near a whole extra copy: {karyotype} when \
                     every cell has it, or a gain of part of chr{chrom}; not a loss, and only a karyotype \
                     or a chromosomal microarray can tell which"
                ),
            );
            "gain"
        } else {
            why.insert(
                0,
                format!(
                    "more chr{chrom} depth than {copies}, but the 95% range does not establish a \
                     near-whole extra copy: a depth bias of this library or a gain in a share of the cells; not a \
                     loss"
                ),
            );
            "not_detected"
        }
    } else if af_refutes {
        why.insert(
            0,
            format!(
                "depth reads a loss of {what} in more than {floor} and less than {} of the cells, but \
                 the chrX allele fractions put it below {floor}, and a loss that small leaves its sites \
                 heterozygous, so they would show it: the two disagree and no loss is called (a depth \
                 bias of this library, or cells that lost different copies of chrX, can read like this)",
                fmt::percent(SMALL_LOSS, 0)
            ),
        );
        "inconclusive"
    } else if dep_lo.is_some_and(|l| l > FLOOR)
        && let Some(call) = not_whole(&mut why, "depth", false, &dep_extent)
    {
        call
    } else if dep_lo.is_some_and(|l| l > FLOOR)
        && let Extent::Part(each) = &af_extent
    {
        why.insert(
            0,
            format!(
                "chrX depth is shifted across all five stretches, but chrX allele fractions moved \
                 only in part of the chromosome (each stretch's shift as the share of the cells it \
                 would be if one X were lost there, and 95% range: {each}): extent is unresolved \
                 between a loss of one X and a change in part of chrX; the pooled shares are what \
                 the shift would be if it were a loss of a whole X"
            ),
        );
        "extent_unresolved"
    } else if dep_lo.is_some_and(|l| l > FLOOR) {
        let note = if sex == Sex::Female {
            format!(
                "the low end of the 95% range is above {floor}: a share of the cells lost {what} \
                 (checked across five stretches of chrX; a large change that spares only the ends \
                 can read the same)"
            )
        } else {
            format!(
                "the low end of the 95% range is above {floor}: a share of the cells lost {what}"
            )
        };
        why.insert(0, note);
        "detected"
    } else if af_lo.is_some_and(|l| l > FLOOR)
        && matches!(af_extent, Extent::Part(_))
        && let Some(call) = not_whole(&mut why, "allele fractions", true, &af_extent)
    {
        call
    } else if af_neutral_lo.is_some_and(|l| l > FLOOR)
        && let Some(call) = not_whole(&mut why, "allele fractions", true, &af_extent)
    {
        call
    } else if af_neutral_lo.is_some_and(|l| l > FLOOR) {
        // One X lost, one X lost and the other copied, and an extra X all
        // shift the allele fractions; without depth that shows which, the
        // copy state is unresolved, and the call rests on the smallest
        // reading, the copy-neutral one.
        why.insert(
            0,
            format!(
                "chrX allele fractions are shifted beyond {floor} of the cells under every copy state, \
                 but its depth does not show a loss: copy state unresolved (one X lost, one X lost and \
                 the other copied (copy-neutral), or an extra X in a share of the cells)"
            ),
        );
        "imbalance"
    } else if af_lo.is_some_and(|l| l > FLOOR) {
        why.insert(
            0,
            format!(
                "chrX allele fractions are shifted, but read as copy-neutral (one X lost and the other \
                 copied) the low end of the 95% range is not above {floor}, and its depth does not show \
                 a loss; below that this estimate cannot tell a shift from noise between libraries"
            ),
        );
        "not_detected"
    } else {
        why.insert(
            0,
            format!(
                "the 95% range does not put a loss of {what} above {floor}; \
                 below that the depth estimate cannot tell a loss from noise between libraries"
            ),
        );
        "not_detected"
    };
    if call == "not_detected" && sex == Sex::Female && af_lo.is_none() {
        // Depth sees a lost X; one lost and the other copied leaves the
        // depth as it was, and only the allele fractions show it. This holds
        // for every negative read from depth alone, a small excess too.
        why.insert(
            1,
            "from depth only: a copy-neutral loss (one X lost and the other copied) \
             leaves the depth unchanged and was not assessed"
                .to_owned(),
        );
    }
    // DNA from another person moves sex-chromosome depth and chrX allele
    // fractions the way a mosaic loss does (an XX sample with 20% XY DNA
    // reads chrX at 0.9 of two copies), so with step 33's contamination
    // flag, or an uncertain contamination estimate, a shift is not called a
    // loss, and a shift of the chrX allele fractions alone is not called an
    // imbalance. A gain is left as it is: DNA mixed in from a typical XY or XX
    // person only lowers the share of reads of the chromosome measured
    // (chrY in an XY sample, chrX in an XX one), it cannot raise it.
    let contaminated = get("contamination") == Some("warn");
    let unsure = get("contamination_confidence") == Some("uncertain");
    let call = if matches!(
        call,
        "detected" | "imbalance" | "extent_unresolved" | "regional"
    ) && (contaminated || unsure)
    {
        let cause = if contaminated {
            format!(
                "possible contamination (FREEMIX {})",
                get("freemix").unwrap_or("?")
            )
        } else {
            "the contamination estimate is uncertain".to_owned()
        };
        why[0] = if call == "regional" {
            format!(
                "inconclusive: a regional shift in part of chrX was seen, but {cause}, and DNA \
                 from another person shifts sex-chromosome depth and allele fractions the same \
                 way, so where the shift comes from cannot be told"
            )
        } else if call == "extent_unresolved" {
            format!(
                "inconclusive: a chrX shift of unknown extent was seen, but {cause}, and DNA from \
                 another person shifts sex-chromosome depth and allele fractions the same way, so \
                 where the shift comes from cannot be told"
            )
        } else if call == "imbalance" || !dep_lo.is_some_and(|l| l > FLOOR) {
            format!(
                "inconclusive: chrX allele fractions are shifted beyond {floor} of the cells, but \
                 {cause}, and DNA from another person shifts them the same way, so the shift may \
                 not be in this person's own cells"
            )
        } else {
            format!(
                "inconclusive: the estimates put a loss of {what} above {floor}, but {cause}, and DNA \
                 from another person shifts sex-chromosome depth and allele fractions the same way"
            )
        };
        "not_estimated"
    } else {
        call
    };
    if call == "regional" {
        // The pooled shares read the change as one X lost in a share of the
        // cells, which it is not.
        for k in [
            "mosaic_loss_depth",
            "mosaic_loss_depth_low",
            "mosaic_loss_depth_high",
            "mosaic_loss_af",
            "mosaic_loss_af_low",
            "mosaic_loss_af_high",
        ] {
            set(k, String::new());
        }
    }
    if depth_better_guide && matches!(call, "detected" | "imbalance") {
        why.push(
            "the depth estimate is clearly larger and is the better guide to the share".to_owned(),
        );
    }
    set("mosaic_call", call.to_owned());
    set("mosaic_reason", why.join("; "));
    row
}

/// The call, and its reason first in `why`, when `what` (depth or allele
/// fractions) reads a loss above the floor pooled but its stretches do not
/// show it along all of chrX: `regional` or `extent_unresolved`. `None`,
/// and no reason, for [`Extent::Whole`].
fn not_whole(
    why: &mut Vec<String>,
    what: &str,
    allele_only: bool,
    extent: &Extent,
) -> Option<&'static str> {
    let floor = fmt::percent(FLOOR, 0);
    let (call, words) = match (extent, allele_only) {
        (Extent::Part(each), false) => (
            "regional",
            format!(
                "chrX {what} moved unevenly across the chromosome (each stretch's shift as the \
                 share of the cells it would be if one X were lost there, and 95% range: {each}): \
                 a regional shift in chrX (such as a deletion); the data do not show a loss along \
                 the whole X above {floor}, and the share of the cells is not estimated"
            ),
        ),
        (Extent::Part(each), true) => (
            "regional",
            format!(
                "chrX {what} moved unevenly across the chromosome (each stretch's shift as the \
                 share of the cells it would be if one X were lost there, and 95% range: {each}): \
                 a regional shift in chrX (such as a deletion, copy-neutral loss of heterozygosity, \
                 or gain); the data do not show a shift along the whole X above {floor}, and the \
                 share of the cells is not estimated"
            ),
        ),
        (Extent::Unresolved(each), false) => (
            "extent_unresolved",
            format!(
                "chrX {what}, pooled, read a loss above {floor}, but its stretches do not show \
                 that it runs along all of chrX (each stretch's shift as the share of the cells \
                 it would be if one X were lost there, and 95% range: {each}): a loss of one X \
                 in a share of the cells or a change in part of chrX, such as a deletion; the \
                 pooled shares are what the shift would be if it were a loss of a whole X"
            ),
        ),
        (Extent::Unresolved(each), true) => (
            "extent_unresolved",
            format!(
                "chrX {what}, pooled, are shifted beyond {floor} of the cells under every copy \
                 state, but depth does not show a loss and its stretches do not show that it runs \
                 along all of chrX (each stretch's shift as the share of the cells it would be if \
                 one X were lost there, and 95% range: {each}): copy state unresolved (one X lost, \
                 one X lost and the other copied (copy-neutral), or an extra X in a share of the \
                 cells) or a change in part of chrX; the pooled shares are what the shift would be \
                 if it were a loss of a whole X"
            ),
        ),
        (Extent::Whole, _) => return None,
    };
    why.insert(0, words);
    Some(call)
}

/// Step 33's key/value table: its rows after the `key\tvalue` header, a row
/// without a tab read as a key with an empty value. Blank lines are skipped.
pub fn read_table(path: &str) -> Result<Vec<(String, String)>, String> {
    let file = std::fs::File::open(path).map_err(|e| ReadError::io(&e, path, 0).message)?;
    let mut lines = Lines::new(io::BufReader::new(file), Utf8::Strict);
    let mut rows: Vec<(String, Option<String>)> = Vec::new();
    let mut line = String::new();
    let mut n: u64 = 0;
    loop {
        match lines.read_line(&mut line) {
            Ok(true) => n += 1,
            Ok(false) => break,
            Err(e) => return Err(ReadError::io(&e, path, n + 1).message),
        }
        if text::strip(&line, None).is_empty() {
            continue;
        }
        let l = text::rstrip(&line, Some("\n"));
        rows.push(match l.split_once('\t') {
            Some((k, v)) => (k.to_owned(), Some(v.to_owned())),
            None => (l.to_owned(), None),
        });
    }
    match rows.first() {
        Some((k, Some(v))) if k == "key" && v == "value" => {}
        _ => return Err(format!("{path} is not a key/value table")),
    }
    Ok(rows
        .into_iter()
        .skip(1)
        .map(|(k, v)| (k, v.unwrap_or_default()))
        .collect())
}

const USAGE: &str = "usage: og qc sex-loss [-h] --table TABLE [--regions REGIONS] [--vcf VCF]\n";

const HELP: &str = "
Mosaic loss of chromosome Y (men) or of one X (women) in the cells the DNA
came from, estimated from mosdepth's windows and from the VCF's allele
fractions. Adds the mosaic_* rows to step 33's table.

options:
  -h, --help         show this help message and exit
  --table TABLE      the step 33 table; the rows are added to it
  --regions REGIONS  mosdepth's <sample>.regions.bed.gz (step 16b, --by 500)
  --vcf VCF          the sample's VCF (GT and AD), for the chrX allele fractions of a woman
";

fn usage_error(msg: &str) -> u8 {
    eprint!("{USAGE}");
    eprintln!("og qc sex-loss: error: {msg}");
    2
}

/// `og qc sex-loss ARGS`: the exit code. 1 when the table cannot be read or
/// written; a missing or unreadable regions file or VCF is a reason row.
pub fn cli(args: &[String]) -> u8 {
    let (mut table, mut regions, mut vcf) = (None, None, None);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if arg == "-h" || arg == "--help" {
            print!("{USAGE}{HELP}");
            return 0;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f, Some(v.to_owned())),
            _ => (arg.as_str(), None),
        };
        let slot = match flag {
            "--table" => &mut table,
            "--regions" => &mut regions,
            "--vcf" => &mut vcf,
            _ => return usage_error(&format!("unrecognized arguments: {arg}")),
        };
        let value = match inline {
            Some(v) => v,
            None => match it.next() {
                Some(v) if !(v.starts_with('-') && v.len() > 1) => v.clone(),
                _ => return usage_error(&format!("argument {flag}: expected one argument")),
            },
        };
        *slot = Some(value);
    }
    let Some(table) = table else {
        return usage_error("the following arguments are required: --table");
    };
    let rows = match read_table(&table) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("ERROR: {e}");
            return 1;
        }
    };
    // A rerun replaces the rows of the last one.
    let kept: Vec<(String, String)> = rows
        .into_iter()
        .filter(|(k, _)| !k.starts_with("mosaic_"))
        .collect();
    let mosaic = estimate(&kept, regions.as_deref(), vcf.as_deref());
    let write = || -> io::Result<()> {
        let mut out = og_io::AtomicFile::create(&table)?;
        out.write_all(b"key\tvalue\n")?;
        for (k, v) in &kept {
            writeln!(out, "{k}\t{v}")?;
        }
        for (k, v) in &mosaic {
            writeln!(out, "{k}\t{v}")?;
        }
        out.commit()
    };
    if let Err(e) = write() {
        eprintln!("ERROR: could not write {table}: {e}");
        return 1;
    }
    let mut stdout = io::stdout().lock();
    for (k, v) in &mosaic {
        if writeln!(stdout, "  {k}: {v}").is_err() {
            return 1;
        }
    }
    0
}

#[cfg(test)]
mod tests;
