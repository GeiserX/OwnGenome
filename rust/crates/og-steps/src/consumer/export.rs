//! `og consumer export`: every site of the table genotyped from the gVCF,
//! written in the 23andMe layout and the AncestryDNA layout, each zipped,
//! with a summary table.
//!
//! A site inside a confident reference block (GT 0/0, GQ 20 or more or no
//! GQ, FILTER PASS, `.` or `RefCall`) is homozygous reference; a site with
//! no gVCF record, a no-call, a filtered call, a weaker reference call or
//! one inside a deletion is `--` (AncestryDNA: `0 0`). A gVCF with more
//! than one sample column is read only for the column `--sample` names.
//! Both files are read back with the strict
//! reader ([`super::check`]) before they are zipped. Exit 1 when a file
//! fails it, or when the gVCF's reference bases disagree with the site table
//! (the gVCF is not on GRCh38, or the table is wrong).
//!
//! The gVCF is read once, BGZF on many cores, and nothing is allocated per
//! line or per site. A site takes 24 bytes, so the whole chip list fits in
//! about 15 MB. Each file is made one line at a time, read by the strict
//! reader and deflated as it goes, so only its compressed bytes are held.
//!
//! Deliberately unlike `bin/export_consumer.py`:
//! - the zips are the same bytes for the same input: each member carries
//!   the date of the header, not the time of the run, and the date is
//!   `--date`, else `SOURCE_DATE_EPOCH`, else today (UTC);
//! - the strict reader runs on the text as it is made, so no `.txt` file is
//!   written beside the zips (both still are when the reader fails), and a
//!   good export removes the `.txt` files a failed one left;
//! - a call of more than two alleles stops the export, naming the site,
//!   where the Python wrote a file that then failed its own strict reader;
//! - a negative GT index names no allele: the site is an unreadable
//!   genotype (`--`) and the record is not a called deletion, where the
//!   Python read -1 as the last ALT;
//! - a site row whose positions are not whole numbers from 0 to 2^32 - 1,
//!   or whose GRCh38 base is not one character, is refused as not a site
//!   row;
//! - a reference answer (GT all 0) needs GQ 20 or more, or no GQ, and
//!   FILTER PASS, `.` or `RefCall` (decision D10): a GQ 3 or `LowQual`
//!   block is `--`, where the Python wrote the reference bases;
//! - a gVCF of several samples is read for the column `--sample` names and
//!   refused when none is, where the Python read the first column.

use std::fmt::{self, Write as _};
use std::io::{BufRead, Write};
use std::num::NonZero;
use std::time::{SystemTime, UNIX_EPOCH};

use og_io::{AtomicFile, Lines, Utf8};
use pycompat::num::{ParseError, parse_int};
use rustc_hash::FxHashSet;

use super::check::{self, Layout};
use super::zip::{self, DosDate};
use super::{
    Args, CHROMS, Fail, MT, TABLE_FORMAT, Usage, X, Y, basename, chrom_index, gvcf_contig, head,
    path_join, py_repr, py_repr_list, report,
};

pub(crate) const DOC_URL: &str =
    "https://github.com/GeiserX/OwnGenome/blob/main/docs/40-export-consumer.md";
const SITES_HEADER: [&str; 7] = [
    "rsid", "chrom", "pos37", "ref37", "pos38", "ref38", "strand",
];
/// The X pseudoautosomal regions on GRCh37, 1-based inclusive (GRC).
const PAR37: [(u32, u32); 2] = [(60001, 2_699_520), (154_931_044, 155_260_560)];
/// ALT alleles that make a record a reference block.
const SYMBOLIC: [&[u8]; 3] = [b"<*>", b"<NON_REF>", b"."];
/// The lowest GQ of a reference answer (decision D10: GQ 20 reads, GQ 19
/// does not, a missing GQ stays readable).
const MIN_GQ: i64 = 20;
/// The column of the first sample.
const FIRST_SAMPLE: usize = 9;
/// GRCh38 primary chromosome lengths in [`CHROMS`] order.
/// https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes
const GRCH38_LENGTHS: [i64; CHROMS.len()] = [
    248_956_422,
    242_193_529,
    198_295_559,
    190_214_555,
    181_538_259,
    170_805_979,
    159_345_973,
    145_138_636,
    138_394_717,
    133_797_422,
    135_086_622,
    133_275_309,
    114_364_328,
    107_043_718,
    101_991_189,
    90_338_345,
    83_257_441,
    80_373_285,
    58_617_616,
    64_444_167,
    46_709_983,
    50_818_468,
    156_040_895,
    57_227_415,
    16_569,
];

/// An rsID as the table spells it: `rs<n>` and `i<n>` without leading
/// zeros are kept as numbers; anything else as text in [`Table::names`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RsId {
    Rs(u32),
    I(u32),
    Name(u32),
}

impl RsId {
    fn new(s: &str, names: &mut Vec<Box<str>>) -> RsId {
        let number = |d: &str| {
            (!d.is_empty()
                && d.bytes().all(|c| c.is_ascii_digit())
                && (d == "0" || !d.starts_with('0')))
            .then(|| d.parse::<u32>().ok())
            .flatten()
        };
        if let Some(n) = s.strip_prefix("rs").and_then(number) {
            return RsId::Rs(n);
        }
        if let Some(n) = s.strip_prefix('i').and_then(number) {
            return RsId::I(n);
        }
        names.push(s.into());
        RsId::Name(u32::try_from(names.len() - 1).expect("fewer than 2^32 names"))
    }
}

/// Why a site has no genotype; [`fmt::Display`] is the reason the summary
/// counts it under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Why {
    NoGenotype,
    NoCallInGvcf,
    Unreadable,
    InsideDeletion,
    RefMismatch,
    Filtered,
    WeakReference,
    Symbolic,
    NoRecord,
    ChrYFemale,
    HaploidHet,
    OneAllele,
}

impl fmt::Display for Why {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Why::NoGenotype => "no genotype",
            Why::NoCallInGvcf => "no-call in the gVCF",
            Why::Unreadable => "unreadable genotype",
            Why::InsideDeletion => "inside a deletion or a longer allele",
            Why::RefMismatch => "reference base differs from the site table",
            Why::Filtered => "filtered call",
            Why::WeakReference => "weak reference call (GQ below 20, zero depth, or filtered)",
            Why::Symbolic => "symbolic allele",
            Why::NoRecord => "no gVCF record",
            Why::ChrYFemale => "chrY site of a female sample",
            Why::HaploidHet => {
                "two alleles on a haploid site (chrM heteroplasmy, or male chrX/chrY)"
            }
            Why::OneAllele => "one allele at a two-copy site",
        })
    }
}

/// The genotype of a site.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Call {
    /// Not reached yet.
    Unset,
    No(Why),
    /// One or two bases, GRCh38 + strand (after [`finalise`]: the letters
    /// written, GRCh37 + strand, sorted).
    Bases {
        n: u8,
        b: [u8; 2],
    },
    /// A genotype of more than two alleles (never in a DeepVariant gVCF).
    Many(u8),
}

/// One site of the table.
#[derive(Debug, Clone, Copy)]
struct Site {
    rsid: RsId,
    pos37: u32,
    pos38: u32,
    chrom: u8,
    ref38: u8,
    minus: bool,
    call: Call,
    /// The call came from a reference block (or from inside a record that
    /// starts before the site), not from a variant record at the site.
    from_block: bool,
}

/// The site table: its `## key: value` lines and its sites in file order.
struct Table {
    meta: Vec<(String, String)>,
    sites: Vec<Site>,
    names: Vec<Box<str>>,
}

impl Table {
    fn meta(&self, key: &str) -> Option<&str> {
        self.meta
            .iter()
            .rev()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    fn rsid(&self, id: RsId, buf: &mut String) {
        buf.clear();
        match id {
            RsId::Rs(n) => {
                buf.push_str("rs");
                buf.push_str(&n.to_string());
            }
            RsId::I(n) => {
                buf.push('i');
                buf.push_str(&n.to_string());
            }
            RsId::Name(i) => buf.push_str(&self.names[i as usize]),
        }
    }

    /// The order of two rsIDs as strings.
    fn rsid_cmp(&self, a: RsId, b: RsId) -> std::cmp::Ordering {
        if a == b {
            return std::cmp::Ordering::Equal;
        }
        let (mut x, mut y) = (String::new(), String::new());
        self.rsid(a, &mut x);
        self.rsid(b, &mut y);
        x.cmp(&y)
    }
}

/// The table's `## table_format:` value must open with [`TABLE_FORMAT`]. A
/// table with no such line was built before og took each site's strand from
/// the liftover chain: its strand is wrong at sites on inverted blocks, so
/// it would export the complement of the chip's bases there. setup.sh
/// rebuilds a table that is not the pinned build.
fn check_format(path: &str, format: Option<&str>) -> Result<(), Fail> {
    let fix = "rebuild it with ./scripts/setup.sh --consumer-sites <genome_dir>, \
               which replaces a site table that is not the pinned build";
    match format.and_then(|v| v.split_whitespace().next()) {
        Some(TABLE_FORMAT) => Ok(()),
        Some(other) => Err(Fail::input(format!(
            "{path}: site table format {other}, and this og reads format {TABLE_FORMAT}: {fix}"
        ))),
        None => Err(Fail::input(format!(
            "{path}: the site table has no '## table_format: {TABLE_FORMAT}' line, so it was built \
             before og took each site's strand from the liftover chain, and it exports wrong bases \
             at sites on inverted blocks: {fix}"
        ))),
    }
}

fn read_table(path: &str) -> Result<Table, Fail> {
    let input = og_io::open(path).map_err(|e| Fail::io(path, &e))?;
    let mut lines = Lines::new(input, Utf8::Replace);
    let mut t = Table {
        meta: Vec::new(),
        sites: Vec::new(),
        names: Vec::new(),
    };
    let mut have_cols = false;
    let mut raw = String::new();
    let mut n = 0usize;
    while lines.read_line(&mut raw).map_err(|e| Fail::io(path, &e))? {
        n += 1;
        let line = raw.trim_end_matches(['\r', '\n']);
        if let Some(kv) = line.strip_prefix("## ") {
            let (k, v) = kv.split_once(": ").unwrap_or((kv, ""));
            // The table is the template less the sites dropped, so room for
            // the template's sites spares the copies of a growing list.
            if k == "template_sites"
                && t.sites.is_empty()
                && let Ok(n) = v.parse::<usize>()
            {
                t.sites.reserve_exact(n.min(1 << 22));
            }
            t.meta.push((k.to_owned(), v.to_owned()));
            continue;
        }
        if let Some(cols) = line.strip_prefix('#') {
            let cols: Vec<&str> = cols.split('\t').collect();
            if cols != SITES_HEADER {
                return Err(Fail::input(format!(
                    "{path}: columns {}, want {}",
                    py_repr_list(&cols),
                    py_repr_list(&SITES_HEADER)
                )));
            }
            check_format(path, t.meta("table_format"))?;
            have_cols = true;
            continue;
        }
        if line.is_empty() {
            continue;
        }
        if !have_cols {
            return Err(Fail::input(format!(
                "{path}: no '#rsid ...' column line before the sites"
            )));
        }
        let bad = || {
            Fail::input(format!(
                "{path} line {n}: not a site row: {}",
                py_repr(head(line, 80))
            ))
        };
        let c: Vec<&str> = line.split('\t').collect();
        // `c[6] not in "+-"` is a substring test: "", "+", "-" and "+-" pass.
        if c.len() != 7 || !matches!(c[6], "" | "+" | "-" | "+-") {
            return Err(bad());
        }
        let chrom = chrom_index(c[1]).ok_or_else(bad)?;
        let pos = |s: &str| {
            parse_int(s)
                .ok()
                .and_then(|v| u32::try_from(v).ok())
                .ok_or_else(bad)
        };
        let (pos37, pos38) = (pos(c[2])?, pos(c[4])?);
        let [ref38] = c[5].as_bytes() else {
            return Err(bad());
        };
        let rsid = RsId::new(c[0], &mut t.names);
        t.sites.push(Site {
            rsid,
            pos37,
            pos38,
            chrom,
            ref38: *ref38,
            minus: c[6] == "-",
            call: Call::Unset,
            from_block: false,
        });
    }
    if t.sites.is_empty() {
        return Err(Fail::input(format!("{path} holds no site")));
    }
    // A table built from a far larger template, or one with no
    // template_sites line, gives back what it does not use.
    if t.sites.capacity() - t.sites.len() > t.sites.len() / 8 {
        t.sites.shrink_to_fit();
    }
    Ok(t)
}

/// The pseudoautosomal regions of GRCh38 by contig, 1-based inclusive.
type Par = Vec<(String, i128, i128)>;

fn read_par(path: Option<&str>) -> Result<Par, Fail> {
    // `if not path`: no option and an empty one both mean no PAR.
    let Some(path) = path.filter(|p| !p.is_empty()) else {
        return Ok(Vec::new());
    };
    let text = std::fs::read(path).map_err(|e| Fail::io(path, &e))?;
    let text = String::from_utf8_lossy(&text);
    let mut par = Vec::new();
    for line in text.lines() {
        let c: Vec<&str> = pycompat::text::split(line, None, None);
        if c.len() >= 3 {
            let num = |s: &str| {
                parse_int(s)
                    .map_err(|_| Fail::data(format!("{path}: {} is not a number", py_repr(s))))
            };
            par.push((c[0].to_owned(), num(c[1])? + 1, num(c[2])?));
        }
    }
    Ok(par)
}

fn in_par(par: &Par, contig: &str, pos: u32) -> bool {
    let pos = i128::from(pos);
    par.iter()
        .any(|(c, s, e)| c == contig && *s <= pos && pos <= *e)
}

/// The counts the summary reports.
#[derive(Debug, Default)]
struct Tally {
    reference_checked: u64,
    reference_mismatch: u64,
}

/// Python's `str.find(sub, start)` for one byte: -1 when absent.
fn find(s: &[u8], c: u8, start: isize) -> isize {
    let from = usize::try_from(start).unwrap_or(0);
    if from > s.len() {
        return -1;
    }
    memchr::memchr(c, &s[from..]).map_or(-1, |i| (from + i) as isize)
}

/// Python's `s[a:b]` with negative indices counted from the end.
fn slice(s: &[u8], a: isize, b: isize) -> &[u8] {
    let len = s.len() as isize;
    let fix = |i: isize| {
        if i < 0 { (len + i).max(0) } else { i.min(len) }
    };
    let (a, b) = (fix(a), fix(b));
    if a >= b {
        &[]
    } else {
        &s[a as usize..b as usize]
    }
}

/// Python's `int()` of a byte string, as i64. Plain digits, what every
/// record holds, are read in place; anything else goes through
/// `parse_int`, which allocates.
fn int(s: &[u8]) -> Option<i64> {
    if (1..=18).contains(&s.len()) && s.iter().all(u8::is_ascii_digit) {
        return Some(s.iter().fold(0, |v, &d| v * 10 + i64::from(d - b'0')));
    }
    let v = parse_int(std::str::from_utf8(s).ok()?).ok()?;
    i64::try_from(v).ok()
}

/// Finite float of a byte string (e.g. FreeBayes Float GQ like `8.5`).
fn float(s: &[u8]) -> Option<f64> {
    if let Some(n) = int(s) {
        return Some(n as f64);
    }
    pycompat::num::parse_float(std::str::from_utf8(s).ok()?)
        .ok()
        .filter(|v| v.is_finite())
}

fn is_reference_placeholder(alt: &[u8]) -> bool {
    SYMBOLIC.iter().any(|s| alt.eq_ignore_ascii_case(s))
}

/// Whether an ALT column holds a symbolic allele (`<DEL>`, `<DUP>`, `<CNV>`
/// and the like) other than a reference placeholder. Such a record covers
/// the bases up to its INFO/END, whatever the length of its REF.
fn has_symbolic_allele(alts: &[u8]) -> bool {
    alts.split(|&c| c == b',')
        .any(|a| a.first() == Some(&b'<') && !is_reference_placeholder(a))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum PhaseSet {
    Implicit,
    Explicit(i32),
    Unknown,
}

/// One parsed gVCF record.
struct Rec<'a> {
    pos: i64,
    end: i64,
    ref_: &'a [u8],
    /// The ALT column, alleles separated by commas.
    alts: &'a [u8],
    filter: &'a [u8],
    /// FORMAT and the sample read, when the line has both.
    sample: Option<(&'a [u8], &'a [u8])>,
}

impl Rec<'_> {
    fn is_block(&self) -> bool {
        self.alts().all(is_reference_placeholder)
    }

    fn alts(&self) -> impl Iterator<Item = &[u8]> {
        self.alts.split(|&c| c == b',')
    }

    /// The value of FORMAT key `key`, when the record has one.
    fn format(&self, key: &[u8]) -> Option<&[u8]> {
        let (fmt, smp) = self.sample?;
        let i = fmt.split(|&c| c == b':').position(|k| k == key)?;
        smp.split(|&c| c == b':').nth(i)
    }

    /// The GT value: `.` when the record has none. VCF 4.5 lets GT open
    /// with the first allele's phase indicator (`/0/1`, `|0|1`); it adds no
    /// allele, so one leading `/` or `|` is dropped. A second one is kept and
    /// reads as a missing allele.
    fn gt(&self) -> Option<&[u8]> {
        self.format(b"GT").map(|gt| match gt {
            [b'/' | b'|', rest @ ..] => rest,
            _ => gt,
        })
    }

    fn phase_set(&self) -> PhaseSet {
        // A phased GT without the PS subfield belongs to the implicit set.
        // A declared PS with no valid value does not identify a set.
        let declared = self
            .sample
            .is_some_and(|(fmt, _)| fmt.split(|&c| c == b':').any(|key| key == b"PS"));
        if !declared {
            return PhaseSet::Implicit;
        }
        self.format(b"PS")
            .and_then(|ps| std::str::from_utf8(ps).ok()?.parse::<i32>().ok())
            .filter(|&ps| ps >= 0)
            .map_or(PhaseSet::Unknown, PhaseSet::Explicit)
    }

    /// Whether the sample's own genotype filter, FORMAT/FT (VCF 4.3,
    /// 1.6.2), failed: a value other than missing, `.` or PASS. The site
    /// FILTER can say PASS while the sample's genotype did not.
    fn sample_filtered(&self) -> bool {
        self.format(b"FT")
            .is_some_and(|ft| !matches!(ft, b"" | b"." | b"PASS"))
    }

    /// Why a reference answer from this record is not confident: a FILTER
    /// other than PASS, `.` or DeepVariant's `RefCall` (its label for a
    /// candidate it called reference), a failed sample FT, a GQ below
    /// [`MIN_GQ`], or an explicit depth of 0 (`DP` at a site, `MIN_DP` over a
    /// reference block): no read is behind it. A GQ or depth that is missing
    /// or `.` stays readable (D10).
    fn weak_reference(&self) -> bool {
        !matches!(self.filter, b"PASS" | b"." | b"RefCall")
            || self.sample_filtered()
            || self
                .format(b"GQ")
                .and_then(float)
                .is_some_and(|gq| gq < MIN_GQ as f64)
            || [b"DP".as_slice(), b"MIN_DP"]
                .into_iter()
                .any(|k| self.format(k).and_then(int) == Some(0))
    }
}

/// `re.split(r"[/|]", gt)`.
fn gt_parts(gt: &[u8]) -> impl Iterator<Item = &[u8]> {
    gt.split(|&c| c == b'/' || c == b'|')
}

/// The END of `(?:^|;)END=(\d+)` in INFO, as Python's `re.search` finds it.
fn info_end(info: &[u8]) -> Option<i64> {
    let mut at = 0;
    while let Some(i) = memchr::memmem::find(&info[at..], b"END=") {
        let k = at + i;
        if k == 0 || info[k - 1] == b';' {
            let digits = info[k + 4..]
                .iter()
                .take_while(|c| c.is_ascii_digit())
                .count();
            if digits > 0 {
                return int(&info[k + 4..k + 4 + digits]);
            }
        }
        at = k + 1;
    }
    None
}

/// `parse_record`: the record of a line (without its newline), or None for
/// fewer than eight columns. Its sample is column `col` (0-based; 9 is the
/// first sample).
fn parse_record(line: &[u8], col: usize) -> Result<Option<Rec<'_>>, String> {
    // The first nine columns and the sample's; a line is parsed for nearly
    // every record, so nothing here allocates.
    let mut c: [&[u8]; 9] = [&[]; 9];
    let mut smp: Option<&[u8]> = None;
    let mut ncols = 0;
    for (k, field) in line.split(|&c| c == b'\t').enumerate() {
        if let Some(slot) = c.get_mut(k) {
            *slot = field;
        }
        ncols = k + 1;
        if k == col {
            smp = Some(field);
            break;
        }
    }
    if ncols < 8 {
        return Ok(None);
    }
    let pos = int(c[1]).ok_or_else(|| {
        format!(
            "position {} is not a number",
            py_repr(&String::from_utf8_lossy(c[1]))
        )
    })?;
    let mut end = pos + c[3].len() as i64 - 1;
    if let Some(e) = info_end(c[7]) {
        end = end.max(e);
    }
    Ok(Some(Rec {
        pos,
        end,
        ref_: c[3],
        alts: c[4],
        filter: c[6],
        sample: smp.filter(|_| ncols > 9).map(|s| (c[8], s)),
    }))
}

/// Whether GT marks a record as non-reference for deletion masking.
/// Numeric indexes must name an ALT. Other malformed parts retain the
/// conservative masking behavior of the original export.
fn nonref_gt(r: &Rec) -> bool {
    r.gt().is_some_and(|gt| {
        let n_alleles = 1 + r.alts().count() as i128;
        gt_parts(gt)
            .filter(|i| !matches!(*i, b"0" | b"." | b""))
            .any(|i| match std::str::from_utf8(i).map(parse_int) {
                Ok(Ok(k)) => (1..n_alleles).contains(&k),
                Ok(Err(ParseError::TooLarge)) => false,
                _ => true,
            })
    })
}

/// Whether a record with a symbolic ALT is a passing call of that allele
/// by the sample read, so its INFO/END span can mask the sites inside it:
/// the site FILTER is PASS or `.`, the sample's FORMAT/FT is missing, `.`
/// or PASS, and a GT index names a symbolic ALT. A sample that carries only
/// a sequence ALT of the same record, or a call that failed a filter, is no
/// evidence that the bases up to END are gone.
fn calls_symbolic_allele(r: &Rec) -> bool {
    if !matches!(r.filter, b"PASS" | b".")
        || r.format(b"FT")
            .is_some_and(|ft| !matches!(ft, b"" | b"." | b"PASS"))
    {
        return false;
    }
    let symbolic: Vec<bool> = r
        .alts()
        .map(|a| a.first() == Some(&b'<') && !is_reference_placeholder(a))
        .collect();
    r.gt().is_some_and(|gt| {
        gt_parts(gt).any(|i| match std::str::from_utf8(i).map(parse_int) {
            Ok(Ok(k)) => usize::try_from(k - 1).is_ok_and(|i| symbolic.get(i) == Some(&true)),
            _ => false,
        })
    })
}

/// `call_from_record`: the bases at `pos` from one record, or why none.
/// It runs once per site, so it reads the genotype in place, allocating
/// nothing.
fn call_from_record(r: &Rec, pos: i64, ref38: u8, tally: &mut Tally) -> Result<Call, String> {
    if r.sample.is_none() {
        return Ok(Call::No(Why::NoGenotype));
    }
    let gt = r.gt().unwrap_or(b".");
    if gt_parts(gt).any(|i| matches!(i, b"." | b"")) {
        return Ok(Call::No(Why::NoCallInGvcf));
    }
    // alleles = [ref] + alts, numbered from 0. An index outside them,
    // negative included, is unreadable (the Python read -1 as the last ALT).
    let n_alleles = 1 + r.alts().count() as i64;
    let allele = |i: &[u8]| -> Option<&[u8]> {
        let k = int(i)?;
        if !(0..n_alleles).contains(&k) {
            return None;
        }
        Some(if k == 0 {
            r.ref_
        } else {
            r.alts().nth(k as usize - 1).unwrap_or_default()
        })
    };
    if gt_parts(gt).any(|i| allele(i).is_none()) {
        return Ok(Call::No(Why::Unreadable));
    }
    let n = gt_parts(gt).count();
    if r.pos != pos {
        // The site lies inside a record that starts before it: a reference
        // block (each base is the reference) or a deletion.
        if gt_parts(gt).all(|i| i == b"0") && r.is_block() {
            if r.weak_reference() {
                return Ok(Call::No(Why::WeakReference));
            }
            return Ok(bases([ref38; 2], n));
        }
        return Ok(Call::No(Why::InsideDeletion));
    }
    let Some(&first) = r.ref_.first() else {
        return Err("a record with an empty REF".into());
    };
    tally.reference_checked += 1;
    if first.to_ascii_uppercase() != ref38 {
        tally.reference_mismatch += 1;
        return Ok(Call::No(Why::RefMismatch));
    }
    if (!matches!(r.filter, b"PASS" | b".") || r.sample_filtered())
        && gt_parts(gt).any(|i| i != b"0")
    {
        return Ok(Call::No(Why::Filtered));
    }
    if gt_parts(gt).all(|i| i == b"0") && r.weak_reference() {
        return Ok(Call::No(Why::WeakReference));
    }
    let mut out = [0u8; 2];
    for (k, i) in gt_parts(gt).enumerate() {
        match allele(i)
            .and_then(|a| a.first())
            .map(u8::to_ascii_uppercase)
        {
            Some(b @ (b'A' | b'C' | b'G' | b'T')) => {
                // The first base is the base at POS only for an allele as
                // long as REF (an SNV or MNP) or one that starts with REF's
                // base (a padded indel); a complex replacement of another
                // length does not say which of its bases sits at POS.
                if allele(i).is_some_and(|a| a.len() != r.ref_.len()) && b != ref38 {
                    return Ok(Call::No(Why::InsideDeletion));
                }
                if let Some(slot) = out.get_mut(k) {
                    *slot = b;
                }
            }
            _ => return Ok(Call::No(Why::Symbolic)),
        }
    }
    Ok(bases(out, n))
}

/// Recombine the ALT dosages of split biallelic SNV records. Each row can
/// establish copies of its own ALT only: 0 may stand for another row's ALT.
fn call_from_split_records<'a>(
    records: impl Iterator<Item = Result<Rec<'a>, String>> + Clone,
    ref38: u8,
    tally: &mut Tally,
) -> Result<Call, String> {
    // Count the site once after comparing all its REF alleles, even if
    // another field makes the genotype unreadable.
    for r in records.clone() {
        let r = r?;
        let Some(&reference) = r.ref_.first() else {
            return Err("a record with an empty REF".into());
        };
        if reference.to_ascii_uppercase() != ref38 {
            tally.reference_checked += 1;
            tally.reference_mismatch += 1;
            return Ok(Call::No(Why::RefMismatch));
        }
    }
    tally.reference_checked += 1;

    let mut seen = FxHashSet::default();
    let mut ploidy = 0;
    let mut phased_alt = [None; 2];
    let mut out = [ref38; 2];
    let mut n_alt = 0;
    for r in records {
        let r = r?;
        let mut concrete = r
            .alts()
            .enumerate()
            .filter(|(_, alt)| !is_reference_placeholder(alt));
        let (Some((index, [alt])), None) = (concrete.next(), concrete.next()) else {
            return Ok(Call::No(Why::Unreadable));
        };
        // GT still numbers every ALT column entry, including placeholders.
        let alt_index = index as i64 + 1;
        let alt = alt.to_ascii_uppercase();
        if r.ref_.len() != 1
            || !matches!(alt, b'A' | b'C' | b'G' | b'T')
            || alt == ref38
            || !seen.insert(alt)
        {
            return Ok(Call::No(Why::Unreadable));
        }
        let gt = r.gt().unwrap_or(b".");
        if gt_parts(gt).any(|i| matches!(i, b"." | b"")) {
            return Ok(Call::No(Why::NoCallInGvcf));
        }
        let alleles = || gt_parts(gt).map(int);
        if alleles().any(|i| i != Some(0) && i != Some(alt_index)) {
            return Ok(Call::No(Why::Unreadable));
        }
        let has_alt = alleles().any(|i| i == Some(alt_index));
        if has_alt && (!matches!(r.filter, b"PASS" | b".") || r.sample_filtered()) {
            return Ok(Call::No(Why::Filtered));
        }
        if !has_alt && r.weak_reference() {
            return Ok(Call::No(Why::WeakReference));
        }
        let n = gt_parts(gt).count();
        if n > out.len() {
            return Ok(bases(out, n));
        }
        if ploidy != 0 && ploidy != n {
            return Ok(Call::No(Why::Unreadable));
        }
        ploidy = n;
        // Read the phase from the GT as written: `gt` has lost a leading
        // first-allele indicator (`|1/0`), which still phases the call.
        let phase_set = r
            .format(b"GT")
            .is_some_and(|raw| raw.contains(&b'|'))
            .then(|| r.phase_set());
        for (copy, allele) in alleles().enumerate() {
            if allele != Some(alt_index) {
                continue;
            }
            if n_alt == ploidy {
                return Ok(Call::No(Why::Unreadable));
            }
            // At most two ALT copies can be emitted, so a single previous
            // phase set per slot suffices. An unknown PS cannot establish
            // that two overlapping copies are in distinct sets.
            if let Some(set) = phase_set
                && let Some(previous) = phased_alt[copy].replace(set)
                && (previous == set || previous == PhaseSet::Unknown || set == PhaseSet::Unknown)
            {
                return Ok(Call::No(Why::Unreadable));
            }
            out[n_alt] = alt;
            n_alt += 1;
        }
    }
    Ok(bases(out, ploidy))
}

/// The call of `n` alleles whose first two bases are `b`.
fn bases(b: [u8; 2], n: usize) -> Call {
    match n {
        1 => Call::Bases { n: 1, b: [b[0], 0] },
        2 => Call::Bases { n: 2, b },
        _ => Call::Many(u8::try_from(n).unwrap_or(u8::MAX)),
    }
}

/// The walk over one contig's sites.
#[derive(Default)]
struct Walk {
    /// Indices into the table's sites, sorted by GRCh38 position.
    sites: Vec<u32>,
    /// The next site to resolve.
    i: usize,
    /// The lines of the records that start at the last position seen.
    pending: Vec<u8>,
    ends: Vec<usize>,
    /// (first, last) base inside a non-reference longer allele.
    spans: Vec<(i64, i64)>,
    /// The length of `spans` at which the spans behind the walk are dropped.
    prune_at: usize,
    /// The pending records [`Walk::resolve`] parsed.
    recs: Vec<Pending>,
    /// The column of the sample read.
    col: usize,
    /// A usable declaration for this contig in the gVCF header.
    grch38_length: bool,
}

/// What [`Walk::resolve`] keeps of a pending record: where it starts and
/// ends, whether it is a reference block, and its line in `pending`.
struct Pending {
    pos: i64,
    end: i64,
    block: bool,
    line: (usize, usize),
}

impl Walk {
    fn push_pending(&mut self, line: &[u8]) {
        self.pending.extend_from_slice(line);
        self.ends.push(self.pending.len());
    }

    fn clear_pending(&mut self) {
        self.pending.clear();
        self.ends.clear();
    }

    /// `resolve(upto)`: gives each site before `upto` (None: every one) its
    /// call from the pending records. It runs once per site, so it keeps
    /// what it needs of each record in [`Walk::recs`] and allocates nothing.
    fn resolve(
        &mut self,
        upto: Option<i64>,
        sites: &mut [Site],
        tally: &mut Tally,
    ) -> Result<(), String> {
        self.recs.clear();
        let mut from = 0;
        for &end in &self.ends {
            if let Some(r) = parse_record(&self.pending[from..end], self.col)? {
                self.recs.push(Pending {
                    pos: r.pos,
                    end: r.end,
                    block: r.is_block(),
                    line: (from, end),
                });
            }
            from = end;
        }
        let start = self.recs.first().map(|r| r.pos);
        while self.i < self.sites.len() {
            let s = &mut sites[self.sites[self.i] as usize];
            let p = i64::from(s.pos38);
            if upto.is_some_and(|u| p >= u) {
                break;
            }
            self.i += 1;
            self.spans.retain(|sp| sp.1 >= p);
            if self.spans.iter().any(|&(a, b)| a <= p && p <= b) {
                s.call = Call::No(Why::InsideDeletion);
                continue;
            }
            let mut hit = self
                .recs
                .iter()
                .filter(|r| start.is_some_and(|st| st <= p) && p <= r.end);
            let Some(first) = hit.clone().next() else {
                s.call = Call::No(Why::NoRecord);
                continue;
            };
            // At the record's start a variant wins over a block; past it, a block.
            let at_start = Some(p) == start;
            let r = hit.find(|r| r.block != at_start).unwrap_or(first);
            let parse = |r: &Pending| {
                let (a, b) = r.line;
                parse_record(&self.pending[a..b], self.col)
                    .map(|rec| rec.expect("parsed once already"))
            };
            if at_start && !r.block && hit.clone().any(|r| !r.block) {
                let rows = std::iter::once(r).chain(hit.filter(|r| !r.block));
                s.call = call_from_split_records(rows.map(parse), s.ref38, tally)?;
            } else {
                s.call = call_from_record(&parse(r)?, p, s.ref38, tally)?;
            }
            if matches!(s.call, Call::Bases { .. } | Call::Many(_)) && (r.block || r.pos != p) {
                if r.pos != p && !self.grch38_length {
                    return Err(format!(
                        "{} has no GRCh38 contig length in the gVCF header; cannot project reference blocks. Nothing was written.",
                        gvcf_contig(s.chrom)
                    ));
                }
                s.from_block = true;
            }
        }
        Ok(())
    }
}

/// The contig of a gVCF line as the site lists are keyed.
fn contig_chrom(contig: &[u8]) -> Option<u8> {
    let c = contig.strip_prefix(b"chr")?;
    if c == b"M" {
        return Some(MT);
    }
    if c == b"MT" {
        return None;
    }
    chrom_index(std::str::from_utf8(c).ok()?)
}

/// Validate a declared primary-contig length before any calls are used.
fn validate_contig_length(header: &[u8]) -> Result<Option<u8>, String> {
    let Some(fields) = header
        .strip_prefix(b"##contig=<")
        .and_then(|fields| fields.strip_suffix(b">"))
    else {
        return Ok(None);
    };
    let attrs = || fields.split(|&b| b == b',');
    let Some(chrom) = attrs().find_map(|f| f.strip_prefix(b"ID=").and_then(contig_chrom)) else {
        return Ok(None);
    };
    let Some(length) = attrs().find_map(|f| f.strip_prefix(b"length=")) else {
        return Ok(None);
    };
    let expected = GRCH38_LENGTHS[usize::from(chrom)];
    if int(length) != Some(expected) {
        return Err(format!(
            "{} has length {}, expected {expected} for GRCh38. Nothing was written.",
            gvcf_contig(chrom),
            String::from_utf8_lossy(length)
        ));
    }
    Ok(Some(chrom))
}

/// Walks the gVCF once and gives each site its call.
///
/// A site's call comes from the records that start last at or before it: a
/// record starting at the site (a variant before a block), else a reference
/// block that covers it. A site inside the span of a variant whose genotype
/// carries a longer allele (a deletion, an MNV) or a symbolic allele up to
/// its INFO/END (a `<DEL>`) is `--` whatever blocks cover it: DeepVariant starts its next block one base after the variant,
/// inside the deleted bases. Only lines near a site are parsed. The
/// genotype is read from the sample column [`sample_column`] picks.
fn genotype_all(
    gvcf: &str,
    input: &mut dyn BufRead,
    sample: &str,
    table: &mut Table,
    tally: &mut Tally,
) -> Result<(), Fail> {
    let mut col: Option<usize> = None;
    let mut by_chrom: Vec<Vec<u32>> = vec![Vec::new(); CHROMS.len()];
    for (k, s) in (0u32..).zip(&table.sites) {
        by_chrom[usize::from(s.chrom)].push(k);
    }
    for l in &mut by_chrom {
        l.sort_by_key(|&k| table.sites[k as usize].pos38);
    }
    let sites = &mut table.sites;
    let bad = |e: String| Fail::data(format!("{gvcf}: {e}"));
    let mut done: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut cur: Option<Vec<u8>> = None;
    let mut chrom: Option<u8> = None;
    let mut w = Walk::default();
    let mut last_pos: i64 = 0;
    let mut grch38_lengths = [false; CHROMS.len()];
    let mut line = Vec::with_capacity(1 << 12);
    let mut lineno = 0u64;
    loop {
        line.clear();
        if input
            .read_until(b'\n', &mut line)
            .map_err(|e| Fail::io(gvcf, &e))?
            == 0
        {
            break;
        }
        lineno += 1;
        // Python's universal newlines: \r\n reads as \n.
        if line.ends_with(b"\r\n") {
            line.truncate(line.len() - 2);
        } else if line.ends_with(b"\n") {
            line.pop();
        }
        if line.first() == Some(&b'#') {
            if line.starts_with(b"#CHROM\t") {
                col = Some(sample_column(gvcf, &line, sample)?);
            } else if let Some(c) = validate_contig_length(&line).map_err(bad)? {
                grch38_lengths[usize::from(c)] = true;
            }
            continue;
        }
        let l = line.as_slice();
        let col = match col {
            Some(c) => c,
            None => {
                // No #CHROM line: one sample column is read, two cannot be
                // told apart, so every record is checked until one is seen.
                if l.iter().filter(|&&c| c == b'\t').count() > FIRST_SAMPLE {
                    return Err(Fail::data(format!(
                        "{gvcf} line {lineno}: more than one sample column and no #CHROM header line to name them"
                    )));
                }
                FIRST_SAMPLE
            }
        };
        // Python indexed the line with its "\n"; t1 and t2 never reach it.
        let t1 = find(l, b'\t', 0);
        let t2 = find(l, b'\t', t1 + 1);
        let full = l.len() as isize + 1;
        let contig = slice(l, 0, if t1 < 0 { full - 1 } else { t1 });
        let pos_text = slice(l, t1 + 1, if t2 < 0 { full - 1 } else { t2 });
        let pos = int(pos_text)
            .ok_or_else(|| Fail::data(format!("{gvcf} line {lineno}: not a gVCF record")))?;
        if cur.as_deref() != Some(contig) {
            if let Some(old) = cur.take() {
                if let Some(c) = chrom {
                    w.resolve(None, sites, tally).map_err(bad)?;
                    by_chrom[usize::from(c)] = std::mem::take(&mut w.sites);
                }
                done.insert(old);
            }
            if done.contains(contig) {
                return Err(Fail::data(format!(
                    "{gvcf} is not sorted: {} appears twice",
                    String::from_utf8_lossy(contig)
                )));
            }
            cur = Some(contig.to_vec());
            chrom = contig_chrom(contig);
            w = Walk {
                sites: chrom
                    .map(|c| std::mem::take(&mut by_chrom[usize::from(c)]))
                    .unwrap_or_default(),
                col,
                grch38_length: chrom.is_some_and(|c| grch38_lengths[usize::from(c)]),
                ..Walk::default()
            };
            last_pos = 0;
        }
        if w.i >= w.sites.len() {
            continue;
        }
        if pos < last_pos {
            return Err(Fail::data(format!(
                "{gvcf} is not sorted: {}:{pos} after {last_pos}",
                String::from_utf8_lossy(contig)
            )));
        }
        if pos != last_pos {
            // Records start in order, so a site before this one gets its
            // call from the pending records; only then are they parsed.
            if i64::from(sites[w.sites[w.i] as usize].pos38) < pos {
                w.resolve(Some(pos), sites, tally).map_err(bad)?;
            }
            w.clear_pending();
            last_pos = pos;
        }
        w.push_pending(l);
        let t3 = find(l, b'\t', t2 + 1);
        let t4 = find(l, b'\t', t3 + 1);
        // A REF longer than one base, or a symbolic ALT such as <DEL>: its
        // REF is one padding base and INFO/END gives the span it covers.
        let t5 = find(l, b'\t', t4 + 1);
        let alt = if t4 < 0 {
            &[][..]
        } else {
            slice(l, t4 + 1, if t5 < 0 { full - 1 } else { t5 })
        };
        let longer_ref = t4 - t3 > 2;
        if longer_ref || has_symbolic_allele(alt) {
            let r = parse_record(l, col).map_err(bad)?;
            // A longer REF masks for any non-reference GT, as before; a
            // one-base REF only for a passing call of its symbolic ALT.
            if let Some(r) = r
                && !r.is_block()
                && if longer_ref {
                    nonref_gt(&r)
                } else {
                    calls_symbolic_allele(&r)
                }
            {
                // Every site left starts at or after `pos`, so a span that
                // ends before it covers none: drop those now and then, or a
                // chromosome with few sites keeps every deletion it holds.
                if w.spans.len() >= w.prune_at {
                    w.spans.retain(|sp| sp.1 >= pos);
                    w.prune_at = (2 * w.spans.len()).max(1024);
                }
                w.spans.push((pos + 1, r.end));
            }
        }
    }
    if cur.is_some() {
        w.resolve(None, sites, tally).map_err(bad)?;
    }
    for s in sites.iter_mut() {
        if s.call == Call::Unset {
            s.call = Call::No(Why::NoRecord);
        }
    }
    Ok(())
}

/// The column of the sample to read, from the `#CHROM` line: the one
/// sample column whatever its name, else the column named `sample`. A gVCF
/// of several samples none of which is `sample` is refused: reading its
/// first column would write another person's genotypes under this name.
fn sample_column(gvcf: &str, header: &[u8], sample: &str) -> Result<usize, Fail> {
    let names: Vec<&[u8]> = header.split(|&c| c == b'\t').skip(FIRST_SAMPLE).collect();
    if names.len() <= 1 {
        return Ok(FIRST_SAMPLE);
    }
    let hits: Vec<usize> = names
        .iter()
        .enumerate()
        .filter(|(_, n)| **n == sample.as_bytes())
        .map(|(k, _)| k)
        .collect();
    match hits[..] {
        [k] => Ok(FIRST_SAMPLE + k),
        _ => {
            let list = names
                .iter()
                .map(|n| String::from_utf8_lossy(n))
                .collect::<Vec<_>>()
                .join(", ");
            let why = if hits.is_empty() {
                "none of them"
            } else {
                "more than one of them"
            };
            Err(Fail::data(format!(
                "{gvcf} holds {} samples ({list}) and {why} is named {}: \
                 give --sample the column to export, or a gVCF of one sample",
                names.len(),
                py_repr(sample)
            )))
        }
    }
}

fn complement(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(b'T'),
        b'C' => Some(b'G'),
        b'G' => Some(b'C'),
        b'T' => Some(b'A'),
        _ => None,
    }
}

/// The `--sex male` warning after the count of heterozygous non-PAR chrX
/// calls made `--`. The CLI refuses a literal `empty`, so it names the ways
/// to export again without a sex. Those are exporter-only: the Nextflow
/// samplesheet sex belongs to the whole run (it refuses a blank sex on rows
/// it calls, and on imported calls a blank sex changes other steps too), so
/// the warning does not offer it.
const X_HET_WARNING: &str = "heterozygous non-PAR X calls dropped for --sex male; \
     for a known sex-chromosome aneuploidy (for example 47,XXY) rerun without a sex \
     to keep the gVCF ploidy: step 40 without its sex argument, or og consumer export \
     --sex '' on the same gVCF (after a Nextflow run, <outdir>/<sample>/vcf/<sample>.g.vcf.gz \
     or the gVCF the samplesheet gave); a blank samplesheet sex is not such a rerun, \
     because the whole Nextflow run uses that sex";

/// `finalise`: the ploidy rules of the chip files and the GRCh37 strand;
/// each call becomes the letters written, sorted. Returns how many
/// heterozygous chrX calls outside the PAR the `male` rule made `--`: two
/// different X alleles mean two X copies (for example 47,XXY), which the
/// declared sex cannot rule out.
fn finalise(table: &mut Table, sex: &str, par: &Par) -> Result<u64, Fail> {
    let mut x_het_dropped = 0;
    for k in 0..table.sites.len() {
        let s = table.sites[k];
        let mut call = s.call;
        if matches!(call, Call::Bases { .. } | Call::Many(_)) && s.chrom == Y && sex == "female" {
            call = Call::No(Why::ChrYFemale);
        }
        if let Call::Many(n) = call {
            let mut id = String::new();
            table.rsid(s.rsid, &mut id);
            return Err(Fail::data(format!(
                "{id} at {}:{}: a genotype of {n} alleles; a chip file holds one or two",
                gvcf_contig(s.chrom),
                s.pos38
            )));
        }
        if let Call::Bases { n, b } = call {
            let par_site =
                (s.chrom == X || s.chrom == Y) && in_par(par, &gvcf_contig(s.chrom), s.pos38);
            let haploid =
                s.chrom == MT || (sex == "male" && (s.chrom == X || s.chrom == Y) && !par_site);
            let (mut n, mut b) = (n, b);
            if haploid && n == 2 {
                if b[0] == b[1] {
                    n = 1;
                } else {
                    call = Call::No(Why::HaploidHet);
                    if s.chrom == X {
                        x_het_dropped += 1;
                    }
                }
            }
            // A one-value GT holds one allele. On an autosome, in the PAR
            // (two copies for either sex, with or without a given sex), or on
            // chrX or chrY where the given sex makes the site two-copy,
            // writing it would claim a second copy (the AncestryDNA layout
            // repeats the letter), so it is '--'. Without a sex, chrX and chrY
            // outside the PAR keep the ploidy of the call.
            let two_copy =
                s.chrom < X || par_site || (!sex.is_empty() && !haploid && s.chrom != MT);
            if two_copy && n == 1 {
                call = Call::No(Why::OneAllele);
            }
            if !matches!(call, Call::No(_)) {
                if s.minus {
                    for x in &mut b[..usize::from(n)] {
                        *x = complement(*x).ok_or_else(|| {
                            Fail::data(format!(
                                "the site table's GRCh38 base {} has no complement",
                                py_repr(&char::from(*x).to_string())
                            ))
                        })?;
                    }
                }
                if n == 2 && b[1] < b[0] {
                    b.swap(0, 1);
                }
                call = Call::Bases { n, b };
            }
        }
        table.sites[k].call = call;
    }
    Ok(x_het_dropped)
}

/// The letters of a final call, or None for `--`.
fn letters(c: Call) -> Option<([u8; 2], usize)> {
    match c {
        Call::Bases { n, b } => Some((b, usize::from(n))),
        _ => None,
    }
}

/// The AncestryDNA code of a site: 25 for X inside a GRCh37 PAR.
fn ancestry_code(s: &Site) -> u8 {
    if s.chrom == X && PAR37.iter().any(|&(a, b)| a <= s.pos37 && s.pos37 <= b) {
        return 25;
    }
    match s.chrom {
        X => 23,
        Y => 24,
        MT => 26,
        c => c + 1,
    }
}

/// The header lines of `layout`, each with its newline.
fn header(t: &Table, today: &str, layout: Layout) -> Vec<String> {
    let template = t.meta("template_sites").unwrap_or("?");
    let n = t.sites.len();
    match layout {
        Layout::TwentyThree => vec![
            "# This data file was generated by OwnGenome (step 40) in the layout of a 23andMe raw data file.\n".to_owned(),
            "# It was not made by 23andMe: the genotypes come from whole-genome sequencing calls, not from a chip.\n".to_owned(),
            format!("# Written {today}. Sites: the 23andMe v5 chip list, {n} of {template} sites.\n"),
            "# We are using reference human assembly build 37 (also known as GRCh37); genotypes are on its + strand.\n".to_owned(),
            "# A genotype of -- means no genotype is given for that site: no data, a weak or filtered call, conflicting calls, or a call the file cannot hold (two alleles on a one-copy site: chrM, or a male's chrX or chrY outside the pseudoautosomal regions; a chrY site of a female; a site inside a deletion; a reference base that differs from the site list). OwnGenome's consumer_export.tsv counts each reason.\n".to_owned(),
            format!("# More: {DOC_URL}\n"),
            "#\n".to_owned(),
            format!("{}\n", check::HEADER_23ANDME),
        ],
        Layout::Ancestry => vec![
            format!("{}\n", check::ANCESTRY_FIRST),
            "#This file was generated by OwnGenome (step 40) in the layout of an AncestryDNA raw data file.\n".to_owned(),
            "#It was not made by AncestryDNA: the genotypes come from whole-genome sequencing calls, not from a chip,\n".to_owned(),
            format!("#at the sites of the 23andMe v5 chip list ({n} of {template} sites). Written {today}.\n"),
            "#Positions are on human assembly build 37 (GRCh37), alleles on its + strand.\n".to_owned(),
            "#0 0 means no genotype is given for that site: no data, a weak or filtered call, conflicting calls, or a call the file cannot hold (two alleles on a one-copy site: chrM, or a male's chrX or chrY outside the pseudoautosomal regions; a chrY site of a female; a site inside a deletion; a reference base that differs from the site list). OwnGenome's consumer_export.tsv counts each reason.\n".to_owned(),
            "#Chromosome codes: 1-22, 23 = X, 24 = Y, 25 = X pseudoautosomal, 26 = MT.\n".to_owned(),
            format!("#More: {DOC_URL}\n"),
            format!("{}\n", check::HEADER_ANCESTRY),
        ],
    }
}

/// The text of `layout`, handed to `out` one line at a time, so it is never
/// held whole: the header, then one row per site, sorted by chromosome (the
/// AncestryDNA code), GRCh37 position and rsID.
fn render(
    t: &Table,
    today: &str,
    layout: Layout,
    out: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
) -> std::io::Result<()> {
    for l in header(t, today, layout) {
        out(l.as_bytes())?;
    }
    let code = |s: &Site| match layout {
        Layout::TwentyThree => s.chrom,
        Layout::Ancestry => ancestry_code(s),
    };
    let mut order: Vec<u32> =
        (0..u32::try_from(t.sites.len()).expect("fewer than 2^32 sites")).collect();
    order.sort_by(|&a, &b| {
        let (x, y) = (&t.sites[a as usize], &t.sites[b as usize]);
        (code(x), x.pos37)
            .cmp(&(code(y), y.pos37))
            .then_with(|| t.rsid_cmp(x.rsid, y.rsid))
    });
    let (mut id, mut line) = (String::new(), String::with_capacity(64));
    for k in order {
        let s = &t.sites[k as usize];
        t.rsid(s.rsid, &mut id);
        line.clear();
        let call = letters(s.call);
        match layout {
            Layout::TwentyThree => {
                let _ = write!(
                    line,
                    "{id}\t{}\t{}\t",
                    CHROMS[usize::from(s.chrom)],
                    s.pos37
                );
                match call {
                    Some((b, n)) => b[..n].iter().for_each(|&c| line.push(char::from(c))),
                    None => line.push_str("--"),
                }
                line.push('\n');
            }
            Layout::Ancestry => {
                let (a, b) = match call {
                    Some((b, n)) => (char::from(b[0]), char::from(b[n - 1])),
                    None => ('0', '0'),
                };
                let _ = writeln!(line, "{id}\t{}\t{}\t{a}\t{b}", code(s), s.pos37);
            }
        }
        out(line.as_bytes())?;
    }
    Ok(())
}

/// The date the header carries and the zip members are stamped with.
pub fn date_of(flag: Option<&str>, epoch: Option<&str>, now: u64) -> Result<DosDate, String> {
    if let Some(d) = flag {
        return DosDate::parse(d).ok_or_else(|| {
            format!(
                "argument --date: {} is not a date from 1980-01-01 to 2107-12-31 (YYYY-MM-DD)",
                py_repr(d)
            )
        });
    }
    let secs = match epoch {
        Some(e) => e.trim().parse::<u64>().map_err(|_| {
            format!(
                "SOURCE_DATE_EPOCH={} is not a number of seconds",
                py_repr(e)
            )
        })?,
        None => now,
    };
    DosDate::from_unix_days(secs / 86_400)
        .ok_or_else(|| "the date is outside 1980-01-01 to 2107-12-31".to_owned())
}

/// The options of `export`.
pub struct ExportArgs<'a> {
    pub gvcf: &'a str,
    pub sites: &'a str,
    pub sample: &'a str,
    pub sex: &'a str,
    pub par: Option<&'a str>,
    pub out_dir: &'a str,
    pub date: DosDate,
}

/// Runs the export; the stdout summary on success.
pub fn export(a: &ExportArgs, workers: NonZero<usize>) -> Result<String, Fail> {
    let mut table = read_table(a.sites)?;
    let par = read_par(a.par)?;
    let mut tally = Tally::default();
    let mut input = og_io::bgzf::open(a.gvcf, workers).map_err(|e| Fail::io(a.gvcf, &e))?;
    genotype_all(a.gvcf, &mut input, a.sample, &mut table, &mut tally)?;
    drop(input);
    let x_het_dropped = finalise(&mut table, a.sex, &par)?;
    let (checked, bad) = (tally.reference_checked, tally.reference_mismatch);
    if bad > 10.max(checked / 100) {
        return Err(Fail::data(format!(
            "{bad} of {checked} gVCF records at a site have another reference base than the site table: \
             the gVCF is not on GRCh38, or the site table is wrong. Nothing was written."
        )));
    }
    std::fs::create_dir_all(a.out_dir).map_err(|e| Fail::io(a.out_dir, &e))?;
    let today = a.date.to_string();
    let base = path_join(a.out_dir, a.sample);
    let (t23, tanc) = (
        format!("{base}_23andme_v5.txt"),
        format!("{base}_ancestrydna_layout.txt"),
    );
    // One layout at a time: each line is read by the strict reader and
    // deflated as it is made, so only the compressed bytes are held.
    let layouts = [
        (&t23, Layout::TwentyThree, format!("{base}_23andme_v5.zip")),
        (
            &tanc,
            Layout::Ancestry,
            format!("{base}_ancestrydna_layout.zip"),
        ),
    ];
    let mut problems = Vec::new();
    // Each zip goes to its temporary file as soon as it is made, so one
    // compressed text is held at a time; both are renamed into place only
    // when both texts passed.
    let mut zips = Vec::new();
    for (txt, layout, zpath) in &layouts {
        let mut reader = check::Checker::new(txt, *layout, table.sites.len());
        let mut member = zip::Member::default();
        render(&table, &today, *layout, &mut |l| {
            reader.line(l);
            member.write(l)
        })
        .map_err(|e| Fail::io(zpath, &e))?;
        problems.extend(reader.finish());
        if problems.is_empty() {
            let mut f = AtomicFile::create(zpath).map_err(|e| Fail::io(zpath, &e))?;
            member
                .finish(&mut f, basename(txt), a.date)
                .map_err(|e| Fail::io(zpath, &e))?;
            zips.push((zpath, f));
        }
    }
    if !problems.is_empty() {
        for (txt, layout, _) in &layouts {
            let write = || -> std::io::Result<()> {
                let mut f = std::io::BufWriter::new(std::fs::File::create(txt)?);
                render(&table, &today, *layout, &mut |l| f.write_all(l))?;
                f.flush()
            };
            write().map_err(|e| Fail::io(txt, &e))?;
        }
        for p in problems.iter().take(20) {
            eprintln!("  {p}");
        }
        return Err(Fail::data(format!(
            "the written files fail the strict reader ({} problems); they are left unzipped in {}",
            problems.len(),
            a.out_dir
        )));
    }
    for (zpath, f) in zips {
        f.commit().map_err(|e| Fail::io(zpath, &e))?;
    }
    // The `.txt` files a failed run left behind fail the strict reader:
    // gone once the zips are good, so no one uploads one of them.
    for txt in [&t23, &tanc] {
        match std::fs::remove_file(txt) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => return Err(Fail::io(txt, &e)),
            _ => {}
        }
    }

    let called = table
        .sites
        .iter()
        .filter(|s| matches!(s.call, Call::Bases { .. }))
        .count();
    // Counted after finalise: a call the sex or ploidy rules turned into a
    // no-call is in neither source, so the two add up to `called`.
    let from_blocks = table
        .sites
        .iter()
        .filter(|s| s.from_block && matches!(s.call, Call::Bases { .. }))
        .count();
    let from_variants = called - from_blocks;
    let n = table.sites.len();
    let mut reasons: Vec<(String, u64)> = Vec::new();
    for s in &table.sites {
        if let Call::No(why) = s.call {
            let key = format!("no_call: {why}");
            match reasons.iter_mut().find(|(k, _)| *k == key) {
                Some(r) => r.1 += 1,
                None => reasons.push((key, 1)),
            }
        }
    }
    reasons.sort();
    let stem = basename(&base);
    let mut tsv = String::from("key\tvalue\n");
    let rows: [(&str, String); 12] = [
        ("sites", n.to_string()),
        ("called", called.to_string()),
        ("no_call", (n - called).to_string()),
        ("from_reference_blocks", from_blocks.to_string()),
        ("from_variant_records", from_variants.to_string()),
        ("reference_checked", checked.to_string()),
        ("reference_mismatch", bad.to_string()),
        (
            "template_sites",
            table.meta("template_sites").unwrap_or(".").to_owned(),
        ),
        (
            "table_dropped",
            table.meta("dropped").unwrap_or(".").to_owned(),
        ),
        (
            "sex",
            if a.sex.is_empty() { "not given" } else { a.sex }.to_owned(),
        ),
        ("file_23andme", format!("{stem}_23andme_v5.zip")),
        ("file_ancestrydna", format!("{stem}_ancestrydna_layout.zip")),
    ];
    for (k, v) in &rows {
        tsv.push_str(&format!("{k}\t{v}\n"));
    }
    for (k, v) in &reasons {
        tsv.push_str(&format!("{k}\t{v}\n"));
    }
    if x_het_dropped > 0 {
        tsv.push_str(&format!("male_chrx_het_dropped\t{x_het_dropped}\n"));
    }
    let summary = format!("{base}_consumer_export.tsv");
    let mut f = AtomicFile::create(&summary).map_err(|e| Fail::io(&summary, &e))?;
    f.write_all(tsv.as_bytes())
        .and_then(|()| f.commit())
        .map_err(|e| Fail::io(&summary, &e))?;
    if x_het_dropped > 0 {
        eprintln!("WARNING: {x_het_dropped} {X_HET_WARNING}");
    }

    let pct = 100.0 * called as f64 / n as f64;
    let mut out = format!(
        "Sites: {n} (of {} on the chip list; {} dropped when the table was built)\n",
        table.meta("template_sites").unwrap_or("?"),
        table.meta("dropped").unwrap_or("?")
    );
    out.push_str(&format!(
        "Called: {called} ({}%), {} of them from reference blocks; no-call (--): {}\n",
        pycompat::fmt::fixed(pct, 1),
        from_blocks,
        n - called
    ));
    for (k, v) in &reasons {
        out.push_str(&format!("  {}: {v}\n", &k["no_call: ".len()..]));
    }
    out.push_str(&format!(
        "Reference bases checked at {checked} variant records, {bad} differ from the table\n"
    ));
    Ok(out)
}

/// `og consumer export ...`.
pub fn cli(args: &[String]) -> Result<u8, Usage> {
    let p = Args::parse(
        args,
        &["gvcf", "sites", "sample", "sex", "par", "out-dir", "date"],
    )?;
    if let Some(extra) = p.positional.first() {
        return Err(Usage(format!("unrecognized arguments: {extra}")));
    }
    let sex = p.get("sex").unwrap_or("");
    if !matches!(sex, "" | "male" | "female") {
        return Err(Usage(format!(
            "argument --sex: invalid choice: {} (choose from 'male', 'female', '')",
            py_repr(sex)
        )));
    }
    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let epoch = std::env::var("SOURCE_DATE_EPOCH").ok();
    let date = date_of(p.get("date"), epoch.as_deref(), now)?;
    let a = ExportArgs {
        gvcf: p.need("gvcf")?,
        sites: p.need("sites")?,
        sample: p.need("sample")?,
        sex,
        par: p.get("par"),
        out_dir: p.need("out-dir")?,
        date,
    };
    let workers = og_io::bgzf::workers().min(NonZero::new(4).expect("4 > 0"));
    Ok(match export(&a, workers) {
        Ok(summary) => {
            print!("{summary}");
            0
        }
        Err(f) => report(&f),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    /// tests/parity/inputs/consumer: the cases of the old unit test.
    fn input(name: &str) -> String {
        let p: PathBuf = [
            env!("CARGO_MANIFEST_DIR"),
            "../../../tests/parity/inputs/consumer",
            name,
        ]
        .iter()
        .collect();
        p.to_string_lossy().into_owned()
    }

    /// Runs the export into a fresh directory; the 23andMe calls keyed by
    /// rsID, and the summary table.
    fn run(gvcf: &str, sites: &str, sex: &str) -> Result<(Vec<(String, String)>, String), Fail> {
        let out = std::env::temp_dir().join(format!(
            "og-consumer-test-{}-{gvcf}-{sites}-{sex}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&out);
        let out_dir = out.to_string_lossy().into_owned();
        let a = ExportArgs {
            gvcf: &input(gvcf),
            sites: &input(sites),
            sample: "S",
            sex,
            par: Some(&input("par_grch38.bed")),
            out_dir: &out_dir,
            date: DosDate::parse("2026-01-02").expect("a date"),
        };
        let res = export(&a, NonZero::new(2).expect("2 > 0"));
        let read = || {
            let z = std::fs::read(out.join("S_23andme_v5.zip")).expect("the zip");
            let members = zip::read_all(&z).expect("a zip");
            let text = String::from_utf8(members[0].1.clone()).expect("ASCII");
            let calls = text
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| {
                    let c: Vec<&str> = l.split('\t').collect();
                    (c[0].to_owned(), c[3].to_owned())
                })
                .collect();
            let tsv = std::fs::read_to_string(out.join("S_consumer_export.tsv")).expect("tsv");
            (calls, tsv)
        };
        let got = res.map(|_| read());
        let _ = std::fs::remove_dir_all(&out);
        got
    }

    fn call<'a>(calls: &'a [(String, String)], id: &str) -> &'a str {
        &calls.iter().find(|(r, _)| r == id).expect("the site").1
    }

    #[test]
    fn every_site_has_the_genotype_the_gvcf_holds() {
        // (site number, genotype) of a male: a block is reference, a het and
        // a hom-alt call keep their bases, a filtered call, a no-call block,
        // a gap, a site inside a called deletion (also under the block that
        // starts inside it) and a contig the gVCF lacks are '--'; a block
        // over a reference-called deletion is reference; a variant wins
        // over a block at its position; strand '-' is complemented; chrX
        // outside the PAR gets one letter ('--' when het), inside two;
        // chrY and chrM one.
        let want = [
            (101, "AA"),
            (102, "CT"),
            (103, "AA"),
            (104, "--"),
            (105, "--"),
            (106, "--"),
            (107, "--"),
            (108, "AA"),
            (109, "CG"),
            (110, "--"),
            (111, "CC"),
            (201, "AG"),
            (202, "T"),
            (203, "--"),
            (204, "G"),
            (301, "C"),
            (401, "A"),
            (402, "--"),
        ];
        let (calls, tsv) = run("unit.g.vcf.gz", "unit-sites.tsv.gz", "male").expect("export");
        for (n, g) in want {
            assert_eq!(call(&calls, &format!("rs{n}")), g, "rs{n}");
        }
        for row in [
            "sites\t18",
            "called\t11",
            "no_call\t7",
            "no_call: filtered call\t1",
            "no_call: no gVCF record\t2",
            "no_call: no-call in the gVCF\t1",
            "no_call: inside a deletion or a longer allele\t1",
            "reference_mismatch\t0",
            // rs203, a chrX het outside the PAR, is '--' for a male: the
            // summary counts it, since two X alleles can mean two X copies
            // (47,XXY). A female keeps it and gets no such row.
            "male_chrx_het_dropped\t1",
        ] {
            assert!(tsv.lines().any(|l| l == row), "{row} in {tsv}");
        }
        let (female, ftsv) = run("unit.g.vcf.gz", "unit-sites.tsv.gz", "female").expect("export");
        assert!(!ftsv.contains("male_chrx_het_dropped"), "{ftsv}");
        // Ids and genotypes apart, so no line pairs an rsID with letters.
        // rs204 sits in a one-copy reference block (GT 0) on chrX: one
        // allele where a female has two, so '--'.
        let ids = ["rs301", "rs202", "rs203", "rs204"];
        let want = ["--", "TT", "CT", "--"];
        for (id, g) in ids.iter().zip(want) {
            assert_eq!(call(&female, id), g, "female {id}");
        }
        let (holed, _) = run("hole.g.vcf.gz", "unit-sites.tsv.gz", "male").expect("export");
        assert_eq!(call(&holed, "rs101"), "--");
        assert_eq!(
            holed
                .iter()
                .filter(|(id, g)| id != "rs101" && call(&calls, id) != g)
                .count(),
            0
        );
    }

    /// VCF 4.5 lets GT open with the first allele's phase indicator
    /// (`/0/1`, `|1|1`): it adds no allele, so the call is the same as
    /// without it. A doubled separator or a missing allele stays a no-call.
    #[test]
    fn a_leading_phase_indicator_in_gt_adds_no_allele() {
        let call = |gt: &str| {
            let line = format!("chr1\t100\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t{gt}:50");
            let r = parse_record(line.as_bytes(), 9)
                .expect("a record")
                .expect("eight columns");
            call_from_record(&r, 100, b'C', &mut Tally::default()).expect("a call")
        };
        for (prefixed, plain) in [
            ("/0/1", "0/1"),
            ("|0|1", "0|1"),
            ("|1|1", "1|1"),
            ("/0/0", "0/0"),
        ] {
            assert!(matches!(call(plain), Call::Bases { n: 2, .. }), "{plain}");
            assert_eq!(call(prefixed), call(plain), "{prefixed}");
        }
        for gt in ["//0/1", "0/.", "/./1", "/", "."] {
            assert_eq!(call(gt), Call::No(Why::NoCallInGvcf), "{gt}");
        }
    }

    /// `--` (23andMe) and `0 0` (AncestryDNA) are written for a weak or
    /// filtered call, for conflicting calls and for a call the file cannot
    /// hold (a male's heterozygous chrX call outside the PAR) too, not only
    /// where the gVCF
    /// holds nothing, and the header of each file says so.
    #[test]
    fn the_header_says_what_a_missing_genotype_covers() {
        let out = std::env::temp_dir().join(format!("og-consumer-header-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let out_dir = out.to_string_lossy().into_owned();
        let a = ExportArgs {
            gvcf: &input("unit.g.vcf.gz"),
            sites: &input("unit-sites.tsv.gz"),
            sample: "S",
            sex: "male",
            par: Some(&input("par_grch38.bed")),
            out_dir: &out_dir,
            date: DosDate::parse("2026-01-02").expect("a date"),
        };
        export(&a, NonZero::new(2).expect("2 > 0")).expect("export");
        // A filtered call and a male's heterozygous chrX call are written
        // as missing, with their reasons in the summary table.
        let tsv = std::fs::read_to_string(out.join("S_consumer_export.tsv")).expect("tsv");
        for row in [
            "no_call: filtered call\t1",
            "no_call: two alleles on a haploid site (chrM heteroplasmy, or male chrX/chrY)\t2",
        ] {
            assert!(tsv.lines().any(|l| l == row), "{row} in {tsv}");
        }
        for (zip_name, missing) in [
            ("S_23andme_v5.zip", "# A genotype of -- means"),
            ("S_ancestrydna_layout.zip", "#0 0 means"),
        ] {
            let z = std::fs::read(out.join(zip_name)).expect("the zip");
            let members = zip::read_all(&z).expect("a zip");
            let text = String::from_utf8(members[0].1.clone()).expect("ASCII");
            let line = text
                .lines()
                .find(|l| l.starts_with(missing))
                .unwrap_or_else(|| panic!("{zip_name}: no {missing:?} line in {text}"));
            for words in [
                "no genotype is given for that site",
                "no data, a weak or filtered call, conflicting calls",
                "two alleles on a one-copy site",
                "a chrY site of a female",
                "consumer_export.tsv counts each reason",
            ] {
                assert!(line.contains(words), "{zip_name}: {words:?} in {line}");
            }
            assert!(
                !line.contains("no confident genotype"),
                "{zip_name}: {line}"
            );
        }
        let _ = std::fs::remove_dir_all(&out);
    }

    #[test]
    fn the_sources_add_up_to_the_calls_written() {
        // A call the sex or ploidy rules turn into '--' (a female's chrY, a
        // male's haploid heterozygote) is counted in neither source. The
        // edge fixture has both; no other test writes its output folder.
        for sex in ["female", "male"] {
            let (gvcf, sites) = ("edge.g.vcf.gz", "edge-sites.tsv.gz");
            let (_, tsv) = run(gvcf, sites, sex).expect("export");
            let get = |k: &str| -> u64 {
                tsv.lines()
                    .find_map(|l| l.strip_prefix(&format!("{k}\t")))
                    .and_then(|v| v.parse().ok())
                    .unwrap_or_else(|| panic!("{k} in {tsv}"))
            };
            assert_eq!(
                get("from_reference_blocks") + get("from_variant_records"),
                get("called"),
                "{gvcf} {sex}: {tsv}"
            );
        }
    }

    #[test]
    fn a_table_off_by_one_or_an_unsorted_gvcf_stops_the_export() {
        let (_, tsv) = run("run.g.vcf.gz", "run-sites.tsv.gz", "").expect("export");
        assert!(tsv.lines().any(|l| l == "called\t50"), "{tsv}");
        let e = run("run.g.vcf.gz", "shifted-sites.tsv.gz", "").unwrap_err();
        assert!(
            e.code == 1 && e.msg.contains("another reference base than the site table"),
            "{e:?}"
        );
        let e = run("unsorted.g.vcf.gz", "unit-sites.tsv.gz", "").unwrap_err();
        assert!(e.code == 1 && e.msg.contains("is not sorted"), "{e:?}");
    }

    /// A one-value GT on an autosome (or on a female's chrX) is one allele,
    /// not a homozygote: both layouts write '--' and the summary counts it.
    /// A male's chrX outside the PAR keeps its one letter, and without a
    /// sex chrX keeps the ploidy of its call.
    #[test]
    fn one_allele_at_a_two_copy_site_is_a_no_call() {
        let dir = std::env::temp_dir().join(format!("og-consumer-one-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        let gvcf = dir.join("one.g.vcf");
        std::fs::write(
            &gvcf,
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr7,length=159345973>\n\
             ##contig=<ID=chrX,length=156040895>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr7\t100\t.\tA\tG,<*>\t30\tPASS\t.\tGT:GQ\t1:30\n\
             chr7\t200\t.\tC\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/1:30\n\
             chrX\t2000000\t.\tG\tA,<*>\t30\tPASS\t.\tGT:GQ\t1:30\n\
             chrX\t5000000\t.\tC\tT,<*>\t30\tPASS\t.\tGT:GQ\t1:30\n",
        )
        .expect("a gVCF");
        let sites = dir.join("one-sites.tsv");
        std::fs::write(
            &sites,
            "## table_format: 2\n## template_sites: 4\n## dropped: 0\n\
             #rsid\tchrom\tpos37\tref37\tpos38\tref38\tstrand\n\
             rs1\t7\t1100\tA\t100\tA\t+\n\
             rs2\t7\t1200\tC\t200\tC\t+\n\
             rs3\tX\t1900000\tG\t2000000\tG\t+\n\
             rs4\tX\t5100000\tC\t5000000\tC\t+\n",
        )
        .expect("a table");
        let par = input("par_grch38.bed");
        let (gvcf, sites) = (gvcf.to_string_lossy(), sites.to_string_lossy());
        // The 23andMe genotypes, the AncestryDNA allele pairs and the summary.
        let run = |sex: &str| {
            let out = dir.join(format!("out-{sex}"));
            let out_dir = out.to_string_lossy().into_owned();
            let a = ExportArgs {
                gvcf: &gvcf,
                sites: &sites,
                sample: "S",
                sex,
                par: Some(&par),
                out_dir: &out_dir,
                date: DosDate::parse("2026-01-02").expect("a date"),
            };
            export(&a, NonZero::new(2).expect("2 > 0")).expect("export");
            let rows = |zip_name: &str, keep: fn(&[&str]) -> String| -> Vec<String> {
                let z = std::fs::read(out.join(zip_name)).expect("the zip");
                let members = zip::read_all(&z).expect("a zip");
                let text = String::from_utf8(members[0].1.clone()).expect("ASCII");
                text.lines()
                    .filter(|l| !l.starts_with('#') && !l.starts_with("rsid"))
                    .map(|l| keep(&l.split('\t').collect::<Vec<_>>()))
                    .collect()
            };
            let t23 = rows("S_23andme_v5.zip", |c| c[3].to_owned());
            let anc = rows("S_ancestrydna_layout.zip", |c| format!("{}{}", c[3], c[4]));
            let tsv = std::fs::read_to_string(out.join("S_consumer_export.tsv")).expect("tsv");
            (t23, anc, tsv)
        };
        let reason = "no_call: one allele at a two-copy site";
        // rs3 is one allele in the chrX PAR: two copies for either sex, so
        // '--' with or without a sex, never a repeated homozygote. The
        // AncestryDNA layout files the PAR under its own code, after chrX.
        let (t23, anc, tsv) = run("male");
        assert_eq!(t23, ["--", "CT", "--", "T"], "male 23andMe");
        assert_eq!(anc, ["00", "CT", "TT", "00"], "male AncestryDNA");
        assert!(tsv.lines().any(|l| l == format!("{reason}\t2")), "{tsv}");
        let (t23, anc, tsv) = run("female");
        assert_eq!(t23, ["--", "CT", "--", "--"], "female 23andMe");
        assert_eq!(anc, ["00", "CT", "00", "00"], "female AncestryDNA");
        assert!(tsv.lines().any(|l| l == format!("{reason}\t3")), "{tsv}");
        let (t23, anc, tsv) = run("");
        assert_eq!(t23, ["--", "CT", "--", "T"], "no sex 23andMe");
        assert_eq!(anc, ["00", "CT", "TT", "00"], "no sex AncestryDNA");
        assert!(tsv.lines().any(|l| l == format!("{reason}\t2")), "{tsv}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A table with no `## table_format: 2` line, as every build before the
    /// strand came from the chain wrote it, or with another format, is
    /// refused before a site is read; the message names the rebuild.
    #[test]
    fn a_table_built_before_the_chain_strand_is_refused() {
        let dir = std::env::temp_dir().join(format!("og-consumer-format-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        let cols = "#rsid\tchrom\tpos37\tref37\tpos38\tref38\tstrand\nrs1\t1\t100\tG\t200\tC\t+\n";
        let table = |name: &str, meta: &str| {
            let p = dir.join(name);
            std::fs::write(&p, format!("## consumer sites: test\n{meta}{cols}")).expect("a table");
            p.to_string_lossy().into_owned()
        };
        let old = table("old.tsv", "## template_sites: 1\n");
        let e = read_table(&old).err().expect("refused");
        assert_eq!(e.code, 2, "{e:?}");
        assert!(
            e.msg.contains("has no '## table_format: 2' line"),
            "{}",
            e.msg
        );
        assert!(
            e.msg
                .contains("./scripts/setup.sh --consumer-sites <genome_dir>"),
            "{}",
            e.msg
        );
        let other = table("other.tsv", "## table_format: 3 (later)\n");
        let e = read_table(&other).err().expect("refused");
        assert!(
            e.msg
                .contains("site table format 3, and this og reads format 2"),
            "{}",
            e.msg
        );
        let good = table(
            "good.tsv",
            &format!("{}\n", super::super::TABLE_FORMAT_LINE),
        );
        assert_eq!(read_table(&good).expect("read").sites.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
        assert!(
            super::super::TABLE_FORMAT_LINE
                .starts_with(&format!("## table_format: {TABLE_FORMAT} (")),
            "the line og writes opens with the format og reads"
        );
    }

    #[test]
    fn a_good_export_removes_the_text_files_a_failed_one_left() {
        let out = std::env::temp_dir().join(format!("og-consumer-stale-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let out_dir = out.to_string_lossy().into_owned();
        let (gvcf, par) = (input("unit.g.vcf.gz"), input("par_grch38.bed"));
        let go = |sites: &str| {
            let sites = input(sites);
            let a = ExportArgs {
                gvcf: &gvcf,
                sites: &sites,
                sample: "S",
                sex: "male",
                par: Some(&par),
                out_dir: &out_dir,
                date: DosDate::parse("2026-01-02").expect("a date"),
            };
            export(&a, NonZero::new(2).expect("2 > 0"))
        };
        let txt = ["S_23andme_v5.txt", "S_ancestrydna_layout.txt"];
        assert!(go("badid-sites.tsv.gz").is_err());
        assert!(txt.iter().all(|t| out.join(t).exists()));
        assert!(!out.join("S_23andme_v5.zip").exists());
        go("unit-sites.tsv.gz").expect("export");
        assert!(txt.iter().all(|t| !out.join(t).exists()));
        assert!(out.join("S_23andme_v5.zip").exists());
        let _ = std::fs::remove_dir_all(&out);
    }

    /// Runs the export of the gVCF `text` (plain, written to a scratch
    /// file) on the unit site table as `sample`; the 23andMe calls and the
    /// summary table.
    fn run_text(
        name: &str,
        text: &str,
        sample: &str,
    ) -> Result<(Vec<(String, String)>, String), Fail> {
        let dir = std::env::temp_dir().join(format!(
            "og-consumer-{name}-{sample}-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        let gvcf = dir.join("in.g.vcf");
        std::fs::write(&gvcf, text).expect("the gVCF");
        let out = dir.join("out");
        let (gvcf, out_dir) = (gvcf.to_string_lossy(), out.to_string_lossy());
        let (sites, par) = (input("unit-sites.tsv.gz"), input("par_grch38.bed"));
        let a = ExportArgs {
            gvcf: &gvcf,
            sites: &sites,
            sample,
            sex: "male",
            par: Some(&par),
            out_dir: &out_dir,
            date: DosDate::parse("2026-01-02").expect("a date"),
        };
        let got = export(&a, NonZero::new(2).expect("2 > 0")).map(|_| {
            let z = std::fs::read(out.join(format!("{sample}_23andme_v5.zip"))).expect("the zip");
            let members = zip::read_all(&z).expect("a zip");
            let text = String::from_utf8(members[0].1.clone()).expect("ASCII");
            let calls = text
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| {
                    let c: Vec<&str> = l.split('\t').collect();
                    (c[0].to_owned(), c[3].to_owned())
                })
                .collect();
            let tsv = std::fs::read_to_string(out.join(format!("{sample}_consumer_export.tsv")))
                .expect("tsv");
            (calls, tsv)
        });
        let _ = std::fs::remove_dir_all(&dir);
        got
    }

    const HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr20,length=64444167>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

    #[test]
    fn a_weak_reference_call_is_no_genotype() {
        // D10: a reference answer needs GQ 20 or more (a missing GQ stays
        // readable) and FILTER PASS, `.` or RefCall. A variant call keeps
        // its bases whatever its GQ.
        let body = [
            "chr20\t90\t.\tA\t<*>\t0\t.\tEND=120\tGT:GQ\t0/0:3",
            "chr20\t150\t.\tC\t<*>\t0\t.\tEND=155\tGT:GQ\t0/0:20",
            "chr20\t160\t.\tG\t<*>\t0\t.\tEND=165\tGT\t0/0",
            "chr20\t170\t.\tT\t<*>\t0\tLowQual\tEND=175\tGT:GQ\t0/0:30",
            "chr20\t180\t.\tA\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/0:5",
            "chr20\t200\t.\tC\tT,<*>\t30\tRefCall\t.\tGT:GQ\t0/0:30",
            "chr20\t212\t.\tG\tA,<*>\t30\tPASS\t.\tGT:GQ\t0/1:3",
            "chr20\t215\t.\tT\t<*>\t0\t.\tEND=225\tGT:GQ\t0/0:19",
            "chr20\t230\t.\tG\t<*>\t0\t.\tEND=235\tGT:GQ\t0/0:.",
        ];
        let text = format!("{HEAD}\tS\n{}\n", body.join("\n"));
        let (calls, tsv) = run_text("weak", &text, "S").expect("export");
        // Ids and genotypes apart, so no line pairs an rsID with letters.
        let ids = (101..=109).map(|n| format!("rs{n}"));
        let want = ["--", "CC", "GG", "--", "--", "CC", "AG", "--", "GG"];
        for (id, g) in ids.zip(want) {
            assert_eq!(call(&calls, &id), g, "{id}");
        }
        let row = "no_call: weak reference call (GQ below 20, zero depth, or filtered)\t4";
        assert!(tsv.lines().any(|l| l == row), "{row} in {tsv}");
    }

    #[test]
    fn a_zero_depth_reference_call_is_no_genotype() {
        // A reference answer with no reads behind it is no genotype, whatever
        // its GQ says or when it has none: explicit DP 0 at a site, or
        // MIN_DP 0 on a reference block. Depth above 0 stays readable, and a
        // variant call keeps its bases at DP 0.
        let body = [
            "chr20\t90\t.\tA\t<*>\t0\t.\tEND=120\tGT:GQ:MIN_DP\t0/0:30:0",
            "chr20\t150\t.\tC\t<*>\t0\t.\tEND=155\tGT:MIN_DP\t0/0:0",
            "chr20\t160\t.\tG\t<*>\t0\t.\tEND=165\tGT:GQ:MIN_DP\t0/0:30:4",
            "chr20\t170\t.\tT\tC,<*>\t30\tPASS\t.\tGT:GQ:DP\t0/0:30:0",
            "chr20\t180\t.\tA\tT,<*>\t30\tPASS\t.\tGT:DP\t0/0:0",
            "chr20\t200\t.\tC\tT,<*>\t30\tPASS\t.\tGT:GQ:DP\t0/0:30:12",
            "chr20\t212\t.\tG\tA,<*>\t30\tPASS\t.\tGT:GQ:DP\t0/1:30:0",
        ];
        let text = format!("{HEAD}\tS\n{}\n", body.join("\n"));
        let (calls, tsv) = run_text("zero-depth", &text, "S").expect("export");
        let ids = (101..=107).map(|n| format!("rs{n}"));
        let want = ["--", "--", "GG", "--", "--", "CC", "AG"];
        for (id, g) in ids.zip(want) {
            assert_eq!(call(&calls, &id), g, "{id}");
        }
        let row = "no_call: weak reference call (GQ below 20, zero depth, or filtered)\t4";
        assert!(tsv.lines().any(|l| l == row), "{row} in {tsv}");
    }

    #[test]
    fn a_failed_sample_genotype_filter_is_no_genotype() {
        // FORMAT/FT is the sample's own genotype filter (VCF 4.3, 1.6.2).
        // A value other than missing, `.` or PASS makes a variant call
        // filtered and a reference answer weak, in a reference block, at an
        // exact record and in split SNV records, even under FILTER PASS.
        // S passes every FT; T fails four of them.
        let body = [
            "chr20\t90\t.\tA\t<*>\t0\tPASS\tEND=120\tGT:GQ:FT\t0/0:30:PASS\t0/0:30:LowGQ",
            "chr20\t150\t.\tC\tT,<*>\t30\tPASS\t.\tGT:GQ:FT\t0/1:60:PASS\t0/1:60:LowAlleleBalance",
            "chr20\t160\t.\tG\tA,<*>\t30\tPASS\t.\tGT:GQ:FT\t0/0:30:PASS\t0/0:30:LowDP",
            "chr20\t170\t.\tT\tC,<*>\t30\tPASS\t.\tGT:GQ:FT\t1/1:60:.\t1/1:60:.",
            "chr20\t180\t.\tA\tC\t30\tPASS\t.\tGT:FT\t1/0:PASS\t1/0:PASS",
            "chr20\t180\t.\tA\tG\t30\tPASS\t.\tGT:FT\t0/1:PASS\t0/1:LowGQ",
        ];
        let text = format!("{HEAD}\tS\tT\n{}\n", body.join("\n"));
        // Ids and genotypes apart, so no line pairs an rsID with letters.
        let ids = ["rs101", "rs102", "rs103", "rs104", "rs105"];
        for (sample, want, filtered, weak) in [
            ("S", ["AA", "CT", "GG", "CC", "CG"], 0, 0),
            ("T", ["--", "--", "--", "CC", "--"], 2, 2),
        ] {
            let (calls, tsv) = run_text("sample-ft", &text, sample).expect("export");
            for (id, g) in ids.iter().zip(want) {
                assert_eq!(call(&calls, id), g, "{sample} {id}");
            }
            // The weak-call label lists its causes ("GQ below 20, ...,
            // or filtered"), so it is matched by its start and its end.
            for (label, end, n) in [
                ("filtered call", "", filtered),
                ("weak reference call (GQ below 20", "or filtered)", weak),
            ] {
                let key = format!("no_call: {label}");
                let rows: Vec<&str> = tsv
                    .lines()
                    .filter(|l| l.starts_with(&key) && l.split('\t').next().unwrap().ends_with(end))
                    .collect();
                let got: Vec<&str> = rows.iter().filter_map(|l| l.split('\t').nth(1)).collect();
                let n = n.to_string();
                assert!(
                    got == [n.as_str()] || (n == "0" && got.is_empty()),
                    "{sample}: {key}... {n} in {tsv}"
                );
            }
        }
    }

    #[test]
    fn a_record_at_the_site_gives_its_first_base_only_when_that_base_is_defined() {
        // VCF fixes the base at POS for an allele as long as REF (an SNV or
        // MNP) or one that starts with REF's base (a padded indel). A
        // complex replacement of another length says nothing about the
        // base at POS, so the site is no genotype.
        let body = [
            "chr20\t100\t.\tACG\tTA\t30\tPASS\t.\tGT:GQ\t0/1:30",
            "chr20\t150\t.\tC\tCT\t30\tPASS\t.\tGT:GQ\t1/1:30",
            "chr20\t160\t.\tGA\tTC\t30\tPASS\t.\tGT:GQ\t0/1:30",
            "chr20\t170\t.\tT\tAGG\t30\tPASS\t.\tGT:GQ\t0/1:30",
            "chr20\t180\t.\tAG\tA\t30\tPASS\t.\tGT:GQ\t0/1:30",
        ];
        let text = format!("{HEAD}\tS\n{}\n", body.join("\n"));
        let (calls, tsv) = run_text("complex", &text, "S").expect("export");
        let ids = (101..=105).map(|n| format!("rs{n}"));
        let want = ["--", "CC", "GT", "--", "AA"];
        for (id, g) in ids.zip(want) {
            assert_eq!(call(&calls, &id), g, "{id}");
        }
        let row = "no_call: inside a deletion or a longer allele\t2";
        assert!(tsv.lines().any(|l| l == row), "{row} in {tsv}");
    }

    #[test]
    fn a_called_symbolic_deletion_masks_the_block_that_starts_inside_it() {
        // A <DEL> has a one-base padding REF and its span in INFO/END. A
        // reference block that starts inside the span gives no reference
        // call there; past END the block reads again.
        let body = [
            "chr20\t140\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=200\tGT:GQ\t0/1:40",
            "chr20\t141\t.\tC\t<*>\t0\t.\tEND=260\tGT:GQ\t0/0:30",
        ];
        let text = format!("{HEAD}\tS\n{}\n", body.join("\n"));
        let (calls, _) = run_text("symbolic-del", &text, "S").expect("export");
        for id in ["rs102", "rs103", "rs104", "rs105", "rs106"] {
            assert_eq!(call(&calls, id), "--", "{id} inside the <DEL>");
        }
        let past = ["rs107", "rs109", "rs111"];
        let want = ["GG", "GG", "CC"];
        for (id, g) in past.into_iter().zip(want) {
            assert_eq!(call(&calls, id), g, "{id} past the <DEL>");
        }
        // A reference placeholder alone is a block, not a span.
        let block = text
            .replace("<DEL>", "<NON_REF>")
            .replace("0/1:40", "0/0:40");
        let (calls, _) = run_text("symbolic-block", &block, "S").expect("export");
        assert_eq!(call(&calls, "rs102"), "CC");
    }

    #[test]
    fn a_symbolic_span_needs_a_passing_call_of_the_symbolic_allele() {
        // The <DEL> masks only when the sample calls it and the call passes
        // the site FILTER and the sample FT. Otherwise the block that starts
        // inside its END reads as if the record had no span.
        let block = "chr20\t141\t.\tC\t<*>\t0\t.\tEND=260\tGT:GQ\t0/0:30";
        let ids = ["rs102", "rs103", "rs104", "rs105", "rs106"];
        let export = |name: &str, line: &str| {
            let text = format!("{HEAD}\tS\n{line}\n{block}\n");
            run_text(name, &text, "S").expect("export").0
        };
        let plain = export(
            "symbolic-none",
            "chr20\t140\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t0/1:40",
        );
        assert_eq!(call(&plain, "rs102"), "CC");
        for (name, line) in [
            // GT calls the sequence ALT T, not the <DEL>.
            (
                "symbolic-other-alt",
                "chr20\t140\t.\tA\tT,<DEL>\t50\tPASS\tSVTYPE=DEL;END=200\tGT:GQ\t0/1:40",
            ),
            // The site FILTER failed.
            (
                "symbolic-filter",
                "chr20\t140\t.\tA\t<DEL>\t50\tLowQual\tSVTYPE=DEL;END=200\tGT:GQ\t0/1:40",
            ),
            // The sample's own genotype filter failed.
            (
                "symbolic-ft",
                "chr20\t140\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=200\tGT:GQ:FT\t0/1:40:LowGQ",
            ),
        ] {
            let calls = export(name, line);
            for id in ids {
                assert_eq!(call(&calls, id), call(&plain, id), "{name} {id}");
            }
        }
        // GT names the <DEL> as the second ALT: still masked, FT PASS too.
        for (name, line) in [
            (
                "symbolic-second-alt",
                "chr20\t140\t.\tA\tT,<DEL>\t50\tPASS\tSVTYPE=DEL;END=200\tGT:GQ\t0/2:40",
            ),
            (
                "symbolic-ft-pass",
                "chr20\t140\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=200\tGT:GQ:FT\t0/1:40:PASS",
            ),
        ] {
            let calls = export(name, line);
            for id in ids {
                assert_eq!(call(&calls, id), "--", "{name} {id}");
            }
        }
    }

    #[test]
    fn a_sparse_wrong_build_or_undeclared_block_cannot_supply_reference_calls() {
        let block = "chr20\t90\t.\tA\t<NON_REF>\t.\tPASS\tEND=120\tGT:GQ\t0/0:30";
        let text = format!("{HEAD}\tS\n{block}\n");
        let wrong_build = text.replace("length=64444167", "length=63025520");
        let e = run_text("wrong-build-block", &wrong_build, "S").unwrap_err();
        assert!(
            e.msg
                .contains("chr20 has length 63025520, expected 64444167 for GRCh38")
        );
        let undeclared = text.replace(",length=64444167", "");
        let e = run_text("unverified-block", &undeclared, "S").unwrap_err();
        assert!(e.msg.contains("cannot project reference blocks"));
        let (calls, _) = run_text("grch38-block", &text, "S").expect("verified block");
        assert_eq!(call(&calls, "rs101"), "AA");
    }

    #[test]
    fn split_multiallelic_sites_keep_both_observed_alleles() {
        let snv = |alt, gt| format!("chr20\t100\t.\tA\t{alt}\t30\tPASS\t.\tGT\t{gt}\n");
        for (i, (rows, expected)) in [
            (snv("C,G", "1/2"), "CG"),
            (snv("C", "1/0") + &snv("G", "0/1"), "CG"),
            (snv("G", "0/1") + &snv("C", "1/0"), "CG"),
            (snv("C", "1|0") + &snv("G", "0|1"), "CG"),
            (snv("C", "1/0") + &snv("G", "0/0"), "AC"),
            (snv("C", "1/.") + &snv("G", "0/0"), "--"),
            (snv("C", "1|0") + &snv("G", "1|0"), "--"),
            (snv("C", "1/1") + &snv("G", "0/1"), "--"),
        ]
        .into_iter()
        .enumerate()
        {
            let text = format!("{HEAD}\tS\n{rows}");
            let (calls, _) = run_text(&format!("split-{i}"), &text, "S").expect("export");
            assert_eq!(call(&calls, "rs101"), expected, "{rows}");
        }
    }

    #[test]
    fn split_copy_occupancy_respects_phase_sets() {
        let snv = |alt, sample| format!("chr20\t100\t.\tA\t{alt}\t30\tPASS\t.\t{sample}\n");
        for (i, (c, g, expected)) in [
            ("GT:PS\t1|0:90", "GT:PS\t1|0:95", "CG"),
            ("GT:PS\t1|0:90", "GT:PS\t1|0:090", "--"),
            ("GT:PS\t1|0:90", "GT:PS\t0|1:90", "CG"),
            ("GT\t1|0", "GT\t1|0", "--"),
            ("GT\t1|0", "GT:PS\t1|0:0", "CG"),
            ("GT:PS\t1|0:0", "GT:PS\t1|0:2147483647", "CG"),
            ("GT:PS\t1|0:90", "GT:PS\t1|0:2147483648", "--"),
            ("GT:PS\t1|0:90", "GT:PS\t1|0:-1", "--"),
            ("GT:PS\t1|0:90", "GT:PS\t1|0:bogus", "--"),
            ("GT:PS\t1|0:.", "GT:PS\t1|0:90", "--"),
            ("GT:PS\t1|0", "GT:PS\t1|0:90", "--"),
            ("GT:PS\t1|0:90", "GT:PS\t0|1:.", "CG"),
            ("GT:PS\t1|0:90", "GT:PS\t1/0:90", "CG"),
            ("GT:PS\t1|1:90", "GT:PS\t1|0:95", "--"),
            // A leading `|` phases the first allele: both ALTs claim copy 1
            // of set 90.
            ("GT:PS\t|1/0:90", "GT:PS\t|1/0:90", "--"),
        ]
        .into_iter()
        .enumerate()
        {
            let text = format!("{HEAD}\tS\n{}{}", snv("C", c), snv("G", g));
            let (calls, _) = run_text(&format!("split-phase-set-{i}"), &text, "S").expect("export");
            assert_eq!(call(&calls, "rs101"), expected, "{c} + {g}");
        }
    }

    #[test]
    fn split_placeholders_keep_the_original_alt_indexes() {
        let snv = |alt, gt| format!("chr20\t100\t.\tA\t{alt}\t30\tPASS\t.\tGT\t{gt}\n");
        for (i, (rows, expected)) in [
            (snv("C,<*>", "1/0") + &snv("G,<*>", "0/1"), "CG"),
            (snv("<*>,C", "2|0") + &snv("<NON_REF>,G", "0|2"), "CG"),
            (snv("<*>,C", "1/0") + &snv("G,<*>", "0/1"), "--"),
            (snv("C,<*>", "1/3") + &snv("G,<*>", "0/1"), "--"),
            (snv("C,<*>,T", "1/0") + &snv("G,<*>", "0/1"), "--"),
        ]
        .into_iter()
        .enumerate()
        {
            let text = format!("{HEAD}\tS\n{rows}");
            let (calls, _) =
                run_text(&format!("split-placeholder-{i}"), &text, "S").expect("export");
            assert_eq!(call(&calls, "rs101"), expected, "{rows}");
        }
    }

    #[test]
    fn split_triploid_calls_stop_the_export() {
        let text = format!(
            "{HEAD}\tS\n\
             chr20\t100\t.\tA\tC\t30\tPASS\t.\tGT\t0/1/1\n\
             chr20\t100\t.\tA\tG\t30\tPASS\t.\tGT\t0/1/1\n"
        );
        let e = run_text("split-triploid", &text, "S").unwrap_err();
        assert_eq!(e.code, 1);
        assert!(
            e.msg
                .contains("rs101 at chr20:100: a genotype of 3 alleles"),
            "{e:?}"
        );
    }

    #[test]
    fn split_sites_count_reference_checks_even_when_calls_are_withheld() {
        let text = format!(
            "{HEAD}\tS\n\
             chr20\t100\t.\tA\tC\t30\tPASS\t.\tGT:GQ\t0/0:3\n\
             chr20\t100\t.\tA\tG\t30\tPASS\t.\tGT\t0/1\n\
             chr20\t150\t.\tC\tA\t30\tLowQual\t.\tGT\t0/1\n\
             chr20\t150\t.\tC\tT\t30\tPASS\t.\tGT\t0/0\n\
             chr20\t160\t.\tG\tA\t30\tPASS\t.\tGT\t1/0\n\
             chr20\t160\t.\tG\tT\t30\tPASS\t.\tGT\t0/1\n\
             chr20\t170\t.\tT\tC\t30\tPASS\t.\tGT\t1|0\n\
             chr20\t170\t.\tT\tG\t30\tPASS\t.\tGT\t1|0\n"
        );
        let (calls, tsv) = run_text("split-reference-count", &text, "S").expect("export");
        for id in ["rs101", "rs102", "rs104"] {
            assert_eq!(call(&calls, id), "--", "{id}");
        }
        assert_eq!(call(&calls, "rs103"), "AT");
        assert!(
            tsv.lines().any(|line| line == "reference_checked\t4"),
            "{tsv}"
        );
    }

    #[test]
    fn a_multi_sample_gvcf_is_read_only_for_the_sample_it_names() {
        let text = format!(
            "{HEAD}\tFATHER\tCHILD\nchr20\t100\t.\tA\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/0:30\t1/1:30\n"
        );
        let e = run_text("two", &text, "S").unwrap_err();
        assert!(
            e.code == 1 && e.msg.contains("2 samples") && e.msg.contains("FATHER, CHILD"),
            "{e:?}"
        );
        let (child, _) = run_text("two", &text, "CHILD").expect("export");
        assert_eq!(call(&child, "rs101"), "TT");
        let (father, _) = run_text("two", &text, "FATHER").expect("export");
        assert_eq!(call(&father, "rs101"), "AA");
        // One sample column is read whatever its name.
        let one = format!("{HEAD}\tNA\nchr20\t100\t.\tA\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/1:30\n");
        let (calls, _) = run_text("one", &one, "S").expect("export");
        assert_eq!(call(&calls, "rs101"), "AT");
        // Without a #CHROM line two sample columns cannot be told apart.
        let bare = "chr20\t100\t.\tA\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/0:30\t1/1:30\n";
        let e = run_text("bare", bare, "S").unwrap_err();
        assert!(e.code == 1 && e.msg.contains("#CHROM"), "{e:?}");
        // Every record is checked while no #CHROM was seen, not only the
        // first one.
        let late = "chr20\t100\t.\tA\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/1:30\n\
                    chr20\t150\t.\tC\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/0:30\t1/1:30\n";
        let e = run_text("late", late, "S").unwrap_err();
        assert!(
            e.code == 1 && e.msg.contains("line 2") && e.msg.contains("#CHROM"),
            "{e:?}"
        );
    }

    #[test]
    fn rsids_keep_their_spelling() {
        let mut names = Vec::new();
        assert_eq!(RsId::new("rs10", &mut names), RsId::Rs(10));
        assert_eq!(RsId::new("i7001", &mut names), RsId::I(7001));
        assert_eq!(RsId::new("rs0", &mut names), RsId::Rs(0));
        assert_eq!(RsId::new("rs010", &mut names), RsId::Name(0));
        assert_eq!(RsId::new("rs99999999999", &mut names), RsId::Name(1));
        assert_eq!(&*names[0], "rs010");
    }

    #[test]
    fn python_find_and_slice() {
        assert_eq!(find(b"a\tb", b'\t', 0), 1);
        assert_eq!(find(b"a\tb", b'\t', 2), -1);
        assert_eq!(find(b"ab", b'\t', 5), -1);
        assert_eq!(slice(b"abc", 0, -1), b"ab");
        assert_eq!(slice(b"abc", 2, 1), b"");
    }

    #[test]
    fn end_as_re_search_finds_it() {
        assert_eq!(info_end(b"END=120"), Some(120));
        assert_eq!(info_end(b"X=1;END=5;Y"), Some(5));
        assert_eq!(info_end(b"XEND=9;END=7"), Some(7));
        assert_eq!(info_end(b"END=;END=3"), Some(3));
        assert_eq!(info_end(b"."), None);
    }

    #[test]
    fn dates() {
        assert_eq!(
            date_of(Some("2026-11-10"), None, 0).unwrap().to_string(),
            "2026-11-10"
        );
        assert!(date_of(Some("2026-13-01"), None, 0).is_err());
        assert_eq!(
            date_of(None, Some("0"), 9).map(|d| d.to_string()),
            Err("the date is outside 1980-01-01 to 2107-12-31".to_owned())
        );
        assert_eq!(
            date_of(None, Some("1762732800"), 0).unwrap().to_string(),
            "2025-11-10"
        );
        assert_eq!(
            date_of(None, None, 1_762_819_199).unwrap().to_string(),
            "2025-11-10"
        );
    }

    /// The --sex male warning names ways to run without a sex that the CLI
    /// takes: `--sex empty` is refused as an invalid choice, `--sex ''` is
    /// no sex.
    #[test]
    fn the_male_chrx_warning_names_a_sex_option_the_cli_takes() {
        let refused = match cli(&["--sex".to_owned(), "empty".to_owned()]) {
            Err(Usage(m)) => m,
            Ok(rc) => format!("exit {rc}"),
        };
        assert!(refused.contains("invalid choice"), "{refused}");
        assert!(
            X_HET_WARNING.contains("--sex ''")
                && X_HET_WARNING.contains("without its sex argument")
                && !X_HET_WARNING.contains("--sex empty")
                // The samplesheet sex is the whole run's, never an export retry.
                && !X_HET_WARNING.contains("empty sex column")
                && X_HET_WARNING.contains("a blank samplesheet sex is not such a rerun"),
            "{X_HET_WARNING}"
        );
        let p = Args::parse(&["--sex".to_owned(), String::new()], &["sex"]).unwrap();
        assert_eq!(p.get("sex"), Some(""));
    }

    #[test]
    fn float_gq_below_20_is_treated_as_weak_reference_call() {
        // FreeBayes writes float GQ (e.g. 8.5, 19.9); D10 still keeps >= 20 and missing GQ.
        let body = [
            "chr20\t90\t.\tA\t<*>\t0\t.\tEND=120\tGT:GQ\t0/0:8.5",
            "chr20\t150\t.\tC\t<*>\t0\t.\tEND=155\tGT:GQ\t0/0:20.0",
            "chr20\t160\t.\tG\t<*>\t0\t.\tEND=165\tGT:GQ\t0/0:19.9",
            "chr20\t180\t.\tA\tT,<*>\t30\tPASS\t.\tGT:GQ\t0/0:12.5",
            "chr20\t212\t.\tG\tA,<*>\t30\tPASS\t.\tGT:GQ\t0/1:3.5",
        ];
        let text = format!("{HEAD}\tS\n{}\n", body.join("\n"));
        let (calls, _) = run_text("float-gq", &text, "S").expect("export");
        assert_eq!(call(&calls, "rs101"), "--");
        assert_eq!(call(&calls, "rs102"), "CC");
        assert_eq!(call(&calls, "rs103"), "--");
        assert_eq!(call(&calls, "rs105"), "--");
        assert_eq!(call(&calls, "rs107"), "AG");
    }

    #[test]
    fn reference_checked_includes_mismatched_records() {
        // Checking 1 matching + 2 mismatching records must report 3 checked, 2 differ.
        let mut tally = Tally::default();
        let rec_ok = Rec {
            pos: 100,
            end: 100,
            ref_: b"A",
            alts: b"G",
            filter: b"PASS",
            sample: Some((b"GT", b"0/1")),
        };
        let rec_bad = Rec {
            pos: 100,
            end: 100,
            ref_: b"C",
            alts: b"G",
            filter: b"PASS",
            sample: Some((b"GT", b"0/1")),
        };
        let _ = call_from_record(&rec_ok, 100, b'A', &mut tally).unwrap();
        let _ = call_from_record(&rec_bad, 100, b'A', &mut tally).unwrap();
        let _ = call_from_record(&rec_bad, 100, b'A', &mut tally).unwrap();
        assert_eq!(tally.reference_mismatch, 2);
        assert_eq!(
            tally.reference_checked, 3,
            "reference_checked must include mismatched records so checked >= mismatch"
        );
    }
}
