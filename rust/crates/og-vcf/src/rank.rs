//! `og vcf csq-rank`: one transcript, one frequency tier and one call verdict
//! per VEP record, written as `PGP_*` INFO tags.
//!
//! A VCF goes in, the same VCF comes out with ranking tags on each record:
//!
//! - **Transcript.** Per gene (`Gene`, else `SYMBOL`): the CSQ entry of the
//!   gene's MANE Select or HIGH/MODERATE MANE Plus Clinical entries, else its
//!   canonical one (`CANONICAL=YES`), else of any of its transcripts. Within
//!   that set take the most severe `IMPACT`, preferring Select in a tie. Then
//!   the most severe of the genes' entries; a tie goes to the MANE set, then
//!   the canonical one, then the first entry. So a neighbouring gene's MANE
//!   flank entry does not hide a call in a gene without MANE Select.
//!   Entries without a gene count only when no entry names one.
//!   `PGP_IMPACT`, `PGP_CSQ` and `PGP_GENE` are that entry's `IMPACT`,
//!   `Consequence` and `SYMBOL`; `PGP_TX` names its set (`MANE`,
//!   `MANE_PLUS_CLINICAL`, `CANONICAL`, `ANY`, or `NONE` without a CSQ).
//!   `PGP_TX_ID` records the selected transcript on Plus-aware input.
//! - **Frequency.** `MAX_AF` when the CSQ has that field, else `gnomADe_AF`
//!   and `gnomADg_AF`; the highest value over every entry (`&`-joined values
//!   too). `PGP_FREQ` is `rare` (below `--rare-af`), `common`, `unknown` (no
//!   value) or `none` (no frequency field at all).
//! - **Call.** From the first sample: GQ below `--min-gq`, DP below
//!   `--min-dp`, an alt read fraction outside `--het-lo`..`--het-hi` on a
//!   heterozygote or below `--hom-lo` on a homozygous alt call make the call
//!   `weak` (`PGP_CALL_WHY` gives the reason, e.g. `GQ11,AB0.29`). A partial
//!   genotype without a weak quality metric remains `unknown`. Other calls
//!   are `ok` when at least one metric could be judged, else `unknown`.
//!
//! The floors go into the header as `##PGP_CALL_FLOOR=`, which the summary
//! reads. Tags and header lines of an earlier pass are replaced.
//!
//! The work per record is a scan for tabs, `;`, `,` and `|`: no field is
//! copied except into the output, and only the CSQ fields the rule reads are
//! split out of each entry.

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::io::{self, BufRead, Write};

use crate::{Balance, Gt};
use memchr::{memchr, memchr_iter, memmem};
use smallvec::SmallVec;

/// Which records are written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Keep {
    /// Every record.
    All,
    /// Every record whose frequency tier is not `common`.
    NonCommon,
}

/// The thresholds, each with the text it was given as, which the
/// `##PGP_CALL_FLOOR` line repeats.
#[derive(Debug, Clone, PartialEq)]
pub struct Floors {
    pub rare_af: f64,
    pub min_gq: Floor,
    pub min_dp: Floor,
    pub het_lo: Floor,
    pub het_hi: Floor,
    pub hom_lo: Floor,
}

/// One threshold: its value and the text it was given as.
#[derive(Debug, Clone, PartialEq)]
pub struct Floor {
    pub value: f64,
    pub text: String,
}

impl Floor {
    /// Reads a decimal number (`30`, `0.2`, `.5`, `1e-3`, a sign allowed).
    pub fn parse(text: &str) -> Option<Floor> {
        let b = text.as_bytes();
        let body = b.strip_prefix(b"+").or(b.strip_prefix(b"-")).unwrap_or(b);
        let (mantissa, exp) = match body.iter().position(|&c| c == b'e' || c == b'E') {
            Some(i) => (&body[..i], Some(&body[i + 1..])),
            None => (body, None),
        };
        let digits = mantissa.iter().filter(|c| c.is_ascii_digit()).count();
        let dots = mantissa.iter().filter(|&&c| c == b'.').count();
        let mantissa_ok = digits > 0 && dots <= 1 && digits + dots == mantissa.len();
        let exp_ok = exp.is_none_or(|e| {
            let e = e.strip_prefix(b"+").or(e.strip_prefix(b"-")).unwrap_or(e);
            !e.is_empty() && e.iter().all(u8::is_ascii_digit)
        });
        if !(mantissa_ok && exp_ok) {
            return None;
        }
        let value: f64 = text.parse().ok()?;
        value.is_finite().then(|| Floor {
            value,
            text: text.to_owned(),
        })
    }

    fn default(value: f64, text: &str) -> Floor {
        Floor {
            value,
            text: text.to_owned(),
        }
    }
}

impl Default for Floors {
    /// GQ 30, DP 10, a heterozygote's alt fraction 0.2-0.8, a homozygote's
    /// at least 0.8, rare below 1%.
    fn default() -> Floors {
        Floors {
            rare_af: 0.01,
            min_gq: Floor::default(30.0, "30"),
            min_dp: Floor::default(10.0, "10"),
            het_lo: Floor::default(0.2, "0.2"),
            het_hi: Floor::default(0.8, "0.8"),
            hom_lo: Floor::default(0.8, "0.8"),
        }
    }
}

/// The transcript set the ranked entry came from, the preferred set first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum TxSet {
    Mane,
    Plus,
    Canonical,
    Any,
    None,
}

impl TxSet {
    fn as_str(self) -> &'static str {
        match self {
            TxSet::Mane => "MANE",
            TxSet::Plus => "MANE_PLUS_CLINICAL",
            TxSet::Canonical => "CANONICAL",
            TxSet::Any => "ANY",
            TxSet::None => "NONE",
        }
    }
}

/// Shared with the secondary-findings collector, which needs every gene's
/// pick even when a different gene wins the record.
#[derive(Clone, Copy)]
pub struct TranscriptRank {
    set: TxSet,
    severity: u8,
}

impl TranscriptRank {
    pub fn new(impact: &[u8], select: &[u8], plus: &[u8], canonical: &[u8]) -> Self {
        let named = |field: &[u8]| !field.is_empty() && field != b".";
        let set = if named(select) {
            TxSet::Mane
        } else if named(plus) && matches!(impact, b"HIGH" | b"MODERATE") {
            TxSet::Plus
        } else if canonical == b"YES" {
            TxSet::Canonical
        } else {
            TxSet::Any
        };
        Self {
            set,
            severity: severity(impact),
        }
    }

    /// Larger wins within a gene. Select breaks a severity tie with Plus.
    pub fn priority(self) -> (u8, u8, bool) {
        let tier = match self.set {
            TxSet::Mane | TxSet::Plus => 3,
            TxSet::Canonical => 2,
            TxSet::Any => 1,
            TxSet::None => 0,
        };
        (tier, self.severity, self.set == TxSet::Mane)
    }

    pub fn reason(self) -> &'static str {
        self.set.as_str()
    }

    /// Prefer the annotated VEP Feature, falling back to the MANE accession.
    pub fn id<'a>(self, feature: &'a [u8], select: &'a [u8], plus: &'a [u8]) -> &'a [u8] {
        if !feature.is_empty() && feature != b"." {
            return feature;
        }
        match self.set {
            TxSet::Mane => select,
            TxSet::Plus => plus,
            _ => b"",
        }
    }
}

/// FORMAT/GQ may be a VCF Float, including scientific notation.
/// Keep the fractional part for comparison against a user-supplied floor.
pub fn genotype_quality(value: &[u8]) -> Option<f64> {
    std::str::from_utf8(value)
        .ok()?
        .parse::<f64>()
        .ok()
        .filter(|n| n.is_finite() && *n >= 0.0)
}

/// The frequency tier.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FreqTier {
    Rare,
    Common,
    /// The CSQ has a frequency field, but no entry gives a value.
    Unknown,
    /// The CSQ has no frequency field at all.
    NoField,
}

impl FreqTier {
    fn as_str(self) -> &'static str {
        match self {
            FreqTier::Rare => "rare",
            FreqTier::Common => "common",
            FreqTier::Unknown => "unknown",
            FreqTier::NoField => "none",
        }
    }
}

/// The severity rank of an `IMPACT`: anything else ranks below MODIFIER.
fn severity(impact: &[u8]) -> u8 {
    match impact {
        b"HIGH" => 5,
        b"MODERATE" => 4,
        b"LOW" => 3,
        b"MODIFIER" => 2,
        _ => 1,
    }
}

/// The tags an earlier pass wrote, which this one replaces.
const TAGS: [&[u8]; 8] = [
    b"IMPACT",
    b"CSQ",
    b"GENE",
    b"TX",
    b"TX_ID",
    b"FREQ",
    b"CALL",
    b"CALL_WHY",
];

/// `PGP_<tag>=` for one of [`TAGS`].
fn is_old_tag(item: &[u8]) -> bool {
    item.strip_prefix(b"PGP_").is_some_and(|rest| {
        TAGS.iter()
            .any(|t| rest.starts_with(t) && rest.get(t.len()) == Some(&b'='))
    })
}

/// `##INFO=<ID=PGP_<tag>,` for one of [`TAGS`].
fn is_old_header(line: &[u8]) -> bool {
    line.starts_with(b"##PGP_CALL_FLOOR=")
        || line.strip_prefix(b"##INFO=<ID=PGP_").is_some_and(|rest| {
            TAGS.iter()
                .any(|t| rest.starts_with(t) && rest.get(t.len()) == Some(&b','))
        })
}

/// A whole number: one or more ASCII digits.
fn is_digits(s: &[u8]) -> bool {
    !s.is_empty() && s.iter().all(u8::is_ascii_digit)
}

/// A frequency value: `[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?`, so no sign, no
/// `nan` or `inf`, and at least one digit after a dot.
pub(crate) fn is_frequency(s: &[u8]) -> bool {
    let (mantissa, exp) = match s.iter().position(|&c| c == b'e' || c == b'E') {
        Some(i) => (&s[..i], Some(&s[i + 1..])),
        None => (s, None),
    };
    let mantissa_ok = match memchr(b'.', mantissa) {
        Some(d) => mantissa[..d].iter().all(u8::is_ascii_digit) && is_digits(&mantissa[d + 1..]),
        None => is_digits(mantissa),
    };
    mantissa_ok
        && exp.is_none_or(|e| is_digits(e.strip_prefix(b"+").or(e.strip_prefix(b"-")).unwrap_or(e)))
}

/// A number made of ASCII digits and at most one `.` and exponent, already
/// checked; as `strtod` reads it.
pub(crate) fn number(s: &[u8]) -> f64 {
    std::str::from_utf8(s)
        .ok()
        .and_then(|t| t.parse().ok())
        .unwrap_or(0.0)
}

/// Parts of `s` between `sep`, as awk's `split` gives them: none for an
/// empty string.
fn split(s: &[u8], sep: u8) -> impl Iterator<Item = &[u8]> {
    let parts = (!s.is_empty()).then(|| s.split(move |&c| c == sep));
    parts.into_iter().flatten()
}

/// Where the fields the rule reads sit in a CSQ entry.
#[derive(Debug, Default)]
struct Layout {
    /// Every name of every CSQ header line seen, with its 0-based position
    /// (a later line or a name given twice wins, as awk's `col[]`).
    col: HashMap<Vec<u8>, usize>,
    impact: Option<usize>,
    mane: Option<usize>,
    plus: Option<usize>,
    feature: Option<usize>,
    canonical: Option<usize>,
    consequence: Option<usize>,
    symbol: Option<usize>,
    /// The `Gene` id, which tells genes apart (else `SYMBOL` does).
    gene_id: Option<usize>,
    max_af: Option<usize>,
    max_af_pops: Option<usize>,
    max_af_an: Option<usize>,
    /// The frequency fields, fixed at `#CHROM`.
    freq: SmallVec<[usize; 2]>,
    /// One past the highest position above.
    need: usize,
}

impl Layout {
    /// Takes the names of a `##INFO=<ID=CSQ,` line: after the last
    /// `Format: `, up to the first `"`, split on `|`.
    fn add_csq_line(&mut self, line: &[u8]) {
        let mut s = line;
        if let Some(at) = memmem::rfind(s, b"Format: ") {
            s = &s[at + b"Format: ".len()..];
        }
        if let Some(q) = memchr(b'"', s) {
            s = &s[..q];
        }
        for (i, name) in split(s, b'|').enumerate() {
            self.col.insert(name.to_vec(), i);
        }
        self.index();
    }

    /// Fixes the frequency fields: `MAX_AF`, else the two gnomAD ones.
    fn set_freq(&mut self) {
        self.freq.clear();
        if let Some(&i) = self.col.get(b"MAX_AF".as_slice()) {
            self.freq.push(i);
        } else {
            self.freq
                .extend(self.col.get(b"gnomADe_AF".as_slice()).copied());
            self.freq
                .extend(self.col.get(b"gnomADg_AF".as_slice()).copied());
        }
        self.index();
    }

    fn index(&mut self) {
        let get = |n: &[u8]| self.col.get(n).copied();
        self.impact = get(b"IMPACT");
        self.mane = get(b"MANE_SELECT");
        self.plus = get(b"MANE_PLUS_CLINICAL");
        self.feature = get(b"Feature");
        self.max_af = get(b"MAX_AF");
        self.max_af_pops = get(b"MAX_AF_POPS");
        self.max_af_an = get(b"MAX_AF_AN");
        self.canonical = get(b"CANONICAL");
        self.consequence = get(b"Consequence");
        self.symbol = get(b"SYMBOL");
        self.gene_id = get(b"Gene");
        self.need = [
            self.impact,
            self.mane,
            self.plus,
            self.feature,
            self.max_af_pops,
            self.max_af_an,
            self.canonical,
            self.consequence,
            self.symbol,
            self.gene_id,
        ]
        .into_iter()
        .flatten()
        .chain(self.freq.iter().copied())
        .map(|i| i + 1)
        .max()
        .unwrap_or(0);
    }
}

/// Current best transcript of a gene. Remember the input order for ties.
struct GenePick<'a> {
    key: &'a [u8],
    rank: TranscriptRank,
    at: usize,
    entry: &'a [u8],
}

/// The fields of one CSQ entry up to `need`; a missing one reads as empty.
struct Entry<'a>(SmallVec<[&'a [u8]; 64]>);

impl<'a> Entry<'a> {
    fn new(entry: &'a [u8], need: usize) -> Entry<'a> {
        Entry(entry.splitn(need + 1, |&c| c == b'|').take(need).collect())
    }

    fn get(&self, i: Option<usize>) -> &'a [u8] {
        i.and_then(|i| self.0.get(i).copied()).unwrap_or(b"")
    }
}

/// Aggregate only population annotations. Log no sample, site or genotype.
/// Count a tie once under the complete MAX_AF_POPS label VEP supplied.
struct CommonDrops {
    count: u64,
    low: f64,
    high: f64,
    invalid: u64,
    min_an: Option<u64>,
    unknown_an: u64,
}

impl CommonDrops {
    fn add(groups: &mut BTreeMap<Vec<u8>, Self>, pops: &[u8], af: f64, an: &[u8]) {
        let label: &[u8] = if pops.is_empty()
            || pops == b"."
            || !pops
                .iter()
                .all(|c| c.is_ascii_alphanumeric() || b"_-&.".contains(c))
        {
            b"unknown"
        } else {
            pops
        };
        // No allocation for a group already seen on this stream.
        let drops = if let Some(d) = groups.get_mut(label) {
            d
        } else {
            groups.entry(label.to_vec()).or_insert(Self {
                count: 0,
                low: 1.0,
                high: 0.0,
                invalid: 0,
                min_an: None,
                unknown_an: 0,
            })
        };
        drops.record(af, an);
    }

    fn record(&mut self, af: f64, an: &[u8]) {
        self.count += 1;
        // Preserve the established tier for malformed, out-of-range numbers,
        // but never present them as measured population proportions.
        if (0.0..=1.0).contains(&af) {
            self.low = self.low.min(af);
            self.high = self.high.max(af);
        } else {
            self.invalid += 1;
        }
        if let Some(n) = std::str::from_utf8(an)
            .ok()
            .and_then(|s| s.parse::<u64>().ok())
            .filter(|&n| n > 0)
        {
            self.min_an = Some(self.min_an.map_or(n, |prev| prev.min(n)));
        } else {
            self.unknown_an += 1;
        }
    }
}

/// Ranks a VCF stream.
pub struct Ranker {
    keep: Keep,
    floors: Floors,
    layout: Layout,
    common: BTreeMap<Vec<u8>, CommonDrops>,
    /// Global gnomAD fields have no MAX_AF_POPS label.
    fallback_common: BTreeMap<&'static str, u64>,
    #[cfg(test)]
    scanned_entries: usize,
    /// The new INFO of the record being written, reused.
    info: Vec<u8>,
    /// What made the call weak, reused.
    why: Vec<u8>,
}

/// Why ranking stopped: reading or writing failed.
#[derive(Debug)]
pub struct Error(pub io::Error);

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl std::error::Error for Error {}

impl Ranker {
    /// One line per population, tied group or global field. The first qualifying CSQ value
    /// establishes the drop. A later entry might have an even higher value.
    pub fn common_summary(&self) -> String {
        let mut lines = String::new();
        for (pops, d) in &self.common {
            let pops = String::from_utf8_lossy(pops);
            let range = if d.count == d.invalid {
                "unavailable".into()
            } else if d.low == d.high {
                d.low.to_string()
            } else {
                format!("{}..{}", d.low, d.high)
            };
            let invalid = if d.invalid == 0 {
                String::new()
            } else {
                format!(", {} out of range", d.invalid)
            };
            let minimum = d
                .min_an
                .map_or_else(String::new, |n| format!(", minimum AN {n}"));
            lines.push_str(&format!(
                "og vcf csq-rank: excluded {} at first MAX_AF >= {} (MAX_AF_POPS={pops}, triggering AF {range}{invalid}{minimum}, unknown AN in {}). Review population support with --keep all.\n",
                d.count,self.floors.rare_af,d.unknown_an));
        }
        for (field, count) in &self.fallback_common {
            lines.push_str(&format!(
                "og vcf csq-rank: excluded {count} at first {field} >= {} (MAX_AF column absent). Review population support with --keep all.\n",
                self.floors.rare_af));
        }
        lines
    }

    pub fn new(keep: Keep, floors: Floors) -> Ranker {
        Ranker {
            keep,
            floors,
            layout: Layout::default(),
            common: BTreeMap::new(),
            fallback_common: BTreeMap::new(),
            #[cfg(test)]
            scanned_entries: 0,
            info: Vec::with_capacity(4096),
            why: Vec::new(),
        }
    }

    /// Reads `input` to its end and writes the ranked VCF to `out`. Each
    /// line is written with a `\n`, also a last line that had none.
    pub fn run(&mut self, mut input: impl BufRead, mut out: impl Write) -> Result<(), Error> {
        let mut line = Vec::with_capacity(1 << 16);
        loop {
            line.clear();
            if input.read_until(b'\n', &mut line).map_err(Error)? == 0 {
                break;
            }
            if line.last() == Some(&b'\n') {
                line.pop();
            }
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            self.line(&line, &mut out).map_err(Error)?;
        }
        out.flush().map_err(Error)
    }

    /// One line: a header line, passed through, dropped or followed by the
    /// new header lines, or a record.
    pub fn line(&mut self, line: &[u8], out: &mut impl Write) -> io::Result<()> {
        if line.starts_with(b"##INFO=<ID=CSQ,") {
            self.layout.add_csq_line(line);
        } else if is_old_header(line) {
            return Ok(());
        } else if line.starts_with(b"#CHROM") {
            self.layout.set_freq();
            self.write_header(out)?;
        } else if !line.starts_with(b"#") {
            return self.record(line, out);
        }
        out.write_all(line)?;
        out.write_all(b"\n")
    }

    fn write_header(&self, out: &mut impl Write) -> io::Result<()> {
        const INFO: [(&str, &str, &str); 7] = [
            (
                "PGP_IMPACT",
                "1",
                "IMPACT of the ranked CSQ entry: per gene most severe MANE Select or Plus Clinical, else canonical, else any transcript; then the most severe gene",
            ),
            ("PGP_CSQ", "1", "Consequence of the ranked CSQ entry"),
            ("PGP_GENE", "1", "SYMBOL of the ranked CSQ entry"),
            (
                "PGP_TX",
                "1",
                "Transcript set of the ranked CSQ entry: MANE, MANE_PLUS_CLINICAL, CANONICAL or ANY",
            ),
            (
                "PGP_FREQ",
                "1",
                "Frequency tier: rare, common, unknown (no frequency for the allele) or none (no frequency field)",
            ),
            (
                "PGP_CALL",
                "1",
                "Genotype call check: ok, weak or unknown, against ##PGP_CALL_FLOOR",
            ),
            (
                "PGP_CALL_WHY",
                ".",
                "What made the call weak: GQ, DP or alt read fraction AB",
            ),
        ];
        for (id, number, what) in INFO {
            writeln!(
                out,
                "##INFO=<ID={id},Number={number},Type=String,Description=\"{what} (og vcf csq-rank)\">"
            )?;
        }
        if self.layout.plus.is_some() {
            writeln!(
                out,
                "##INFO=<ID=PGP_TX_ID,Number=1,Type=String,Description=\"Ranked VEP Feature or MANE accession (og vcf csq-rank)\">"
            )?;
        }
        let f = &self.floors;
        writeln!(
            out,
            "##PGP_CALL_FLOOR=GQ={},DP={},HET_AB={}-{},HOM_AB={}",
            f.min_gq.text, f.min_dp.text, f.het_lo.text, f.het_hi.text, f.hom_lo.text
        )
    }

    /// One record, or nothing when `--keep noncommon` drops it.
    fn record(&mut self, line: &[u8], out: &mut impl Write) -> io::Result<()> {
        // The first ten tabs end CHROM..the first sample; more are not needed.
        let mut tabs = [0usize; 10];
        let mut n = 0;
        for at in memchr_iter(b'\t', line) {
            if n == tabs.len() {
                break;
            }
            tabs[n] = at;
            n += 1;
        }
        let field = |k: usize| -> &[u8] {
            let start = if k == 0 { 0 } else { tabs[k - 1] + 1 };
            let end = if k < n { tabs[k] } else { line.len() };
            &line[start..end]
        };
        // awk's NF: an empty line has no field.
        let nf_at_least = |k: usize| !line.is_empty() && n + 1 >= k;

        // INFO without the old tags and `.`; the last CSQ= value.
        let info_in: &[u8] = if nf_at_least(8) { field(7) } else { b"" };
        self.info.clear();
        let mut csq: &[u8] = b"";
        for item in split(info_in, b';') {
            if let Some(v) = item.strip_prefix(b"CSQ=") {
                csq = v;
            }
            if item == b"." || is_old_tag(item) {
                continue;
            }
            if !self.info.is_empty() {
                self.info.push(b';');
            }
            self.info.extend_from_slice(item);
        }

        // Keep the first of equal transcript choices per gene (Gene, else SYMBOL).
        let l = &self.layout;
        let mut genes: SmallVec<[GenePick; 8]> = SmallVec::new();
        let mut known = false;
        let mut max_af = -1.0f64;
        for (at, entry) in split(csq, b',').enumerate() {
            #[cfg(test)]
            {
                self.scanned_entries += 1;
            }
            let e = Entry::new(entry, l.need);
            // Only annotated population fields participate. INFO/AF can be
            // the individual's allele fraction. Keep scanning every entry and
            // every & value until a common tier cannot possibly be reversed.
            for &k in &l.freq {
                for v in split(e.get(Some(k)), b'&').filter(|v| is_frequency(v)) {
                    let af = number(v);
                    if self.keep == Keep::NonCommon && af >= self.floors.rare_af {
                        if Some(k) == l.max_af {
                            CommonDrops::add(
                                &mut self.common,
                                e.get(l.max_af_pops),
                                af,
                                e.get(l.max_af_an),
                            );
                        } else {
                            let field = if l.col.get(b"gnomADe_AF".as_slice()) == Some(&k) {
                                "gnomADe_AF"
                            } else {
                                "gnomADg_AF"
                            };
                            *self.fallback_common.entry(field).or_default() += 1;
                        }
                        return Ok(());
                    }
                    known = true;
                    max_af = max_af.max(af);
                }
            }
            let rank = TranscriptRank::new(
                e.get(l.impact),
                e.get(l.mane),
                e.get(l.plus),
                e.get(l.canonical),
            );
            let mut key = e.get(l.gene_id);
            if key.is_empty() {
                key = e.get(l.symbol);
            }
            let pick = GenePick {
                key,
                rank,
                at,
                entry,
            };
            if let Some(previous) = genes.iter_mut().find(|g| g.key == key) {
                if rank.priority() > previous.rank.priority() {
                    *previous = pick;
                }
            } else {
                genes.push(pick);
            }
        }
        // Across genes severity comes first. Ignore anonymous entries when
        // there is a named gene, and keep the earliest entry on equal ranks.
        let named = genes.iter().any(|g| !g.key.is_empty());
        let best = genes
            .iter()
            .filter(|g| !named || !g.key.is_empty())
            .min_by_key(|g| (std::cmp::Reverse(g.rank.severity), g.rank.set, g.at));
        let (mut imp, mut cons, mut gene, mut tx_id): (&[u8], &[u8], &[u8], &[u8]) =
            (b"", b"", b"", b"");
        let mut tx = TxSet::None;
        if let Some(g) = best {
            let e = Entry::new(g.entry, l.need);
            (imp, cons, gene) = (e.get(l.impact), e.get(l.consequence), e.get(l.symbol));
            tx = g.rank.set;
            if l.plus.is_some() {
                tx_id = g.rank.id(e.get(l.feature), e.get(l.mane), e.get(l.plus));
            }
        }
        if imp.is_empty() {
            imp = b"NONE";
        }
        if cons.is_empty() {
            cons = b".";
        }
        if gene.is_empty() {
            gene = b".";
        }
        let freq = if l.freq.is_empty() {
            FreqTier::NoField
        } else if !known {
            FreqTier::Unknown
        } else if max_af < self.floors.rare_af {
            FreqTier::Rare
        } else {
            FreqTier::Common
        };

        self.why.clear();
        let call = if nf_at_least(10) {
            self.judge(field(8), field(9))
        } else {
            "unknown"
        };

        // CHROM..FILTER, the new INFO, the rest.
        if nf_at_least(8) {
            out.write_all(&line[..tabs[6] + 1])?;
        } else if line.is_empty() {
            out.write_all(b"\t\t\t\t\t\t\t")?;
        } else {
            out.write_all(line)?;
            for _ in (n + 1)..8 {
                out.write_all(b"\t")?;
            }
        }
        if !self.info.is_empty() {
            out.write_all(&self.info)?;
            out.write_all(b";")?;
        }
        for (k, v) in [
            (&b"PGP_IMPACT="[..], imp),
            (b";PGP_CSQ=", cons),
            (b";PGP_GENE=", gene),
            (b";PGP_TX=", tx.as_str().as_bytes()),
        ] {
            out.write_all(k)?;
            out.write_all(v)?;
        }
        if !tx_id.is_empty() {
            out.write_all(b";PGP_TX_ID=")?;
            out.write_all(tx_id)?;
        }
        for (k, v) in [
            (&b";PGP_FREQ="[..], freq.as_str().as_bytes()),
            (b";PGP_CALL=", call.as_bytes()),
        ] {
            out.write_all(k)?;
            out.write_all(v)?;
        }
        if !self.why.is_empty() {
            out.write_all(b";PGP_CALL_WHY=")?;
            out.write_all(&self.why)?;
        }
        if nf_at_least(9) {
            out.write_all(&line[tabs[7]..])?;
        }
        out.write_all(b"\n")
    }

    /// The call check of the first sample; fills `self.why`.
    fn judge(&mut self, format: &[u8], sample: &[u8]) -> &'static str {
        self.why.clear();
        let (mut gt, mut gq, mut dp, mut ad): (&[u8], &[u8], &[u8], &[u8]) = (b"", b"", b"", b"");
        let mut values = split(sample, b':');
        for key in split(format, b':') {
            let v = values.next().unwrap_or(b"");
            match key {
                b"GT" => gt = v,
                b"GQ" => gq = v,
                b"DP" => dp = v,
                b"AD" => ad = v,
                _ => {}
            }
        }
        let f = &self.floors;
        let mut judged = false;
        if let Some(value) = genotype_quality(gq) {
            judged = true;
            if value < f.min_gq.value {
                push_why(&mut self.why, b"GQ", gq);
            }
        }
        if is_digits(dp) {
            judged = true;
            if number(dp) < f.min_dp.value {
                push_why(&mut self.why, b"DP", dp);
            }
        }
        // Phase punctuation does not change the alleles used for balance.
        let genotype = Gt::parse(gt);
        let balance = genotype.as_ref().and_then(Gt::balance);
        // A called `0/0` has no balance rule but its AD still counts as judged.
        let diploid = genotype.as_ref().and_then(Gt::called_diploid).is_some();
        let ad_ok = memchr(b',', ad).is_some() && split(ad, b',').all(is_digits);
        if (diploid || balance.is_some()) && ad_ok {
            let (mut total, mut alt) = (0.0f64, 0.0f64);
            for (i, v) in split(ad, b',').enumerate() {
                let x = number(v);
                total += x;
                if i > 0 {
                    alt += x;
                }
            }
            if total > 0.0 {
                judged = true;
                let ab = alt / total;
                let weak = match balance {
                    Some(Balance::Het) => ab < f.het_lo.value || ab > f.het_hi.value,
                    Some(Balance::AllAlt) => ab < f.hom_lo.value,
                    None => false,
                };
                if weak {
                    let text = pycompat::fmt::fixed(ab, 2);
                    push_why(&mut self.why, b"AB", text.as_bytes());
                }
            }
        }
        if !self.why.is_empty() {
            "weak"
        } else if judged && !genotype.is_some_and(|gt| gt.is_partial()) {
            "ok"
        } else {
            "unknown"
        }
    }
}

fn push_why(why: &mut Vec<u8>, name: &[u8], value: &[u8]) {
    if !why.is_empty() {
        why.push(b',');
    }
    why.extend_from_slice(name);
    why.extend_from_slice(value);
}

const USAGE: &str =
    "usage: og vcf csq-rank [--keep all|noncommon] [--rare-af 0.01] [--min-gq 30] [--min-dp 10]
                       [--het-lo 0.2] [--het-hi 0.8] [--hom-lo 0.8] [--in FILE|-] [--out FILE|-]
";

/// `og vcf csq-rank ARGS`: the exit code. 0 done, 1 a read or write error,
/// 2 usage.
pub fn cli(args: &[String]) -> u8 {
    let usage = |msg: &str| {
        eprint!("{USAGE}");
        eprintln!("og vcf csq-rank: error: {msg}");
        2
    };
    let mut keep = Keep::All;
    let mut floors = Floors::default();
    let (mut input, mut output) = ("-".to_owned(), "-".to_owned());
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == "-h" || a == "--help" {
            print!("{USAGE}");
            return 0;
        }
        let (key, inline) = match a.split_once('=') {
            Some((k, v)) if k.starts_with("--") => (k, Some(v.to_owned())),
            _ => (a.as_str(), None),
        };
        let known = [
            "--keep",
            "--rare-af",
            "--min-gq",
            "--min-dp",
            "--het-lo",
            "--het-hi",
            "--hom-lo",
            "--in",
            "--out",
        ];
        if !known.contains(&key) {
            return usage(&format!("unrecognized arguments: {a}"));
        }
        let Some(v) = inline.or_else(|| it.next().cloned()) else {
            return usage(&format!("argument {key}: expected one argument"));
        };
        match key {
            "--keep" => {
                keep = match v.as_str() {
                    "all" => Keep::All,
                    "noncommon" => Keep::NonCommon,
                    _ => {
                        return usage(&format!(
                            "argument --keep: invalid choice: '{v}' (choose from 'all', 'noncommon')"
                        ));
                    }
                }
            }
            "--in" => input = v,
            "--out" => output = v,
            _ => {
                let Some(f) = Floor::parse(&v) else {
                    return usage(&format!("argument {key}: not a number: '{v}'"));
                };
                match key {
                    "--rare-af" => floors.rare_af = f.value,
                    "--min-gq" => floors.min_gq = f,
                    "--min-dp" => floors.min_dp = f,
                    "--het-lo" => floors.het_lo = f,
                    "--het-hi" => floors.het_hi = f,
                    _ => floors.hom_lo = f,
                }
            }
        }
    }
    let reader = match og_io::open(&input) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("og vcf csq-rank: {input}: {e}");
            return 1;
        }
    };
    let mut ranker = Ranker::new(keep, floors);
    let done = if output == "-" {
        let out = io::BufWriter::with_capacity(1 << 20, io::stdout().lock());
        ranker.run(reader, out)
    } else {
        match og_io::AtomicFile::create(&output) {
            Ok(mut f) => ranker
                .run(reader, &mut f)
                .and_then(|()| f.commit().map_err(Error)),
            Err(e) => Err(Error(e)),
        }
    };
    match done {
        Ok(()) => {
            eprint!("{}", ranker.common_summary());
            0
        }
        Err(e) => {
            eprintln!("og vcf csq-rank: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Feature|CANONICAL|MANE_SELECT|MAX_AF\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    /// The seven records of the clinical MANE test (rust/crates/og-summary/tests/port_tests_summary.rs).
    const BODY: &str = "chr2\t100\t.\tC\tT\t50\tPASS\tCSQ=T|stop_gained|HIGH|TTN|ENST2|||0.0001,T|intron_variant|MODIFIER|TTN|ENST1|YES|NM_1|0.0001\tGT:GQ:DP:AD\t0/1:50:30:15,15
chr13\t200\t.\tA\tAT\t50\tPASS\tCSQ=AT|frameshift_variant|HIGH|BRCA2|ENST3|YES|NM_2|0.0001\tGT:GQ:DP:AD\t0/1:12:.:3,2
chr19\t300\t.\tG\tA\t50\tPASS\tCSQ=A|stop_gained|HIGH|LDLR|ENST4|YES|NM_3|0.0001\tGT:GQ:DP:AD\t1/1:11:17:12,5
chr11\t400\t.\tG\tA\t50\tPASS\tCSQ=A|stop_gained|HIGH|MYBPC3|ENST5|YES|NM_4|0.0001\tGT:GQ:DP:AD\t1/1:50:30:0,30
chr14\t500\t.\tCTTT\tC\t50\tPASS\tCSQ=-|frameshift_variant|HIGH|MYH7|ENST6|YES|NM_5|\tGT:GQ:DP:AD\t0/1:50:30:15,15
chr11\t600\t.\tC\tT\t50\tPASS\tCSQ=T|stop_gained|HIGH|KCNQ1|ENST7|YES|NM_6|0.3\tGT:GQ:DP:AD\t0/1:50:30:15,15
chr3\t700\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|MODERATE|SCN5A|ENST8|||0.0001,T|stop_gained|HIGH|SCN5A|ENST9|YES||0.0001\tGT:GQ:DP:AD\t0/1:50:30:15,15
";

    fn rank(keep: Keep, floors: Floors, vcf: &str) -> String {
        let mut out = Vec::new();
        Ranker::new(keep, floors)
            .run(vcf.as_bytes(), &mut out)
            .unwrap();
        String::from_utf8(out).unwrap()
    }

    /// The PGP_ tags of each record, by POS.
    fn tags(out: &str) -> Vec<(String, String)> {
        out.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let t: Vec<&str> = f[7].split(';').filter(|x| x.starts_with("PGP_")).collect();
                (f[1].to_owned(), t.join(";"))
            })
            .collect()
    }

    #[test]
    fn float_gq_uses_the_unrounded_floor_and_keeps_the_reading() {
        let mut ranker = Ranker::new(Keep::All, Floors::default());
        for gq in ["12", "12.5", "2.5e-05", "2.9999E+1", "0"] {
            let sample = format!("0/1:{gq}:40:20,20");
            assert_eq!(
                ranker.judge(b"GT:GQ:DP:AD", sample.as_bytes()),
                "weak",
                "{gq}"
            );
            assert_eq!(ranker.why, format!("GQ{gq}").as_bytes());
        }
        for gq in ["30", "30.0", "3e1", "30.5"] {
            assert_eq!(ranker.judge(b"GQ", gq.as_bytes()), "ok", "{gq}");
        }
        for gq in [
            ".", "", "-1", " 5", "5 ", "nan", "inf", "1e999", "1x", "12,4",
        ] {
            assert_eq!(ranker.judge(b"GQ", gq.as_bytes()), "unknown", "{gq}");
        }
        assert_eq!(ranker.judge(b"DP", b"1.5"), "unknown");
        ranker.floors.min_gq = Floor::parse("30.5").unwrap();
        assert_eq!(ranker.judge(b"GQ", b"30.49"), "weak");
        assert_eq!(ranker.judge(b"GQ", b"30.5"), "ok");
    }

    #[test]
    fn plus_clinical_competes_with_select_by_severity_with_select_winning_ties() {
        let header = HEAD.replace("MANE_SELECT", "MANE_SELECT|MANE_PLUS_CLINICAL");
        let select = "T|intron_variant|MODIFIER|SCN5A|ENST1|YES|NM_1||";
        for (term, impact, af) in [
            ("stop_gained", "HIGH", ""),
            ("missense_variant", "MODERATE", "0.001"),
        ] {
            let plus = format!("T|{term}|{impact}|SCN5A|ENST2|||NM_2|{af}");
            for csq in [format!("{select},{plus}"), format!("{plus},{select}")] {
                let vcf = format!("{header}chr3\t1\t.\tC\tT\t.\tPASS\tAF=1;CSQ={csq}\n");
                let out = rank(Keep::NonCommon, Floors::default(), &vcf);
                assert!(
                    out.contains(&format!("PGP_IMPACT={impact};PGP_CSQ={term}")),
                    "{out}"
                );
                assert!(
                    out.contains("PGP_TX=MANE_PLUS_CLINICAL;PGP_TX_ID=ENST2"),
                    "{out}"
                );
                assert_eq!(rank(Keep::NonCommon, Floors::default(), &out), out);
            }
        }
        let tied =
            "T|stop_gained|HIGH|SCN5A|ENST2|||NM_2|,T|stop_gained|HIGH|SCN5A|ENST1|YES|NM_1||";
        let out = rank(
            Keep::All,
            Floors::default(),
            &format!("{header}chr3\t1\t.\tC\tT\t.\tPASS\tCSQ={tied}\n"),
        );
        assert!(out.contains("PGP_TX=MANE;PGP_TX_ID=ENST1"), "{out}");
    }

    #[test]
    fn clinical_balance_uses_dosage_and_keeps_partial_calls_unverified() {
        let head = HEAD.replace("VCFv4.2", "VCFv4.4");
        let mut input = head;
        for (i, gt) in ["0/1", "/0|1", "1/.", ".|1"].iter().enumerate() {
            input.push_str(&format!(
                "chr17\t{}\t.\tC\tT\t50\tPASS\tCSQ=T|stop_gained|HIGH|BRCA1|ENST1|YES|NM_1|0.0001\tGT:GQ:DP:AD\t{gt}:60:30:29,1\n",
                i + 1,
            ));
        }
        let out = rank(Keep::All, Floors::default(), &input);
        let checks: Vec<_> = tags(&out).into_iter().map(|(_, tags)| tags).collect();
        assert_eq!(checks.len(), 4);
        assert!(
            checks[0].ends_with("PGP_CALL=weak;PGP_CALL_WHY=AB0.03"),
            "{out}"
        );
        assert_eq!(checks[0], checks[1]);
        for check in &checks[2..] {
            assert!(check.ends_with("PGP_CALL=unknown"), "{out}");
        }
        assert!(out.contains("\t/0|1:60:30:29,1\n"), "{out}");
        assert!(out.contains("\t1/.:60:30:29,1\n"), "{out}");
    }

    #[test]
    fn mane_then_canonical_frequency_and_call() {
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{BODY}"));
        let want = [
            (
                "100",
                "PGP_IMPACT=MODIFIER;PGP_CSQ=intron_variant;PGP_GENE=TTN;PGP_TX=MANE;PGP_FREQ=rare;PGP_CALL=ok",
            ),
            (
                "200",
                "PGP_IMPACT=HIGH;PGP_CSQ=frameshift_variant;PGP_GENE=BRCA2;PGP_TX=MANE;PGP_FREQ=rare;PGP_CALL=weak;PGP_CALL_WHY=GQ12",
            ),
            (
                "300",
                "PGP_IMPACT=HIGH;PGP_CSQ=stop_gained;PGP_GENE=LDLR;PGP_TX=MANE;PGP_FREQ=rare;PGP_CALL=weak;PGP_CALL_WHY=GQ11,AB0.29",
            ),
            (
                "400",
                "PGP_IMPACT=HIGH;PGP_CSQ=stop_gained;PGP_GENE=MYBPC3;PGP_TX=MANE;PGP_FREQ=rare;PGP_CALL=ok",
            ),
            (
                "500",
                "PGP_IMPACT=HIGH;PGP_CSQ=frameshift_variant;PGP_GENE=MYH7;PGP_TX=MANE;PGP_FREQ=unknown;PGP_CALL=ok",
            ),
            (
                "600",
                "PGP_IMPACT=HIGH;PGP_CSQ=stop_gained;PGP_GENE=KCNQ1;PGP_TX=MANE;PGP_FREQ=common;PGP_CALL=ok",
            ),
            (
                "700",
                "PGP_IMPACT=HIGH;PGP_CSQ=stop_gained;PGP_GENE=SCN5A;PGP_TX=CANONICAL;PGP_FREQ=rare;PGP_CALL=ok",
            ),
        ];
        let got = tags(&out);
        let got: Vec<(&str, &str)> = got.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
        assert_eq!(got, want);
        assert!(out.contains("##PGP_CALL_FLOOR=GQ=30,DP=10,HET_AB=0.2-0.8,HOM_AB=0.8\n#CHROM\t"));
        assert_eq!(out.matches("##INFO=<ID=PGP_").count(), 7);
        // The rest of a record is untouched.
        assert!(out.contains("\tGT:GQ:DP:AD\t0/1:12:.:3,2\n"));
    }

    #[test]
    fn a_high_impact_gene_beats_a_neighbouring_mane_entry() {
        let body = "chr13\t200\t.\tA\tT\t50\tPASS\tCSQ=T|upstream_gene_variant|MODIFIER|NEIGHBOUR|ENST0||NM_N|0.0001,T|frameshift_variant|HIGH|BRCA2|ENST1|||0.0001\tGT:GQ:DP\t0/1:50:30\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{body}"));
        assert!(
            out.contains("PGP_IMPACT=HIGH;PGP_CSQ=frameshift_variant;PGP_GENE=BRCA2;PGP_TX=ANY"),
            "{out}"
        );
    }

    #[test]
    fn noncoding_plus_does_not_hide_a_canonical_coding_change() {
        let header = HEAD.replace("MANE_SELECT", "MANE_SELECT|MANE_PLUS_CLINICAL");
        let csq =
            "T|intron_variant|MODIFIER|LMNA|ENST0|||NM_1|,T|stop_gained|HIGH|LMNA|ENST1|YES|||";
        let out = rank(
            Keep::All,
            Floors::default(),
            &format!("{header}chr1\t1\t.\tC\tT\t.\tPASS\tCSQ={csq}\n"),
        );
        assert!(out.contains("PGP_TX=CANONICAL;PGP_TX_ID=ENST1"), "{out}");
    }

    #[test]
    fn noncommon_stops_at_first_population_witness_and_ignores_info_af() {
        for field in ["MAX_AF", "gnomADe_AF", "gnomADg_AF"] {
            let header = HEAD.replace("MAX_AF", field);
            let data = "chr1\t1\t.\tC\tT\t50\tPASS\tAF=1;CSQ=T||HIGH|A||||.001,T||LOW|A||||.001&.01,T||LOW|A||||.05\n\
                        chr1\t2\t.\tC\tT\t50\tPASS\tAF=1;CSQ=T||HIGH|A||||.001\n";
            let mut ranker = Ranker::new(Keep::NonCommon, Floors::default());
            let mut out = Vec::new();
            let input = format!("{header}{data}");
            ranker.run(input.as_bytes(), &mut out).unwrap();
            let got = tags(&String::from_utf8(out).unwrap());
            let all = tags(&rank(Keep::All, Floors::default(), &input));
            assert_eq!(got, all[1..]);
            assert_eq!(ranker.scanned_entries, 3, "{field}");
            let summary = ranker.common_summary();
            assert!(
                summary.contains(&format!("excluded 1 at first {field} >= 0.01")),
                "{field}: {summary}"
            );
        }
    }

    #[test]
    fn fallback_drop_logs_only_the_first_decisive_field_per_record() {
        let header = HEAD.replace("MAX_AF", "gnomADg_AF|gnomADe_AF");
        let data = "chr1\t1\t.\tC\tT\t50\tPASS\tCSQ=T||HIGH|A||||.05|.02\n\
                    chr1\t2\t.\tC\tT\t50\tPASS\tCSQ=T||HIGH|A||||.001&.03|.001\n";
        for keep in [Keep::NonCommon, Keep::All] {
            let mut ranker = Ranker::new(keep, Floors::default());
            ranker
                .run(format!("{header}{data}").as_bytes(), &mut Vec::new())
                .unwrap();
            let summary = ranker.common_summary();
            if keep == Keep::All {
                assert!(summary.is_empty());
            } else {
                assert_eq!(summary.lines().count(), 2);
                assert!(summary.contains("excluded 1 at first gnomADe_AF"));
                assert!(summary.contains("excluded 1 at first gnomADg_AF"));
                assert!(!summary.contains("MAX_AF_POPS"));
            }
        }
    }

    #[test]
    fn dropped_common_preserves_populations_source_and_trigger_even_on_a_tie() {
        let header = HEAD.replace("MAX_AF", "MAX_AF|MAX_AF_POPS|gnomADe_AF|MAX_AF_AN");
        let data = "chr1\t1\t.\tC\tT\t50\tPASS\tCSQ=T||HIGH|A||||.01|gnomADe_FIN&gnomADe_ASJ|.0001|80\n\
                    chr1\t2\t.\tC\tT\t50\tPASS\tCSQ=T||HIGH|A||||||.5|\n";
        let mut ranker = Ranker::new(Keep::NonCommon, Floors::default());
        let mut out = Vec::new();
        ranker
            .run(format!("{header}{data}").as_bytes(), &mut out)
            .unwrap();
        let got = tags(&String::from_utf8(out).unwrap());
        assert_eq!(got.len(), 1);
        assert!(got[0].1.contains("PGP_FREQ=unknown"));
        let summary = ranker.common_summary();
        for word in ["gnomADe_FIN&gnomADe_ASJ", "MAX_AF", "0.01", "80"] {
            assert!(summary.contains(word), "{summary}");
        }
    }

    #[test]
    fn noncommon_drops_only_the_common_record() {
        let out = rank(Keep::NonCommon, Floors::default(), &format!("{HEAD}{BODY}"));
        let pos: Vec<String> = tags(&out).into_iter().map(|(p, _)| p).collect();
        assert_eq!(pos, ["100", "200", "300", "400", "500", "700"]);
    }

    #[test]
    fn a_second_pass_changes_nothing() {
        let once = rank(Keep::All, Floors::default(), &format!("{HEAD}{BODY}"));
        assert_eq!(rank(Keep::All, Floors::default(), &once), once);
    }

    #[test]
    fn floors_are_echoed_as_given_and_applied() {
        let f = |t: &str| Floor::parse(t).unwrap();
        let floors = Floors {
            rare_af: 0.5,
            min_gq: f("0"),
            min_dp: f("0"),
            het_lo: f("0"),
            het_hi: f("1.0"),
            hom_lo: f("0"),
        };
        let out = rank(Keep::NonCommon, floors, &format!("{HEAD}{BODY}"));
        assert!(out.contains("##PGP_CALL_FLOOR=GQ=0,DP=0,HET_AB=0-1.0,HOM_AB=0\n"));
        assert!(!out.contains("PGP_CALL=weak"));
        assert!(out.contains("PGP_GENE=KCNQ1;PGP_TX=MANE;PGP_FREQ=rare"));
    }

    #[test]
    fn the_first_of_equally_severe_entries_wins() {
        let rec = "chr1\t1\t.\tA\tG\t50\tPASS\tCSQ=G|missense_variant|HIGH|FIRST|E1|YES||,G|stop_gained|HIGH|SECOND|E2|YES||\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{rec}"));
        assert!(out.contains("PGP_CSQ=missense_variant;PGP_GENE=FIRST;PGP_TX=CANONICAL;PGP_FREQ=unknown;PGP_CALL=unknown\n"), "{out}");
    }

    #[test]
    fn a_neighbouring_genes_mane_flank_does_not_hide_a_call_in_a_gene_without_mane() {
        // NEAR has a MANE Select transcript 2 kb away (VEP's upstream /
        // downstream window is 5 kb); FAR has none, only a canonical one.
        let rec = "chr1\t1\t.\tC\tT\t50\tPASS\tCSQ=T|downstream_gene_variant|MODIFIER|NEAR|E1|YES|NM_1|0.0001,T|stop_gained|HIGH|FAR|E2|YES||0.0001\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{rec}"));
        assert!(
            out.contains(
                "PGP_IMPACT=HIGH;PGP_CSQ=stop_gained;PGP_GENE=FAR;PGP_TX=CANONICAL;PGP_FREQ=rare"
            ),
            "{out}"
        );
    }

    #[test]
    fn a_host_genes_mane_intron_entry_does_not_hide_a_nested_gene() {
        // NESTED lies in an intron of HOST and has no MANE Select transcript.
        // Genes are told apart by their `Gene` id.
        let head = HEAD.replace("|SYMBOL|", "|SYMBOL|Gene|");
        let rec = "chr1\t1\t.\tCA\tC\t50\tPASS\tCSQ=-|intron_variant|MODIFIER|HOST|G1|E1|YES|NM_1|,-|frameshift_variant|HIGH|NESTED|G2|E2|YES||\n";
        let out = rank(Keep::All, Floors::default(), &format!("{head}{rec}"));
        assert!(
            out.contains("PGP_IMPACT=HIGH;PGP_CSQ=frameshift_variant;PGP_GENE=NESTED;PGP_TX=CANONICAL;PGP_FREQ=unknown"),
            "{out}"
        );
    }

    #[test]
    fn an_entry_without_a_gene_does_not_outrank_a_gene() {
        let rec = "chr1\t1\t.\tCAT\tC\t50\tPASS\tCSQ=-|regulatory_region_ablation|MODERATE||R1|||,-|intron_variant|MODIFIER|HOST|E1|YES|NM_1|\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{rec}"));
        assert!(
            out.contains("PGP_IMPACT=MODIFIER;PGP_CSQ=intron_variant;PGP_GENE=HOST;PGP_TX=MANE;"),
            "{out}"
        );
        let rec =
            "chr1\t1\t.\tCAT\tC\t50\tPASS\tCSQ=-|regulatory_region_ablation|MODERATE||R1|||\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{rec}"));
        assert!(
            out.contains(
                "PGP_IMPACT=MODERATE;PGP_CSQ=regulatory_region_ablation;PGP_GENE=.;PGP_TX=ANY;"
            ),
            "{out}"
        );
    }

    #[test]
    fn across_genes_a_tie_keeps_the_mane_pick_and_then_the_first_entry() {
        // Same severity: the MANE gene's entry wins over a canonical-only
        // gene's, as before; two MANE genes keep the first entry.
        let rec = "chr1\t1\t.\tA\tG\t50\tPASS\tCSQ=G|missense_variant|MODERATE|CANON|E1|YES||,G|missense_variant|MODERATE|MANE1|E2|YES|NM_1|,G|missense_variant|MODERATE|MANE2|E3|YES|NM_2|\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{rec}"));
        assert!(out.contains("PGP_GENE=MANE1;PGP_TX=MANE;"), "{out}");
    }

    #[test]
    fn short_lines_and_odd_info() {
        // No CSQ, `.` INFO, fewer than 8 columns, an empty line.
        let body = "chr1\t1\t.\tA\tG\t50\tPASS\t.\nchr1\t2\nx\n\n";
        let out = rank(Keep::All, Floors::default(), &format!("{HEAD}{body}"));
        let tail =
            "PGP_IMPACT=NONE;PGP_CSQ=.;PGP_GENE=.;PGP_TX=NONE;PGP_FREQ=unknown;PGP_CALL=unknown";
        let records: Vec<&str> = out.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(
            records,
            [
                format!("chr1\t1\t.\tA\tG\t50\tPASS\t{tail}"),
                format!("chr1\t2\t\t\t\t\t\t{tail}"),
                format!("x\t\t\t\t\t\t\t{tail}"),
                format!("\t\t\t\t\t\t\t{tail}"),
            ]
        );
    }

    #[test]
    fn frequencies_and_floors_parse_strictly() {
        for (s, ok) in [
            ("0.5", true),
            (".5", true),
            ("1e-3", true),
            ("1E+2", true),
            ("5", true),
            ("5.", false),
            ("-0.1", false),
            ("nan", false),
            ("inf", false),
            ("", false),
            ("1e", false),
            (" 1", false),
        ] {
            assert_eq!(is_frequency(s.as_bytes()), ok, "{s:?}");
        }
        for (s, ok) in [
            ("30", true),
            ("0.2", true),
            ("5.", true),
            (".5", true),
            ("+1", true),
            ("1e2", true),
            ("abc", false),
            ("", false),
            ("nan", false),
            ("inf", false),
            ("1e999", false),
            ("1.2.3", false),
            ("0x10", false),
        ] {
            assert_eq!(Floor::parse(s).is_some(), ok, "{s:?}");
        }
    }

    #[test]
    fn compound_het_1_2_with_low_alt_balance_is_weak() {
        let vcf = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
chr1\t100\t.\tA\tC,G\t50\tPASS\t.\tGT:DP:GQ:AD\t1/2:100:40:90,5,5\n\
chr1\t200\t.\tA\tC,G\t50\tPASS\t.\tGT:DP:GQ:AD\t1/2:100:40:2,48,50\n";
        let mut out = Vec::new();
        Ranker::new(Keep::All, Floors::default())
            .run(vcf.as_bytes(), &mut out)
            .unwrap();
        let text = String::from_utf8(out).unwrap();
        let recs: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(recs.len(), 2);
        assert!(
            recs[0].contains("PGP_CALL=weak") && recs[0].contains("PGP_CALL_WHY=AB0.10"),
            "low alt-balance 1/2 must be weak: {}",
            recs[0]
        );
        assert!(
            recs[1].contains("PGP_CALL=ok"),
            "high alt-balance 1/2 must be ok: {}",
            recs[1]
        );
    }

    #[test]
    fn haploid_alt_call_needs_the_homozygous_alt_balance() {
        let vcf = "##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
chrX\t100\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP:AD\t1:60:30:24,6\n\
chrX\t200\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP:AD\t|1:60:30:2,28\n\
chrX\t300\t.\tA\tC\t50\tPASS\t.\tGT:GQ:DP:AD\t0:60:30:28,2\n";
        let mut out = Vec::new();
        Ranker::new(Keep::All, Floors::default())
            .run(vcf.as_bytes(), &mut out)
            .unwrap();
        let text = String::from_utf8(out).unwrap();
        let recs: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(recs.len(), 3);
        assert!(
            recs[0].contains("PGP_CALL=weak") && recs[0].contains("PGP_CALL_WHY=AB0.20"),
            "a haploid alt call on 20% alt reads must be weak: {}",
            recs[0]
        );
        assert!(
            recs[1].contains("PGP_CALL=ok"),
            "a haploid alt call on 93% alt reads must be ok: {}",
            recs[1]
        );
        assert!(
            recs[2].contains("PGP_CALL=ok"),
            "a haploid reference call is not balance-checked: {}",
            recs[2]
        );
    }

    #[test]
    fn crlf_vcf_preserves_last_format_field_in_rank() {
        let vcf = "##fileformat=VCFv4.2\r\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\r\n\
chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:4\r\n";
        let mut out = Vec::new();
        Ranker::new(Keep::All, Floors::default())
            .run(vcf.as_bytes(), &mut out)
            .unwrap();
        let text = String::from_utf8(out).unwrap();
        let rec = text.lines().find(|l| !l.starts_with('#')).unwrap();
        assert!(
            rec.contains("PGP_CALL=weak") && rec.contains("PGP_CALL_WHY=DP4"),
            "CRLF trailing DP must be parsed: {rec}"
        );
    }
}
