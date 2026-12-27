//! `og sv add-callers` and `og sv postfilter`: step 05's structural
//! variants on their way into AnnotSV and the checks a class 4 or 5 call
//! needs after it (port of `bin/cnvpytor_to_vcf.py` and
//! `bin/annotsv_postfilter.py`); `og sv survivor-prep` and `og sv
//! consensus-check`: step 22's SURVIVOR merge.
//!
//! - [`add_callers`]: the base VCF (Manta's calls) again, plus the Delly
//!   and CNVpytor deletions and duplications no call already in it covers.
//! - [`postfilter`]: AnnotSV's class 4 and 5 rows with their caller, the
//!   exon-edge, population and depth checks, and the region rules.
//! - [`survivor_prep`]: one caller's calls made ready for SURVIVOR's merge.
//! - [`consensus_check`]: SURVIVOR's clusters checked against the VCFs
//!   passed to the merge.
//!
//! This module holds the rules they share. Other crates use some of them:
//! step 39's couple screen (`og couple screen`) applies the read-depth rule
//! for a long Delly call ([`depth_contradicts`]) and whether a record is a
//! call the sample carries ([`sample_call_holds`]); `og summary collect`
//! uses GRCh38's masked bands ([`MASKED_BANDS`], [`masked_overlap`]) and
//! CNVpytor's exclusion rule ([`cnvpytor_exclusion`]).

pub mod add_callers;
pub mod consensus_check;
pub mod pangenie_biallelic;
pub mod postfilter;
pub mod survivor_prep;

use std::collections::{BTreeMap, HashMap};

/// A Delly DEL or DUP longer than this many bp needs its read depth to
/// agree: its FORMAT RDCN (Delly's read-depth copy number) must be below
/// (DEL) or above (DUP) the copies a normal region has. 1,000 bp is
/// Delly's own line between small and large SVs in its read counts
/// (`src/delly.h`, `indelsize`); short-read Delly can mark PASS a long SV
/// whose RDCN shows no change, and a short one rests on split reads alone.
pub const DEPTH_MIN_SIZE: i64 = 1000;

/// The type of a call, as the rules read it: `DUP:TANDEM` is a DUP.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SvKind {
    Del,
    Dup,
    Other,
}

impl SvKind {
    /// The symbolic ALT the type writes (`<DEL>`, `<DUP>`).
    pub fn alt(self) -> &'static str {
        match self {
            SvKind::Del => "<DEL>",
            SvKind::Dup => "<DUP>",
            SvKind::Other => ".",
        }
    }
}

/// The sample's sex, which sets the normal copies on chrX and chrY.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
    /// Not given: 1 and 2 copies both count as normal on chrX and chrY
    /// outside the PARs.
    Unknown,
}

impl Sex {
    /// `male`, `female` or `` (not given); anything else is `None`.
    pub fn parse(s: &str) -> Option<Sex> {
        match s {
            "male" => Some(Sex::Male),
            "female" => Some(Sex::Female),
            "" => Some(Sex::Unknown),
            _ => None,
        }
    }
}

/// Delly's read-depth copy number of a call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rdcn {
    /// The record has no RDCN field (not Delly 2.x): never held against
    /// the call.
    Absent,
    /// The field is there but says nothing: `.`, empty, negative (no reads
    /// in the flanks) or not a whole number of copies.
    NoEvidence,
    /// A whole number of copies.
    Copies(u64),
}

impl Rdcn {
    /// RDCN of a Delly record's first sample: `keys` are FORMAT's, `vals`
    /// the sample's. The first `RDCN` key counts, and a value the sample
    /// column does not reach is `.`.
    pub fn from_format(keys: &[&str], vals: &[&str]) -> Rdcn {
        let Some(i) = keys.iter().position(|&k| k == "RDCN") else {
            return Rdcn::Absent;
        };
        let cn = vals.get(i).copied().unwrap_or(".");
        if cn.is_empty() || !cn.bytes().all(|b| b.is_ascii_digit()) {
            return Rdcn::NoEvidence;
        }
        // Digits only: a value past u64 is more copies than any normal.
        Rdcn::Copies(cn.parse().unwrap_or(u64::MAX))
    }

    /// RDCN read as a number (an AnnotSV cell): a finite whole number of
    /// zero or more is copies, any other number no evidence.
    pub fn from_number(v: f64) -> Rdcn {
        if v.is_finite() && v >= 0.0 && v.fract() == 0.0 {
            // `as` saturates: 1e300 copies is u64::MAX copies.
            Rdcn::Copies(v as u64)
        } else {
            Rdcn::NoEvidence
        }
    }
}

/// The ID and length of a VCF header's `##contig=<ID=..,length=..>` line;
/// `None` for any other line or a contig with no usable length. Values in
/// double quotes may hold commas and `=`, so the fields are split outside
/// quotes only.
pub fn contig_length(line: &str) -> Option<(&str, i64)> {
    let body = line
        .trim_end_matches(['\r', '\n'])
        .strip_prefix("##contig=<")?
        .strip_suffix('>')?;
    let mut id = None;
    let mut length = None;
    let (mut from, mut quoted, mut escaped) = (0, false, false);
    for (i, b) in body.bytes().chain([b',']).enumerate() {
        match b {
            _ if escaped => escaped = false,
            b'\\' if quoted => escaped = true,
            b'"' => quoted = !quoted,
            b',' if !quoted => {
                match body[from..i].split_once('=') {
                    Some(("ID", v)) => id = Some(v),
                    Some(("length", v)) => length = v.parse::<i64>().ok(),
                    _ => {}
                }
                from = i + 1;
            }
            _ => {}
        }
    }
    let (id, length) = (id?, length?);
    (!id.is_empty() && length > 0).then_some((id, length))
}

/// The length of each contig in a VCF header's `##contig` lines
/// ([`contig_length`]). A contig with no usable length is left out.
pub fn contig_lengths<'a>(header: impl IntoIterator<Item = &'a str>) -> HashMap<String, i64> {
    header
        .into_iter()
        .filter_map(contig_length)
        .map(|(id, len)| (id.to_owned(), len))
        .collect()
}

impl Rdcn {
    /// RDCN of one sample of a Delly record, corrected for control regions
    /// that the end of the chromosome cut short or windows that hold
    /// read-free reference sequence (gaps and centromere models).
    ///
    /// Short-read Delly (2.8.2, `src/coverage.h` `annotateCoverage` and
    /// `src/modvcf.h` where `RDCN` is written) counts the call, `RC`, and a
    /// control region on each side, `RCL` and `RCR`, each as long as half
    /// the call and clipped at the contig ends. The counts are fragment
    /// midpoints for a long call and bases for a short one, so they scale
    /// with length either way, and Delly requires MAPQ >= 5 so almost no
    /// reads are counted in N gaps or centromere models. It writes
    /// `RDCN = round(ploidy * RC / (RCL + RCR))`, which takes the two
    /// controls to carry as many read-bearing bases as the call together.
    /// When a contig end clips a control or a gap/centromere sits in a
    /// control, the ratio reads high: in HG002, six duplications of 40 to
    /// 223 Mb read as RDCN 3 to 16 from copy-neutral depth, and a real long
    /// deletion near a contig end can read above 1. Conversely, a gap inside
    /// a call lowers the ratio and can turn a copy-neutral region into a
    /// false deletion once raw lengths are divided out.
    ///
    /// This divides by the read-bearing length of each window
    /// (`len - read_free`) instead of raw length, from `chrom`, `chrom_len`
    /// and the record's own `RC`, `RCL` and `RCR`, using the windows as
    /// Delly cuts them from `POS` (its `svStart`) and `END` without `CIPOS`
    /// or `CIEND` shifts. It runs whenever the controls are clipped or any
    /// of the three windows overlaps [`READ_FREE_REGIONS`]; otherwise it
    /// returns [`Rdcn::from_format`]'s value unchanged. If the call has no
    /// read-bearing bases, or as a rule of thumb when the read-bearing
    /// controls are under 10% of the read-bearing call (too little flanking
    /// sequence to trust the ratio against unmasked repeats), it returns
    /// [`Rdcn::NoEvidence`], but only for counts that reproduce the written
    /// RDCN. Off chrX and
    /// chrY, Delly's ploidy is always 2, so only ploidy 2 is checked; on
    /// chrX and chrY both 1 and 2 are checked and disagreement keeps
    /// Delly's value. Where `chrom_len` or a count is missing, or the counts
    /// do not reproduce the RDCN Delly wrote, the result is
    /// [`Rdcn::from_format`]'s. `start` and `end` are the call's POS and
    /// END.
    pub fn from_format_corrected(
        keys: &[&str],
        vals: &[&str],
        chrom: &str,
        start: i64,
        end: i64,
        chrom_len: Option<i64>,
    ) -> Rdcn {
        let base = Rdcn::from_format(keys, vals);
        let (Rdcn::Copies(written), Some(chrom_len)) = (base, chrom_len) else {
            return base;
        };
        let count = |key: &str| -> Option<f64> {
            let i = keys.iter().position(|&k| k == key)?;
            let v = vals.get(i)?;
            if v.is_empty() || !v.bytes().all(|b| b.is_ascii_digit()) {
                return None;
            }
            v.parse::<u64>().ok().map(|n| n as f64)
        };
        let (Some(rc), Some(left_rc), Some(right_rc)) = (count("RC"), count("RCL"), count("RCR"))
        else {
            return base;
        };
        // Checked before any arithmetic, so no coordinate can overflow.
        if start < 0 || end <= start || end > chrom_len || left_rc + right_rc <= 0.0 {
            return base;
        }
        let len = end - start;
        // The controls as Delly cuts them: half the call's length (a whole
        // number of bases) to the left of POS and to the right of END.
        let half = len / 2;
        let left = start.min(half);
        let right = (chrom_len - end).min(half);
        let left_rf = read_free_overlap(chrom, start - left, start);
        let call_rf = read_free_overlap(chrom, start, end);
        let right_rf = read_free_overlap(chrom, end, end + right);
        let clipped = left + right < 2 * half;
        let overlaps_mask = left_rf > 0 || call_rf > 0 || right_rf > 0;
        if !clipped && !overlaps_mask {
            return base;
        }
        let ratio = rc / (left_rc + right_rc);
        let sex_chrom = chrom_key(chrom).eq_ignore_ascii_case("X") || is_y(chrom);
        let ploidies: &[f64] = if sex_chrom { &[1.0, 2.0] } else { &[2.0] };
        // Counts that do not reproduce the written RDCN keep it, even when
        // the flanks are too short to correct it.
        if !ploidies
            .iter()
            .any(|&ploidy| (ploidy * ratio).round() == written as f64)
        {
            return base;
        }
        let bearing_call = len - call_rf;
        let bearing_controls = (left - left_rf) + (right - right_rf);
        if bearing_call <= 0
            || bearing_controls <= 0
            || i128::from(bearing_controls) * 10 < i128::from(bearing_call)
        {
            return Rdcn::NoEvidence;
        }
        let scale = bearing_controls as f64 / bearing_call as f64;
        let mut corrected: Option<u64> = None;
        for &ploidy in ploidies {
            let raw = ploidy * ratio;
            if raw.round() != written as f64 {
                continue;
            }
            let copies = (raw * scale).round() as u64;
            match corrected {
                None => corrected = Some(copies),
                Some(c) if c == copies => {}
                Some(_) => return base,
            }
        }
        corrected.map_or(base, Rdcn::Copies)
    }
}

/// Whether a Delly DEL or DUP of `len` bp has a read depth that does not
/// show the change: not below the normal copies for a DEL, not above them
/// for a DUP. The normal is 1 on a male's chrX or chrY when both breakpoints
/// are outside the PARs and 2 elsewhere. With no sex, either 1 or 2 is
/// plausible if both breakpoints are outside the PARs. An RDCN cannot
/// support a chrY call with a female sex declaration. A call of
/// [`DEPTH_MIN_SIZE`] bp or less, or with no RDCN field, is never
/// contradicted. [`Rdcn::NoEvidence`] always contradicts a longer call.
pub fn depth_contradicts(
    kind: SvKind,
    chrom: &str,
    len: i64,
    rdcn: Rdcn,
    sex: Sex,
    in_par: bool,
) -> bool {
    if len <= DEPTH_MIN_SIZE {
        return false;
    }
    let cn = match rdcn {
        Rdcn::Absent => return false,
        Rdcn::NoEvidence => return true,
        Rdcn::Copies(n) => n,
    };
    if is_y(chrom) && sex == Sex::Female {
        return true;
    }
    let sex_chrom = (chrom_key(chrom).eq_ignore_ascii_case("X") || is_y(chrom)) && !in_par;
    let (low, high) = match (sex_chrom, sex) {
        (true, Sex::Male) => (1, 1),
        (true, Sex::Unknown) => (1, 2),
        _ => (2, 2),
    };
    if kind == SvKind::Del {
        cn >= high
    } else {
        cn <= low
    }
}

/// Whether either DEL/DUP breakpoint uses PAR ploidy in Delly 2.8.
///
/// Delly selects the larger endpoint ploidy. Its VCF writer emits its
/// internal breakpoint offsets directly as POS and END for these SVs.
/// PAR membership takes a 1-based base position, hence one is added.
pub fn delly_par(chrom: &str, pos: i64, end: i64, contains: impl Fn(&str, i64) -> bool) -> bool {
    let key = chrom_key(chrom);
    let canonical = if key.eq_ignore_ascii_case("X") {
        "chrX"
    } else if key.eq_ignore_ascii_case("Y") {
        "chrY"
    } else {
        return false;
    };
    contains(canonical, pos.saturating_add(1)) || contains(canonical, end.saturating_add(1))
}

/// Whether this is a chrY alias.
pub fn is_y(chrom: &str) -> bool {
    chrom_key(chrom).eq_ignore_ascii_case("Y")
}

/// The GT of a record's first sample (`./.` when there is none).
pub(crate) fn first_gt<'a>(fields: &[&'a str]) -> &'a str {
    if fields.len() < 10 {
        return "./.";
    }
    let Some(i) = fields[8].split(':').position(|k| k == "GT") else {
        return "./.";
    };
    match fields[9].split(':').nth(i) {
        Some(v) if !v.is_empty() => v,
        _ => "./.",
    }
}

/// Whether a record has FILTER `PASS` or `.` and its first sample
/// has a called alternate allele and no failing FT. Sites-only records
/// (`n_samples` 0) have no sample filter or genotype to check.
pub(crate) fn call_holds(fields: &[&str], n_samples: usize) -> bool {
    if !matches!(fields.get(6).copied(), Some("PASS" | ".")) {
        return false;
    }
    if n_samples == 0 {
        return true;
    }
    let ft = fields
        .get(8)
        .and_then(|fmt| fmt.split(':').position(|k| k == "FT"))
        .and_then(|i| fields.get(9)?.split(':').nth(i));
    sample_call_holds(first_gt(fields), ft.unwrap_or_default())
}

/// A called ALT and no failing sample filter.
pub fn sample_call_holds(gt: &str, ft: &str) -> bool {
    matches!(ft, "" | "." | "PASS")
        && gt.split(['/', '|']).any(|allele| {
            allele.bytes().all(|b| b.is_ascii_digit()) && allele.bytes().any(|b| b != b'0')
        })
}

/// Calls by contig and type, for the reciprocal-overlap check: each group
/// keeps its calls sorted by start, with the longest call's length, so a
/// query looks only at the calls that can reach it.
#[derive(Debug, Default)]
pub(crate) struct OverlapIndex {
    groups: HashMap<(String, SvKind), Group>,
}

#[derive(Debug, Default)]
struct Group {
    /// start -> (end, ID) of each call.
    by_start: BTreeMap<i64, Vec<(i64, String)>>,
    max_len: i64,
}

impl OverlapIndex {
    /// Adds the call `start..end` with its record ID.
    pub fn add(&mut self, chrom: &str, kind: SvKind, start: i64, end: i64, id: &str) {
        let g = self.groups.entry((chrom.to_owned(), kind)).or_default();
        g.by_start
            .entry(start)
            .or_default()
            .push((end, id.to_owned()));
        g.max_len = g.max_len.max(end - start);
    }

    /// Whether a call of the same type on the same contig overlaps
    /// `start..end` by at least `frac` of the longer of the two.
    #[cfg(test)]
    pub fn covers(&self, chrom: &str, kind: SvKind, start: i64, end: i64, frac: f64) -> bool {
        !self.covering(chrom, kind, start, end, frac).is_empty()
    }

    /// The calls of the same type on the same contig that overlap
    /// `start..end` by at least `frac` of the longer of the two:
    /// (start, end, ID) each, by start.
    pub fn covering(
        &self,
        chrom: &str,
        kind: SvKind,
        start: i64,
        end: i64,
        frac: f64,
    ) -> Vec<(i64, i64, &str)> {
        let Some(g) = self.groups.get(&(chrom.to_owned(), kind)) else {
            return Vec::new();
        };
        let len = (end - start).max(1);
        let lo = start - g.max_len;
        if lo >= end {
            return Vec::new();
        }
        g.by_start
            .range(lo..end)
            .flat_map(|(&s, ends)| {
                ends.iter().filter_map(move |(e, id)| {
                    let overlap = (*e).min(end) - s.max(start);
                    (overlap > 0 && overlap as f64 >= frac * (e - s).max(len) as f64).then_some((
                        s,
                        *e,
                        id.as_str(),
                    ))
                })
            })
            .collect()
    }
}

/// A chromosome name without `chr` (any case): AnnotSV writes them so,
/// step 22 with it.
pub fn chrom_key(c: &str) -> &str {
    match c.get(..3) {
        Some(p) if p.eq_ignore_ascii_case("chr") => &c[3..],
        _ => c,
    }
}

/// The value of the first `key=value` item of a `;`-separated INFO, or
/// `""` (also for a flag).
pub fn info_value<'a>(info: &'a str, key: &str) -> &'a str {
    info.split(';')
        .find_map(|kv| {
            let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
            (k == key).then_some(v)
        })
        .unwrap_or("")
}

/// GRCh38's centromeres and heterochromatin: the acen, gvar and stalk rows
/// of UCSC's cytoBand.hg38.txt (the file setup.sh installs as
/// reference/cytoBand.hg38.txt), neighbouring rows merged, as (chrom,
/// 0-based start, exclusive end). Reads there map badly, so a run of
/// homozygosity or a copy number call over them is mostly an artefact.
/// Regenerate with
///   gzip -cd cytoBand.txt.gz | awk '$1 ~ /^chr([0-9]+|X|Y)$/ && $5 ~ /^(acen|gvar|stalk)$/' \
///     | sort -k1,1V -k2,2n | awk '{ if ($1 == c && $2 == e) e = $3; else { if (c != "") printf "%s:%d-%d ", c, s, e;
///       c = $1; s = $2; e = $3 } } END { print c ":" s "-" e }'
pub const MASKED_BANDS: [(&str, i128, i128); 25] = [
    ("chr1", 121_700_000, 143_200_000),
    ("chr2", 91_800_000, 96_000_000),
    ("chr3", 87_800_000, 98_600_000),
    ("chr4", 48_200_000, 51_800_000),
    ("chr5", 46_100_000, 51_400_000),
    ("chr6", 58_500_000, 62_600_000),
    ("chr7", 58_100_000, 62_100_000),
    ("chr8", 43_200_000, 47_200_000),
    ("chr9", 42_200_000, 61_500_000),
    ("chr10", 38_000_000, 41_600_000),
    ("chr11", 51_000_000, 55_800_000),
    ("chr12", 33_200_000, 37_800_000),
    ("chr13", 0, 18_900_000),
    ("chr14", 0, 18_200_000),
    ("chr15", 0, 20_500_000),
    ("chr16", 35_300_000, 47_000_000),
    ("chr17", 22_700_000, 27_400_000),
    ("chr18", 15_400_000, 21_500_000),
    ("chr19", 19_900_000, 31_900_000),
    ("chr20", 25_700_000, 30_400_000),
    ("chr21", 0, 13_000_000),
    ("chr22", 0, 17_400_000),
    ("chrX", 58_100_000, 63_800_000),
    ("chrY", 10_300_000, 10_600_000),
    ("chrY", 26_600_000, 57_227_415),
];

/// GRCh38's read-free regions of at least 100 kb on chr1-22, chrX and chrY:
/// UCSC hg38 `gap.txt.gz` and `centromeres.txt.gz`, plus the two chrY PARs
/// hard-masked with N in NCBI's GRCh38 no-ALT analysis set (not listed in
/// UCSC's gap table), merged as (chrom, 0-based start, exclusive end) (69
/// rows, 204,975,853 bp). Delly requires MAPQ >= 5 on both reads of a pair,
/// so it counts almost no reads in N gaps, centromere models or the N-masked
/// chrY PARs; [`Rdcn::from_format_corrected`] subtracts these spans from
/// each window's length.
///
/// Sources (retrieved 2026-12-11):
/// - `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz`
///   (sha256 `c466135bf8553f007960b3bd7d747343d014143a0415c127d1452bbe484bf1c1`)
/// - `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/centromeres.txt.gz`
///   (sha256 `013c8d165402908f7c9e6de7860534fad2c85ac75e9dd2127166a23b06cac3bd`)
/// - `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/unmasked_cognates_of_masked_CEN_PAR.txt`
///   (sha256 `376130b575dd1a585381ec786ceb9813d15c8111e756f05f0b81e207412a7492`;
///   chrY PAR1 and PAR2, hard-masked with N in the analysis set as described
///   in `README_analysis_sets.txt`)
///
/// Regenerate with:
///   ( gzip -cd gap.txt.gz centromeres.txt.gz \
///       | awk -F'\t' '$2 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ { print $2, $3, $4 }'; \
///     awk -F'\t' '$2 == "chrY" && $6 ~ /^PAR#/ { print $2, $3 - 1, $4 }' \
///       unmasked_cognates_of_masked_CEN_PAR.txt ) \
///     | sort -k1,1V -k2,2n \
///     | awk '{ if ($1 == c && $2 <= e) { if ($3 > e) e = $3 } else { if (c != "" && e - s >= 100000) printf "(\"%s\", %d, %d),\n", c, s, e; c = $1; s = $2; e = $3 } } END { if (c != "" && e - s >= 100000) printf "(\"%s\", %d, %d),\n", c, s, e }'
pub const READ_FREE_REGIONS: [(&str, i64, i64); 69] = [
    ("chr1", 121_976_459, 124_932_824),
    ("chr1", 125_184_587, 143_184_587),
    ("chr2", 89_330_679, 89_530_679),
    ("chr2", 90_402_511, 91_402_511),
    ("chr2", 92_138_145, 94_140_557),
    ("chr2", 94_293_015, 94_496_015),
    ("chr3", 90_722_458, 91_247_722),
    ("chr3", 91_553_319, 93_705_574),
    ("chr4", 49_336_924, 49_486_924),
    ("chr4", 49_711_961, 51_793_951),
    ("chr5", 46_435_900, 47_061_388),
    ("chr5", 47_106_894, 47_296_169),
    ("chr5", 47_309_084, 49_591_469),
    ("chr5", 49_667_431, 50_109_807),
    ("chr6", 58_453_888, 60_229_934),
    ("chr7", 58_119_653, 60_878_234),
    ("chr7", 61_327_788, 61_578_020),
    ("chr8", 43_983_744, 45_927_265),
    ("chr9", 43_389_535, 60_518_558),
    ("chr9", 62_149_738, 62_249_738),
    ("chr9", 64_215_162, 64_315_162),
    ("chr9", 66_391_387, 66_591_387),
    ("chr9", 67_920_552, 68_220_552),
    ("chr10", 39_636_682, 41_693_521),
    ("chr10", 41_916_265, 42_066_265),
    ("chr11", 50_821_348, 54_525_074),
    ("chr11", 70_955_696, 71_055_696),
    ("chr12", 34_835_195, 37_235_252),
    ("chr13", 0, 18_171_248),
    ("chr14", 0, 16_022_637),
    ("chr14", 16_140_527, 16_400_163),
    ("chr14", 16_404_348, 18_223_523),
    ("chr14", 18_712_644, 18_862_644),
    ("chr14", 19_511_713, 19_611_713),
    ("chr14", 106_883_718, 107_043_718),
    ("chr15", 0, 17_000_000),
    ("chr15", 17_083_573, 19_775_254),
    ("chr16", 36_337_566, 38_265_769),
    ("chr16", 38_280_682, 46_380_682),
    ("chr16", 90_228_345, 90_338_345),
    ("chr17", 22_763_679, 26_616_264),
    ("chr18", 15_410_899, 15_780_477),
    ("chr18", 15_797_755, 20_561_539),
    ("chr18", 20_603_147, 20_813_183),
    ("chr18", 80_263_285, 80_373_285),
    ("chr19", 24_448_980, 24_891_356),
    ("chr19", 24_908_589, 27_240_874),
    ("chr20", 26_386_232, 26_587_055),
    ("chr20", 26_608_045, 28_494_639),
    ("chr20", 29_917_304, 30_088_348),
    ("chr20", 64_334_167, 64_444_167),
    ("chr21", 0, 5_010_000),
    ("chr21", 8_886_604, 8_986_604),
    ("chr21", 9_377_143, 9_527_143),
    ("chr21", 10_169_868, 10_269_868),
    ("chr21", 10_814_560, 12_965_808),
    ("chr22", 0, 10_510_000),
    ("chr22", 13_021_322, 13_280_958),
    ("chr22", 13_285_143, 15_154_318),
    ("chr22", 18_239_129, 18_339_129),
    ("chrX", 1_949_345, 2_132_994),
    ("chrX", 37_099_262, 37_285_837),
    ("chrX", 49_348_394, 49_528_394),
    ("chrX", 58_555_579, 62_462_542),
    ("chrX", 115_738_949, 115_838_949),
    ("chrY", 10_000, 2_781_479),
    ("chrY", 10_266_944, 10_594_039),
    ("chrY", 26_673_214, 56_673_214),
    ("chrY", 56_887_902, 57_217_415),
];

/// Bases of the 0-based, half-open window `[start, end)` inside
/// [`READ_FREE_REGIONS`].
pub fn read_free_overlap(chrom: &str, start: i64, end: i64) -> i64 {
    if end <= start {
        return 0;
    }
    let key = chrom_key(chrom);
    READ_FREE_REGIONS
        .iter()
        .filter(|(c, ..)| c[3..].eq_ignore_ascii_case(key))
        .map(|&(_, a, b)| (end.min(b) - start.max(a)).max(0))
        .sum()
}

/// Why a CNVpytor call is unsuitable for clinical review.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CnvExclusion {
    Gap,
    MaskedBand,
    FemaleY,
}

/// The reference-gap, masked-band (>50% overlap, matching ROH and N-gap rules)
/// and female-chrY exclusion rule shared by the CNVpytor summary, step 05 and
/// step 22 (`og sv survivor-prep`). Step 05 supplies fractional `pN` from step 18's
/// table; `survivor-prep` supplies `pytorPN` from the VCF INFO field when present.
pub fn cnvpytor_exclusion(
    chrom: &str,
    start: i128,
    end: i128,
    pn: Option<f64>,
    sex: Sex,
) -> Option<CnvExclusion> {
    let len = end.saturating_sub(start).saturating_add(1).max(0);
    let overlap = masked_overlap(chrom, start, end);
    if pn.is_some_and(|fraction| fraction >= 0.5) {
        Some(CnvExclusion::Gap)
    } else if overlap > 0 && overlap.saturating_mul(2) > len {
        Some(CnvExclusion::MaskedBand)
    } else if sex == Sex::Female && is_y(chrom) {
        Some(CnvExclusion::FemaleY)
    } else {
        None
    }
}

/// Bases of the 1-based, inclusive span inside the GRCh38 masked bands.
pub fn masked_overlap(chrom: &str, start: i128, end: i128) -> i128 {
    let key = chrom_key(chrom);
    MASKED_BANDS
        .iter()
        .filter(|(c, ..)| c[3..].eq_ignore_ascii_case(key))
        .map(|(_, a, b)| (end.min(*b) - start.saturating_sub(1).max(*a)).max(0))
        .sum()
}

#[cfg(test)]
mod tests;
