//! The combined allele of two neighbouring records.
//!
//! A caller can write one complex allele (a delins) as two records a few
//! bases apart on the same haplotype. Matched one by one, the parts can hit
//! two single-submitter ClinVar records and miss the better reviewed record
//! ClinVar holds for the whole allele, and `bcftools norm -m +any` joins only
//! records at the same position. So step 06 also matches, for each pair of
//! neighbours that can be one allele, the allele from the first part's start
//! to the second part's end: REF is the reference over that span, ALT is
//! ALT1, the reference bases between the parts, then ALT2.
//!
//! Two records can be one allele when the second starts at most `window`
//! bases after the first ends (a record that overlaps the other is never
//! joined) and their [`Hap`] signatures are equal.
//!
//! The combined record carries the GT (and PS) of the pair and, for each of
//! GQ and DP, the weaker part's value ([`crate::hap::weakest`]): `0` when a
//! part lacks a value the VCF measures (a `##FORMAT` line defines it as a
//! whole number, `Type=Integer`, or the other part has it while no line
//! defines it). A metric defined with another type, such as FreeBayes's
//! `Type=Float` GQ, is never read as 0: a part without a whole number there
//! leaves it off the combined record. So a combined allele of weak or unmeasured parts is a
//! low-confidence call to `og clinvar hits` and the reports, and leaves the
//! headline count as any low-confidence call does.
//!
//! - [`Mode::Build`] reads the sample's split, left-aligned calls and writes
//!   the combined records, reading the reference bases from the FASTA.
//! - [`Mode::Prepare`] and [`finish`] are the two halves of the same
//!   thing around `bcftools +fill-from-fasta -- -c INFO/PGP_JOIN_SEQ`.
//! - [`tag`] marks the hits: each part of a matched combined allele gets
//!   `PGP_PART_OF`, and two hits in one gene that can be one allele but
//!   matched no combined record get `PGP_ONE_ALLELE`. Given the sample's
//!   calls ([`tag_near`]), a hit outside a matched combined allele also gets
//!   `PGP_NEIGHBOUR`: the called variants at most `window` bases away that
//!   can sit on its haplotype. ClinVar classifies the single record; the
//!   person's allele holds both changes, which may alter the same codon or
//!   reading frame.

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::io::{self, BufRead, Write};

use og_intervals::fasta::{FastaError, Indexed};

use crate::hap::{Declared, Hap, gt_of, metric, weakest};
use crate::text::{info_add, info_get, is_digits, nth, same, set_column, split, upper, whole};

/// The default distance: the second part starts at most this many bases
/// after the first ends.
pub const WINDOW: u64 = 10;

/// The INFO header lines step 06 adds, in the order it writes them.
const JOIN_SEQ_LINE: &[u8] = b"##INFO=<ID=PGP_JOIN_SEQ,Number=1,Type=String,Description=\"Step 06, temporary: the reference bases under REF\">";
const HEADER_LINES: [&[u8]; 3] = [
    b"##INFO=<ID=PGP_JOINED_FROM,Number=1,Type=String,Description=\"Step 06: the combined allele of these two neighbouring sample records, CHROM:POS:REF:ALT joined by |\">",
    b"##INFO=<ID=PGP_PART_OF,Number=1,Type=String,Description=\"Step 06: this hit is part of a combined allele that also matched ClinVar, CHROM:POS:REF:ALT (several joined by |)\">",
    b"##INFO=<ID=PGP_ONE_ALLELE,Number=1,Type=String,Description=\"Step 06: this hit and the one named, CHROM:POS:REF:ALT, are in one gene and can be one allele, but no combined ClinVar record matched: check ClinVar for one\">",
];
const PASS_LINE: &[u8] = b"##FILTER=<ID=PASS,Description=\"All filters passed\">";
/// The INFO header line [`tag_near`] adds when it reads the sample's calls.
const NEIGHBOUR_LINE: &[u8] = b"##INFO=<ID=PGP_NEIGHBOUR,Number=1,Type=String,Description=\"Step 06: called variants at most the join window away from this hit that can sit on its haplotype, CHROM:POS:REF:ALT:DISTANCE:PHASE:GENE joined by |, PHASE cis (same haplotype) or unknown, GENE same_gene (inside a GENCODE span of the hit's gene) or gene_unchecked (no gene annotation for it): no combined ClinVar record matched, and the combined change may alter the same codon or reading frame\">";

/// Why a join could not finish.
#[derive(Debug)]
pub enum JoinError {
    Io(io::Error),
    Fasta(FastaError),
    /// The reference has no sequence of this name.
    NoSequence(String),
    /// A combined record of a VCF with this many samples: the record names
    /// one sample's genotype only.
    Samples(usize),
}

impl fmt::Display for JoinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            JoinError::Io(e) => write!(f, "{e}"),
            JoinError::Fasta(e) => write!(f, "{e}"),
            JoinError::NoSequence(s) => write!(f, "the reference has no sequence {s}"),
            JoinError::Samples(n) => write!(
                f,
                "a combined allele takes one sample's genotype, and this VCF has {n} samples"
            ),
        }
    }
}

impl std::error::Error for JoinError {}

impl From<io::Error> for JoinError {
    fn from(e: io::Error) -> Self {
        JoinError::Io(e)
    }
}

impl From<FastaError> for JoinError {
    fn from(e: FastaError) -> Self {
        JoinError::Fasta(e)
    }
}

/// What the join writes.
pub enum Mode<'a> {
    /// Candidates for `bcftools +fill-from-fasta`: REF and ALT with `N` in
    /// the gap and `INFO/PGP_JOIN_SEQ=.` to fill.
    Prepare,
    /// The combined records, with the reference read from this FASTA.
    Build(&'a mut Indexed),
}

/// One record that can still pair with a later one.
struct Part {
    pos: i64,
    end: i64,
    ref_: Vec<u8>,
    alt: Vec<u8>,
    hap: Hap,
    gt: Vec<u8>,
    gq: Option<Vec<u8>>,
    dp: Option<Vec<u8>>,
    failed_filter: Option<Vec<u8>>,
}

/// A pair found and waiting for its turn in POS order.
struct Pair {
    chrom: Vec<u8>,
    first: (i64, Vec<u8>, Vec<u8>),
    second: (i64, Vec<u8>, Vec<u8>),
    /// Bases from the first part's end to the second's start.
    d: i64,
    fmt: Vec<u8>,
    smp: Vec<u8>,
}

impl Pair {
    fn joined_from(&self) -> Vec<u8> {
        let (p1, r1, a1) = &self.first;
        let (p2, r2, a2) = &self.second;
        let c: &[u8] = &self.chrom;
        let (r1, a1, r2, a2): (&[u8], &[u8], &[u8], &[u8]) = (r1, a1, r2, a2);
        [
            c,
            b":",
            p1.to_string().as_bytes(),
            b":",
            r1,
            b":",
            a1,
            b"|",
            c,
            b":",
            p2.to_string().as_bytes(),
            b":",
            r2,
            b":",
            a2,
        ]
        .concat()
    }

    fn line(&self, ref_: &[u8], alt: &[u8], info: &[u8]) -> Vec<u8> {
        [
            &self.chrom[..],
            b"\t",
            self.first.0.to_string().as_bytes(),
            b"\t.\t",
            ref_,
            b"\t",
            alt,
            b"\t.\tPASS\t",
            info,
            b"\t",
            &self.fmt,
            b"\t",
            &self.smp,
        ]
        .concat()
    }

    /// The candidate line `prepare` writes.
    fn prepare(&self) -> Vec<u8> {
        let n = vec![b'N'; (self.d - 1) as usize];
        let ref_ = [&self.first.1[..], &n, &self.second.1].concat();
        let alt = [&self.first.2[..], &n, &self.second.2].concat();
        let info = [&b"PGP_JOIN_SEQ=.;PGP_JOINED_FROM="[..], &self.joined_from()].concat();
        self.line(&ref_, &alt, &info)
    }

    /// The combined record over the reference bases `seq` (from the first
    /// part's start, as long as the candidate's REF), or none when a part
    /// disagrees with the reference, the reference is shorter, or ALT would
    /// equal REF.
    fn finish(&self, seq: &[u8]) -> Option<Vec<u8>> {
        let from = self.joined_from();
        let (p1, r1, a1) = &self.first;
        let (p2, r2, a2) = &self.second;
        combine(*p1, r1, a1, *p2, r2, a2, seq)
            .map(|(seq, alt)| self.line(&seq, &alt, &[&b"PGP_JOINED_FROM="[..], &from].concat()))
    }
}

/// REF and ALT of the combined allele of parts at `p1` and `p2`, over the
/// reference `seq` from `p1`; none when they cannot be one.
fn combine(
    p1: i64,
    r1: &[u8],
    a1: &[u8],
    p2: i64,
    r2: &[u8],
    a2: &[u8],
    seq: &[u8],
) -> Option<(Vec<u8>, Vec<u8>)> {
    let seq = upper(seq);
    let (r1, a1, r2, a2) = (upper(r1), upper(a1), upper(r2), upper(a2));
    let gap = p2 - (p1 + r1.len() as i64);
    if gap < 0 || seq.len() as i64 != p2 + r2.len() as i64 - p1 {
        return None;
    }
    let second = (p2 - p1) as usize;
    if seq[..r1.len()] != r1[..] || seq[second..] != r2[..] {
        return None;
    }
    let alt = [&a1[..], &seq[r1.len()..r1.len() + gap as usize], &a2].concat();
    (alt != seq).then_some((seq, alt))
}

/// Only these bases can be joined: no symbolic allele, no `*`, no `.`.
fn plain(allele: &[u8]) -> bool {
    !allele.is_empty() && allele.iter().all(|c| b"ACGTNacgtn".contains(c))
}

/// One line without its line ending; false at the end of the input.
fn read_line(input: &mut impl BufRead, buf: &mut Vec<u8>) -> io::Result<bool> {
    buf.clear();
    if input.read_until(b'\n', buf)? == 0 {
        return Ok(false);
    }
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    Ok(true)
}

/// Writes a line and its line ending.
fn put(out: &mut impl Write, line: &[u8]) -> io::Result<()> {
    out.write_all(line)?;
    out.write_all(b"\n")
}

fn is_pgp_info(line: &[u8]) -> bool {
    [
        &b"JOIN_SEQ,"[..],
        b"JOINED_FROM,",
        b"PART_OF,",
        b"ONE_ALLELE,",
    ]
    .iter()
    .any(|t| {
        line.strip_prefix(b"##INFO=<ID=PGP_")
            .is_some_and(|r| r.starts_with(t))
    })
}

/// Writes the pending pairs that start before `limit` (all of them with
/// none), lowest POS first.
fn flush(
    pending: &mut BTreeMap<(i64, u64), Pair>,
    limit: Option<i64>,
    mode: &mut Mode<'_>,
    samples: usize,
    out: &mut impl Write,
) -> Result<(), JoinError> {
    while let Some(entry) = pending.first_entry() {
        if limit.is_some_and(|l| entry.key().0 >= l) {
            break;
        }
        let pair = entry.remove();
        match mode {
            Mode::Prepare => put(out, &pair.prepare())?,
            Mode::Build(fasta) => {
                if samples != 1 {
                    return Err(JoinError::Samples(samples));
                }
                let name = String::from_utf8_lossy(&pair.chrom).into_owned();
                let beg = (pair.first.0 - 1).max(0) as u64;
                let span =
                    (pair.second.0 + pair.second.1.len() as i64 - pair.first.0).max(0) as u64;
                let seq = fasta
                    .fetch(&name, beg, beg + span)?
                    .ok_or(JoinError::NoSequence(name))?;
                if let Some(rec) = pair.finish(&seq) {
                    put(out, &rec)?;
                }
            }
        }
    }
    Ok(())
}

/// Reads the sample's split, left-aligned calls (sorted by POS) and writes
/// the header and one record per pair of neighbours that can be one allele,
/// lowest POS first and, at one POS, in the order the pairs were found.
pub fn join(
    mut mode: Mode<'_>,
    window: u64,
    mut input: impl BufRead,
    out: &mut impl Write,
) -> Result<(), JoinError> {
    let window = window as i64;
    let build = matches!(mode, Mode::Build(_));
    let mut header: Vec<Vec<u8>> = Vec::new();
    let mut in_header = true;
    let mut samples = 0;
    let mut chrom: Option<Vec<u8>> = None;
    let mut parts: Vec<Part> = Vec::new();
    let mut pending: BTreeMap<(i64, u64), Pair> = BTreeMap::new();
    let mut found = 0u64;
    // How the header defines FORMAT/GQ and FORMAT/DP.
    let (mut has_gq, mut has_dp) = (Declared::Absent, Declared::Absent);
    let mut line = Vec::new();
    while read_line(&mut input, &mut line)? {
        if line.starts_with(b"##") {
            has_gq = Declared::of_line(&line, b"GQ").unwrap_or(has_gq);
            has_dp = Declared::of_line(&line, b"DP").unwrap_or(has_dp);
            if !is_pgp_info(&line) {
                if in_header {
                    header.push(line.clone())
                } else {
                    put(out, &line)?
                }
            }
            continue;
        }
        if line.starts_with(b"#CHROM") {
            if build && in_header && !header.iter().any(|h| h.starts_with(b"##FILTER=<ID=PASS,")) {
                // bcftools +fill-from-fasta, which build replaces, wrote it.
                header.insert(header.len().min(1), PASS_LINE.to_vec());
            }
            for h in header.drain(..) {
                put(out, &h)?;
            }
            if !build {
                put(out, JOIN_SEQ_LINE)?;
            }
            for h in HEADER_LINES {
                put(out, h)?;
            }
            put(out, &line)?;
            samples = split(&line, b'\t').len().saturating_sub(9);
            in_header = false;
            continue;
        }
        if in_header {
            for h in header.drain(..) {
                put(out, &h)?;
            }
            in_header = false;
        }
        let f = split(&line, b'\t');
        let c = nth(&f, 1);
        if chrom.as_deref().is_none_or(|x| !same(x, c)) {
            flush(&mut pending, None, &mut mode, samples, out)?;
            parts.clear();
            chrom = Some(c.to_vec());
        }
        let (ref_, alt) = (nth(&f, 4), nth(&f, 5));
        if !plain(ref_) || !plain(alt) || f.len() < 10 {
            continue;
        }
        let Some(hap) = Hap::of(f[8], f[9]) else {
            continue;
        };
        let Some(pos) = whole(f[1]).map(|p| p as i64) else {
            continue;
        };
        let gt = gt_of(f[8], f[9]).to_vec();
        let gq = metric(f[8], f[9], b"GQ");
        let dp = metric(f[8], f[9], b"DP");
        let failed_filter = f[8]
            .split(|&c| c == b':')
            .zip(f[9].split(|&c| c == b':'))
            .find_map(|(key, value)| (key == b"FT").then_some(value))
            .filter(|value| !matches!(*value, b"" | b"." | b"PASS"));
        let end = pos + ref_.len() as i64 - 1;
        let chrom_now = chrom.clone().unwrap_or_default();
        for b in &parts {
            let d = pos - b.end;
            if d < 1 || d > window || b.hap != hap {
                continue;
            }
            let (mut fmt, mut smp) = hap.format_columns(
                &hap.joined_gt(&b.gt, &gt),
                weakest(b.gq.as_deref(), gq, has_gq).as_deref(),
                weakest(b.dp.as_deref(), dp, has_dp).as_deref(),
            );
            // Keep a sample filter failure from either part on the joined
            // record, even when the record itself has a passing site filter.
            if let Some(filter) = b.failed_filter.as_deref().or(failed_filter) {
                fmt.extend_from_slice(b":FT");
                smp.push(b':');
                smp.extend_from_slice(filter);
            }
            pending.insert(
                (b.pos, found),
                Pair {
                    chrom: chrom_now.clone(),
                    first: (b.pos, b.ref_.clone(), b.alt.clone()),
                    second: (pos, ref_.to_vec(), alt.to_vec()),
                    d,
                    fmt,
                    smp,
                },
            );
            found += 1;
        }
        // Keep only parts a later record can still pair with (the input is
        // sorted by POS), then write every pair that starts before them.
        parts.retain(|b| b.end >= pos - window);
        parts.push(Part {
            pos,
            end,
            ref_: ref_.to_vec(),
            alt: alt.to_vec(),
            hap,
            gt,
            gq: gq.map(<[u8]>::to_vec),
            dp: dp.map(<[u8]>::to_vec),
            failed_filter: failed_filter.map(<[u8]>::to_vec),
        });
        flush(&mut pending, Some(parts[0].pos), &mut mode, samples, out)?;
    }
    for h in header.drain(..) {
        put(out, &h)?;
    }
    flush(&mut pending, None, &mut mode, samples, out)?;
    Ok(())
}

/// `bcftools +fill-from-fasta`'s filled candidates in, the combined records
/// out: REF from INFO/PGP_JOIN_SEQ, ALT built, INFO only PGP_JOINED_FROM.
pub fn finish(mut input: impl BufRead, out: &mut impl Write) -> io::Result<()> {
    let mut line = Vec::new();
    while read_line(&mut input, &mut line)? {
        if line.starts_with(b"##INFO=<ID=PGP_JOIN_SEQ,") {
            continue;
        }
        if line.starts_with(b"#") {
            put(out, &line)?;
            continue;
        }
        let f = split(&line, b'\t');
        let info = nth(&f, 8);
        let seq = info_get(info, b"PGP_JOIN_SEQ");
        let from = info_get(info, b"PGP_JOINED_FROM");
        let ends = split(from, b'|');
        if ends.len() != 2 {
            continue;
        }
        let (a, b) = (split(ends[0], b':'), split(ends[1], b':'));
        let (Some(p1), Some(p2)) = (whole(nth(&a, 2)), whole(nth(&b, 2))) else {
            continue;
        };
        let Some((seq, alt)) = combine(
            p1 as i64,
            nth(&a, 3),
            nth(&a, 4),
            p2 as i64,
            nth(&b, 3),
            nth(&b, 4),
            seq,
        ) else {
            continue;
        };
        let mut rec = set_column(&line, 2, p1.to_string().as_bytes());
        rec = set_column(&rec, 4, &seq);
        rec = set_column(&rec, 5, &alt);
        rec = set_column(&rec, 8, &[&b"PGP_JOINED_FROM="[..], from].concat());
        put(out, &rec)?;
    }
    Ok(())
}

/// One hit of the step 06 hits VCF, as the tag pass sees it.
struct Hit {
    key: Vec<u8>,
    chrom: Vec<u8>,
    span: Option<(i64, i64)>,
    genes: Vec<Vec<u8>>,
    hap: Option<Hap>,
    combined: bool,
    /// The GT and the phase set (`.` without FORMAT/PS).
    call: (Vec<u8>, Vec<u8>),
}

/// The alleles of a GT, `Some(true)` for an ALT, `Some(false)` for the REF
/// and `None` for a missing one (`.`), and whether every separator is `|`;
/// `None` for a GT with no ALT or that is not a GT.
fn alt_alleles(gt: &[u8]) -> Option<(Vec<Option<bool>>, bool)> {
    if gt.is_empty() {
        return None;
    }
    let mut alleles = Vec::new();
    for a in gt.split(|&c| c == b'/' || c == b'|') {
        if !(is_digits(a) || a == b".") {
            return None;
        }
        alleles.push((a != b".").then(|| a.iter().any(|c| (b'1'..=b'9').contains(c))));
    }
    let phased = gt.contains(&b'|') && !gt.contains(&b'/');
    alleles.contains(&Some(true)).then_some((alleles, phased))
}

/// How a called neighbour sits against a hit, from the two (GT, PS):
/// `cis` when the genotypes put both ALTs on one haplotype (one of the two
/// is homozygous, or both are phased in one phase set with an ALT on the
/// same haplotype), `None` when one phase set puts them on different
/// haplotypes with every allele known, else `unknown` (unphased, in
/// different phase sets, or a missing allele that may be the other ALT).
fn neighbour_phase(hit: (&[u8], &[u8]), call: (&[u8], &[u8])) -> Option<&'static [u8]> {
    let (h, hp) = alt_alleles(hit.0)?;
    let (c, cp) = alt_alleles(call.0)?;
    let all_alt = |v: &[Option<bool>]| v.iter().all(|a| *a == Some(true));
    if all_alt(&h) || all_alt(&c) {
        return Some(b"cis");
    }
    if hp && cp && hit.1 == call.1 && h.len() == c.len() {
        let pairs = || h.iter().zip(&c);
        if pairs().any(|(a, b)| *a == Some(true) && *b == Some(true)) {
            return Some(b"cis");
        }
        // A `.` is not a REF: with it the two ALTs may share a haplotype.
        return pairs()
            .any(|(a, b)| *a != Some(false) && *b != Some(false))
            .then_some(&b"unknown"[..]);
    }
    Some(b"unknown")
}

/// One gene span: chrom, start, end (1-based, inclusive).
type Span = (Vec<u8>, i64, i64);

/// GENCODE's gene spans by gene name, from the `gene` lines of a GTF.
pub struct Genes(HashMap<Vec<u8>, Vec<Span>>);

impl Genes {
    /// The `gene` lines of `gtf` (GENCODE's basic annotation, gene lines
    /// only, as setup.sh installs it): each `gene_name` with its span.
    /// Comment lines and other features are skipped.
    pub fn read(gtf: impl BufRead) -> io::Result<Genes> {
        let mut by_name: HashMap<Vec<u8>, Vec<Span>> = HashMap::new();
        for line in gtf.split(b'\n') {
            let line = line?;
            if line.starts_with(b"#") {
                continue;
            }
            let f = split(&line, b'\t');
            if f.len() < 9 || f[2] != b"gene" {
                continue;
            }
            let (Some(start), Some(end), Some(name)) =
                (whole(f[3]), whole(f[4]), gtf_attr(f[8], b"gene_name"))
            else {
                continue;
            };
            by_name.entry(name.to_vec()).or_default().push((
                f[0].to_vec(),
                start as i64,
                end as i64,
            ));
        }
        Ok(Genes(by_name))
    }

    /// The spans on `chrom` of the genes named, `None` when none of them is
    /// in the annotation there.
    fn spans(&self, chrom: &[u8], names: &[Vec<u8>]) -> Option<Vec<(i64, i64)>> {
        let v: Vec<(i64, i64)> = names
            .iter()
            .filter_map(|n| self.0.get(n))
            .flatten()
            .filter(|(c, _, _)| c == chrom)
            .map(|(_, s, e)| (*s, *e))
            .collect();
        (!v.is_empty()).then_some(v)
    }
}

/// The value of attribute `key` in a GTF attribute column
/// (`key "value"; ...`), quotes removed.
fn gtf_attr<'a>(attrs: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    split(attrs, b';').into_iter().find_map(|a| {
        let rest = a.trim_ascii().strip_prefix(key)?;
        let v = rest.trim_ascii();
        (rest.len() > v.len()).then(|| {
            v.strip_prefix(b"\"")
                .and_then(|v| v.strip_suffix(b"\""))
                .unwrap_or(v)
        })
    })
}

/// Each hit's called neighbours, by hit index: `(CHROM:POS:REF:ALT,
/// DISTANCE:PHASE)` in the order of the calls.
type Near = HashMap<usize, Vec<(Vec<u8>, Vec<u8>)>>;

/// For each hit (by index), the calls of `calls` at most `window` bases
/// before or after it that do not overlap it and carry an ALT, with their
/// distance, [`neighbour_phase`] and whether they lie in the hit's gene:
/// `CHROM:POS:REF:ALT:DISTANCE:PHASE:GENE`. With `genes`, a call outside
/// every span of the hit's genes is left out (it cannot change that gene's
/// codon or frame) and the rest are `same_gene`; without them, or when the
/// annotation has none of the hit's genes, a call is `gene_unchecked`.
fn neighbours(
    hits: &[Hit],
    calls: impl BufRead,
    window: i64,
    genes: Option<&Genes>,
) -> io::Result<Near> {
    let spans: Vec<Option<Vec<(i64, i64)>>> = hits
        .iter()
        .map(|h| genes.and_then(|g| g.spans(&h.chrom, &h.genes)))
        .collect();
    let mut by_chrom: HashMap<&[u8], Vec<(i64, i64, usize)>> = HashMap::new();
    for (i, h) in hits.iter().enumerate() {
        if let Some((pos, end)) = h.span {
            by_chrom.entry(&h.chrom).or_default().push((pos, end, i));
        }
    }
    let mut longest: HashMap<&[u8], i64> = HashMap::new();
    for (c, v) in by_chrom.iter_mut() {
        v.sort();
        longest.insert(c, v.iter().map(|(p, e, _)| e - p).max().unwrap_or(0));
    }
    let mut found: Near = HashMap::new();
    for line in calls.split(b'\n') {
        let line = line?;
        if line.starts_with(b"#") {
            continue;
        }
        let f = split(&line, b'\t');
        let (c, ref_, alt) = (nth(&f, 1), nth(&f, 4), nth(&f, 5));
        let Some(near) = by_chrom.get(c) else {
            continue;
        };
        if f.len() < 10 || !plain(ref_) || !plain(alt) {
            continue;
        }
        let Some(pos) = whole(f[1]).map(|p| p as i64) else {
            continue;
        };
        let end = pos + ref_.len() as i64 - 1;
        let call = (gt_of(f[8], f[9]), phase_set(f[8], f[9]));
        let lo = pos - window - longest.get(c).copied().unwrap_or(0);
        let start = near.partition_point(|(p, _, _)| *p < lo);
        for &(hpos, hend, i) in near[start..]
            .iter()
            .take_while(|(p, _, _)| *p <= end + window)
        {
            let d = if pos > hend {
                pos - hend
            } else if hpos > end {
                hpos - end
            } else {
                continue;
            };
            if d > window {
                continue;
            }
            let h = &hits[i];
            let Some(phase) = neighbour_phase((&h.call.0, &h.call.1), call) else {
                continue;
            };
            let gene: &[u8] = match &spans[i] {
                Some(s) if !s.iter().any(|(gs, ge)| pos <= *ge && end >= *gs) => continue,
                Some(_) => b"same_gene",
                None => b"gene_unchecked",
            };
            let key = [c, b":", f[1], b":", ref_, b":", alt].concat();
            let list = found.entry(i).or_default();
            if !list.iter().any(|(k, _)| *k == key) {
                list.push((
                    key,
                    [d.to_string().as_bytes(), b":", phase, b":", gene].concat(),
                ));
            }
        }
    }
    Ok(found)
}

/// FORMAT/PS of a sample column, `.` when it has none.
fn phase_set<'a>(fmt: &[u8], smp: &'a [u8]) -> &'a [u8] {
    let s = split(smp, b':');
    split(fmt, b':')
        .iter()
        .position(|k| *k == b"PS")
        .map_or(b".", |i| nth(&s, i + 1))
}

/// The gene symbols of GENEINFO (`SYMBOL:ID|SYMBOL:ID`), empty ones left out.
fn genes(info: &[u8]) -> Vec<Vec<u8>> {
    split(info_get(info, b"GENEINFO"), b'|')
        .into_iter()
        .map(|g| nth(&split(g, b':'), 1).to_vec())
        .filter(|g| !g.is_empty())
        .collect()
}

/// Marks the hits of step 06's hits VCF: `PGP_PART_OF` on each part of a
/// matched combined allele (naming every combined record it is part of, in
/// file order), and `PGP_ONE_ALLELE` on a hit with another hit in the same
/// gene, on the same haplotype, at most `window` bases away, when neither is
/// a combined record or a part of one (naming those hits in file order).
pub fn tag(input: impl BufRead, window: u64, out: &mut impl Write) -> io::Result<()> {
    tag_near(input, window, None::<&[u8]>, None, out)
}

/// [`tag`], and with the sample's split calls (`calls`, the records the
/// candidates were built from) `PGP_NEIGHBOUR` on each hit that is not a
/// combined record or a part of one: the calls at most `window` bases away
/// that carry an ALT and can sit on its haplotype (not the hit itself, nor a
/// hit its `PGP_ONE_ALLELE` already names), each with its distance and its
/// phase, `cis` when the genotypes show one haplotype and `unknown` when they
/// cannot tell (a missing allele leaves it unknown). A call that one phase
/// set puts on the other haplotype, with every allele called, is left out,
/// and so is one outside the spans of the hit's genes when `gene_spans` has
/// them; each call then ends `same_gene`, or `gene_unchecked` when there is
/// no span to check. The tag adds its `##INFO` line before `#CHROM`.
pub fn tag_near(
    input: impl BufRead,
    window: u64,
    calls: Option<impl BufRead>,
    gene_spans: Option<&Genes>,
    out: &mut impl Write,
) -> io::Result<()> {
    let window = window as i64;
    let with_calls = calls.is_some();
    let mut lines = Vec::new();
    for l in input.split(b'\n') {
        lines.push(l?);
    }
    let mut hits = Vec::new();
    let mut part_of: HashMap<Vec<u8>, Vec<u8>> = HashMap::new();
    for line in lines.iter().filter(|l| !l.starts_with(b"#")) {
        let f = split(line, b'\t');
        let (c, p, r, a) = (nth(&f, 1), nth(&f, 2), nth(&f, 4), nth(&f, 5));
        let key = [c, b":", p, b":", r, b":", a].concat();
        let from = info_get(nth(&f, 8), b"PGP_JOINED_FROM");
        for part in split(from, b'|') {
            part_of
                .entry(part.to_vec())
                .and_modify(|v| v.extend([&b"|"[..], &key].concat()))
                .or_insert_with(|| key.clone());
        }
        hits.push(Hit {
            key,
            chrom: c.to_vec(),
            span: whole(p).map(|p| (p as i64, p as i64 + r.len() as i64 - 1)),
            genes: genes(nth(&f, 8)),
            hap: if f.len() >= 10 {
                Hap::of(f[8], f[9])
            } else {
                None
            },
            combined: !from.is_empty(),
            call: if f.len() >= 10 {
                (gt_of(f[8], f[9]).to_vec(), phase_set(f[8], f[9]).to_vec())
            } else {
                (Vec::new(), Vec::new())
            },
        });
    }
    let near = match calls {
        Some(c) => neighbours(&hits, c, window, gene_spans)?,
        None => HashMap::new(),
    };
    let has_line = lines
        .iter()
        .any(|l| l.starts_with(b"##INFO=<ID=PGP_NEIGHBOUR,"));
    let mut r = 0;
    for line in &lines {
        if line.starts_with(b"#") {
            if with_calls && !has_line && line.starts_with(b"#CHROM") {
                put(out, NEIGHBOUR_LINE)?;
            }
            put(out, line)?;
            continue;
        }
        let h = &hits[r];
        let f = split(line, b'\t');
        let info = nth(&f, 8);
        if let Some(of) = part_of.get(&h.key) {
            put(
                out,
                &set_column(
                    line,
                    8,
                    &info_add(info, &[&b"PGP_PART_OF="[..], of].concat()),
                ),
            )?;
        } else if let (false, Some((pos, end))) = (h.combined, h.span) {
            let mut other = Vec::new();
            for (j, o) in hits.iter().enumerate() {
                if j == r
                    || o.combined
                    || part_of.contains_key(&o.key)
                    || !same(&o.chrom, &h.chrom)
                    || h.hap.is_none()
                    || o.hap != h.hap
                {
                    continue;
                }
                let Some((opos, oend)) = o.span else { continue };
                let d = if opos > end {
                    opos - end
                } else if pos > oend {
                    pos - oend
                } else {
                    continue;
                };
                if d > window || !h.genes.iter().any(|g| o.genes.contains(g)) {
                    continue;
                }
                if !other.is_empty() {
                    other.push(b'|');
                }
                other.extend_from_slice(&o.key);
            }
            let named = split(&other, b'|');
            let mut close = Vec::new();
            for (key, how) in near.get(&r).into_iter().flatten() {
                if *key == h.key || named.contains(&key.as_slice()) {
                    continue;
                }
                if !close.is_empty() {
                    close.push(b'|');
                }
                close.extend([&key[..], b":", how].concat());
            }
            let mut info = info.to_vec();
            if !other.is_empty() {
                info = info_add(&info, &[&b"PGP_ONE_ALLELE="[..], &other].concat());
            }
            if !close.is_empty() {
                info = info_add(&info, &[&b"PGP_NEIGHBOUR="[..], &close].concat());
            }
            if other.is_empty() && close.is_empty() {
                put(out, line)?;
            } else {
                put(out, &set_column(line, 8, &info))?;
            }
        } else {
            put(out, line)?;
        }
        r += 1;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// GRCh38 chr22 from 30000200, as contig t from position 1.
    const SEQ: &str = "GCCTGTAATCCCAGCACTTTGGGAGGCTGAG";

    struct Ref(std::path::PathBuf);

    impl Ref {
        fn new(tag: &str) -> Ref {
            let dir = std::env::temp_dir().join(format!("og-clinvar-{}-{tag}", std::process::id()));
            std::fs::create_dir_all(&dir).unwrap();
            let fa = dir.join("ref.fa");
            std::fs::write(&fa, format!(">t\n{SEQ}\n")).unwrap();
            std::fs::write(
                dir.join("ref.fa.fai"),
                format!("t\t{}\t3\t{}\t{}\n", SEQ.len(), SEQ.len(), SEQ.len() + 1),
            )
            .unwrap();
            Ref(dir)
        }
    }

    impl Drop for Ref {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn vcf(samples: &str, records: &[&str]) -> String {
        format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n{}\n",
            records.join("\n")
        )
    }

    fn build(tag: &str, text: &str) -> Result<String, JoinError> {
        let r = Ref::new(tag);
        let mut fa = Indexed::open(r.0.join("ref.fa")).unwrap();
        let mut out = Vec::new();
        join(Mode::Build(&mut fa), WINDOW, text.as_bytes(), &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    fn records(s: &str) -> Vec<&str> {
        s.lines().filter(|l| !l.starts_with('#')).collect()
    }

    #[test]
    fn two_het_records_become_one_allele_with_the_bases_between() {
        let out = build(
            "pair",
            &vcf(
                "S",
                &[
                    "t\t4\t.\tT\tA\t50\tPASS\t.\tGT\t1/0",
                    "t\t9\t.\tT\tC\t50\tPASS\t.\tGT\t0/1",
                ],
            ),
        )
        .unwrap();
        assert_eq!(
            records(&out),
            ["t\t4\t.\tTGTAAT\tAGTAAC\t.\tPASS\tPGP_JOINED_FROM=t:4:T:A|t:9:T:C\tGT\t0/1"]
        );
        assert!(out.contains("##FILTER=<ID=PASS,"), "{out}");
        assert!(!out.contains("PGP_JOIN_SEQ"), "{out}");
    }

    #[test]
    fn a_sample_filter_failure_from_either_part_survives_the_join() {
        for (first, second, expected) in [
            ("LowQual", "PASS", "\tGT:FT\t0/1:LowQual"),
            ("PASS", "LowQual", "\tGT:FT\t0/1:LowQual"),
            (".", "PASS", "\tGT\t0/1"),
        ] {
            let a = format!("t\t4\t.\tT\tA\t50\tPASS\t.\tGT:FT\t0/1:{first}");
            let b = format!("t\t9\t.\tT\tC\t50\tPASS\t.\tGT:FT\t0/1:{second}");
            let input = vcf("S", &[&a, &b]).replace(
                "#CHROM",
                "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Sample filter\">\n#CHROM",
            );
            let out = build("sample-filter", &input).unwrap();
            assert_eq!(records(&out).len(), 1, "{out}");
            assert!(records(&out)[0].ends_with(expected), "{out}");
        }
    }

    #[test]
    fn a_part_that_is_not_the_reference_or_runs_past_its_end_is_dropped() {
        let out = build(
            "drop",
            &vcf(
                "S",
                &[
                    "t\t4\t.\tC\tA\t50\tPASS\t.\tGT\t0/1",
                    "t\t9\t.\tT\tC\t50\tPASS\t.\tGT\t0/1",
                ],
            ),
        )
        .unwrap();
        assert!(records(&out).is_empty(), "{out}");
        let out = build(
            "end",
            &vcf(
                "S",
                &[
                    "t\t26\t.\tG\tA\t50\tPASS\t.\tGT\t0/1",
                    "t\t30\t.\tAGTT\tA\t50\tPASS\t.\tGT\t0/1",
                ],
            ),
        )
        .unwrap();
        assert!(records(&out).is_empty(), "{out}");
    }

    #[test]
    fn what_the_reference_cannot_answer_stops_the_join() {
        let pair = [
            "u\t4\t.\tT\tA\t50\tPASS\t.\tGT\t0/1",
            "u\t9\t.\tT\tC\t50\tPASS\t.\tGT\t0/1",
        ];
        assert!(
            matches!(build("nochr", &vcf("S", &pair)), Err(JoinError::NoSequence(n)) if n == "u")
        );
        let two = [
            "t\t4\t.\tT\tA\t50\tPASS\t.\tGT\t0/1\t0/1",
            "t\t9\t.\tT\tC\t50\tPASS\t.\tGT\t0/1\t0/1",
        ];
        assert!(matches!(
            build("two", &vcf("S\tT", &two)),
            Err(JoinError::Samples(2))
        ));
        // Two samples and no pair: nothing to write, nothing refused.
        assert!(build("two-none", &vcf("S\tT", &two[..1])).is_ok());
    }

    #[test]
    fn pairs_come_out_in_pos_order() {
        let recs = [
            "t\t2\t.\tCCTGTAATCCCA\tC\t50\tPASS\t.\tGT\t0/1",
            "t\t6\t.\tT\tG\t50\tPASS\t.\tGT\t0/1",
            "t\t9\t.\tT\tC\t50\tPASS\t.\tGT\t0/1",
            "t\t15\t.\tC\tA\t50\tPASS\t.\tGT\t0/1",
        ];
        let mut out = Vec::new();
        join(Mode::Prepare, WINDOW, vcf("S", &recs).as_bytes(), &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let pos: Vec<&str> = records(&out)
            .iter()
            .map(|l| l.split('\t').nth(1).unwrap())
            .collect();
        assert_eq!(pos, ["2", "6", "6", "9"]);
    }

    #[test]
    fn tag_marks_parts_and_possible_single_alleles() {
        let hits = "#CHROM\n\
            c\t37\t.\tAGC\tA\t.\tPASS\tGENEINFO=G:1\tGT\t0/1\n\
            c\t38\t.\tGCCAT\tCATGGG\t.\tPASS\tPGP_JOINED_FROM=c:37:AGC:A|c:42:T:TGGG\tGT\t0/1\n\
            c\t42\t.\tT\tTGGG\t.\tPASS\t.\tGT\t0/1\n\
            c\t300\t.\tA\tG\t.\tPASS\tGENEINFO=H:1\tGT\t0/1\n\
            c\t305\t.\tC\tT\t.\tPASS\tGENEINFO=H:1\tGT\t1/0\n";
        let mut out = Vec::new();
        tag(hits.as_bytes(), WINDOW, &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let info: Vec<&str> = records(&out)
            .iter()
            .map(|l| l.split('\t').nth(7).unwrap())
            .collect();
        assert_eq!(
            info,
            [
                "GENEINFO=G:1;PGP_PART_OF=c:38:GCCAT:CATGGG",
                "PGP_JOINED_FROM=c:37:AGC:A|c:42:T:TGGG",
                "PGP_PART_OF=c:38:GCCAT:CATGGG",
                "GENEINFO=H:1;PGP_ONE_ALLELE=c:305:C:T",
                "GENEINFO=H:1;PGP_ONE_ALLELE=c:300:A:G",
            ]
        );
    }
}
