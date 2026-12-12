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
//! bases after the first ends and their [`Hap`] signatures are equal.
//!
//! Two records whose REF spans overlap can also be one allele, when they
//! change different bases: at one position, A>G and AC>A (whose first A is
//! only the padding base of the deletion) are AC>G on the haplotype that
//! carries both. Such a pair is joined only when both parts are surely on
//! one copy (phased in one phase set, or both homozygous; an unphased het
//! pair can sit on the two copies) and their changes neither overlap nor
//! touch any place an indel in a repeat could also be written at. The
//! combined allele then spans both REFs, trimmed to its shortest VCF form.
//! It is not written when a third call that can be on the same copy
//! changes a base of that span or inserts inside it (A>G, A>AT and AC>A
//! on one copy read GT, not the G of the pair AC>G): the pair alone would
//! name an allele the copy does not carry.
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
//!   matched no combined record get `PGP_ONE_ALLELE`.

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::io::{self, BufRead, Write};

use og_intervals::fasta::{FastaError, Indexed};

use crate::hap::{Declared, Hap, gt_of, metric, weakest};
use crate::text::{info_add, info_get, nth, same, set_column, split, upper, whole};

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
    /// The call's place in the input, to tell it from a [`Seen`] call.
    id: u64,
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
    /// For parts whose REF spans overlap, whether a base follows the span
    /// on its sequence: the candidate `prepare` writes reads it only then,
    /// so the fill never asks for a base past the end of the sequence.
    after: bool,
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

    fn line(&self, pos: i64, ref_: &[u8], alt: &[u8], info: &[u8]) -> Vec<u8> {
        [
            &self.chrom[..],
            b"\t",
            pos.to_string().as_bytes(),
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

    /// The candidate line `prepare` writes. For parts whose REF spans
    /// overlap, REF is `N` over both spans and one base on each side that
    /// the sequence has (see [`Pair::lead`] and `after`) and ALT a lone `N`:
    /// `finish` builds the allele from the parts and the filled bases.
    fn prepare(&self) -> Vec<u8> {
        let info = [&b"PGP_JOIN_SEQ=.;PGP_JOINED_FROM="[..], &self.joined_from()].concat();
        if self.d < 1 {
            let ref_ = vec![b'N'; (self.lead() + self.span() + i64::from(self.after)) as usize];
            return self.line(self.first.0 - self.lead(), &ref_, b"N", &info);
        }
        let n = vec![b'N'; (self.d - 1) as usize];
        let ref_ = [&self.first.1[..], &n, &self.second.1].concat();
        let alt = [&self.first.2[..], &n, &self.second.2].concat();
        self.line(self.first.0, &ref_, &alt, &info)
    }

    /// For parts whose REF spans overlap, the reference base before the
    /// first part is read too (none at the start of the sequence), and so
    /// is the base after the span: whether an indel can slide past the
    /// span's edge decides whether the two changes can be placed apart.
    fn lead(&self) -> i64 {
        i64::from(self.d < 1 && self.first.0 > 1)
    }

    /// The bases from the first part's start to the end of the part that
    /// ends last.
    fn span(&self) -> i64 {
        let end1 = self.first.0 + self.first.1.len() as i64;
        let end2 = self.second.0 + self.second.1.len() as i64;
        (end1.max(end2) - self.first.0).max(0)
    }

    /// The combined record over the reference bases `seq` (from
    /// [`Pair::lead`] bases before the first part's start, as long as the
    /// candidate's REF), or none when a part disagrees with the reference,
    /// the reference is shorter, or ALT would equal REF.
    fn finish(&self, seq: &[u8]) -> Option<Vec<u8>> {
        let from = self.joined_from();
        let (p1, r1, a1) = &self.first;
        let (p2, r2, a2) = &self.second;
        combine(*p1, r1, a1, *p2, r2, a2, seq, self.lead()).map(|(pos, seq, alt)| {
            self.line(pos, &seq, &alt, &[&b"PGP_JOINED_FROM="[..], &from].concat())
        })
    }
}

/// POS, REF and ALT of the combined allele of parts at `p1` and `p2`, over
/// the reference `seq` from `p1` to the second part's end (for parts whose
/// REF spans overlap, from `lead` bases before `p1`, see [`overlapping`]);
/// none when they cannot be one.
#[allow(clippy::too_many_arguments)]
fn combine(
    p1: i64,
    r1: &[u8],
    a1: &[u8],
    p2: i64,
    r2: &[u8],
    a2: &[u8],
    seq: &[u8],
    lead: i64,
) -> Option<(i64, Vec<u8>, Vec<u8>)> {
    let seq = upper(seq);
    let (r1, a1, r2, a2) = (upper(r1), upper(a1), upper(r2), upper(a2));
    let gap = p2 - (p1 + r1.len() as i64);
    if gap < 0 {
        return overlapping(p1, &r1, &a1, p2, &r2, &a2, &seq, lead);
    }
    if lead != 0 {
        return None;
    }
    if seq.len() as i64 != p2 + r2.len() as i64 - p1 {
        return None;
    }
    let second = (p2 - p1) as usize;
    if seq[..r1.len()] != r1[..] || seq[second..] != r2[..] {
        return None;
    }
    let alt = [&a1[..], &seq[r1.len()..r1.len() + gap as usize], &a2].concat();
    (alt != seq).then_some((p1, seq, alt))
}

/// One part's change to the reference: the bases `start..end` (none for an
/// insertion, which goes before `start`) become `alt`, once the bases REF
/// and ALT share at their start (such as the padding base of an indel) and
/// then at their end are trimmed off. Offsets count from `at`, the part's
/// POS.
struct Edit {
    start: usize,
    end: usize,
    alt: Vec<u8>,
}

impl Edit {
    fn of(at: usize, r: &[u8], a: &[u8]) -> Edit {
        let k = r.iter().zip(a).take_while(|(x, y)| x == y).count();
        let (r, a) = (&r[k..], &a[k..]);
        let s = r
            .iter()
            .rev()
            .zip(a.iter().rev())
            .take_while(|(x, y)| x == y)
            .count();
        Edit {
            start: at + k,
            end: at + k + r.len() - s,
            alt: a[..a.len() - s].to_vec(),
        }
    }

    fn none(&self) -> bool {
        self.start == self.end && self.alt.is_empty()
    }

    fn insertion(&self) -> bool {
        self.start == self.end
    }

    /// Where the change can be written: a deletion or an insertion in a
    /// repeat of `seq` gives the same sequence at each place along it, so
    /// its zone runs over all of them (an insertion's zone is the first and
    /// last place it can go before). Without `seq`, the change as written.
    fn zone(&self, seq: Option<&[u8]>) -> (usize, usize) {
        let Some(seq) = seq else {
            return (self.start, self.end);
        };
        if self.insertion() {
            let n = self.alt.len();
            let (mut x, mut ins) = (self.start, self.alt.clone());
            while x > 0 && seq[x - 1] == ins[n - 1] {
                ins.rotate_right(1);
                x -= 1;
            }
            let lo = x;
            let (mut x, mut ins) = (self.start, self.alt.clone());
            while x < seq.len() && seq[x] == ins[0] {
                ins.rotate_left(1);
                x += 1;
            }
            (lo, x)
        } else if self.alt.is_empty() {
            let (mut l, mut r) = (self.start, self.end);
            while l > 0 && seq[l - 1] == seq[r - 1] {
                l -= 1;
                r -= 1;
            }
            let lo = l;
            let (mut l, mut r) = (self.start, self.end);
            while r < seq.len() && seq[l] == seq[r] {
                l += 1;
                r += 1;
            }
            (lo, r)
        } else {
            (self.start, self.end)
        }
    }
}

/// Whether two changes are apart: each changes something, and neither's
/// zone overlaps the other's (two insertions may not even share a place).
fn apart(a: &Edit, b: &Edit, seq: Option<&[u8]>) -> bool {
    if a.none() || b.none() {
        return false;
    }
    let ((a0, a1), (b0, b1)) = (a.zone(seq), b.zone(seq));
    if a.insertion() && b.insertion() {
        a1 < b0 || b1 < a0
    } else {
        a1 <= b0 || b1 <= a0
    }
}

/// The combined allele of two parts whose REF spans overlap (the second
/// starts at or after the first): both changes applied over the span from
/// `p1` to the end of the part that ends last, then trimmed to the
/// shortest VCF allele (a deletion of the whole span keeps the base
/// before it, or at the start of the sequence the base after); none when a
/// part is not the reference, the changes are not apart, or a deletion of
/// the whole sequence has no base to keep. `seq` is the reference from `lead` (0 or 1)
/// bases before `p1` to one base after the span, that base left out only
/// at the end of the sequence.
#[allow(clippy::too_many_arguments)]
fn overlapping(
    p1: i64,
    r1: &[u8],
    a1: &[u8],
    p2: i64,
    r2: &[u8],
    a2: &[u8],
    seq: &[u8],
    lead: i64,
) -> Option<(i64, Vec<u8>, Vec<u8>)> {
    if p2 < p1 || !(0..=1).contains(&lead) {
        return None;
    }
    let lead = lead as usize;
    let second = lead + (p2 - p1) as usize;
    let end = (lead + r1.len()).max(second + r2.len());
    if !(end..=end + 1).contains(&seq.len())
        || seq[lead..lead + r1.len()] != r1[..]
        || seq[second..second + r2.len()] != r2[..]
    {
        return None;
    }
    let mut edits = [Edit::of(lead, r1, a1), Edit::of(second, r2, a2)];
    if !apart(&edits[0], &edits[1], Some(seq)) {
        return None;
    }
    edits.sort_by_key(|e| (e.start, e.end));
    let (mut alt, mut at) = (Vec::with_capacity(end), lead);
    for e in &edits {
        alt.extend_from_slice(&seq[at..e.start]);
        alt.extend_from_slice(&e.alt);
        at = e.end;
    }
    alt.extend_from_slice(&seq[at..end]);
    let (mut pos, mut ref_) = (p1, seq[lead..end].to_vec());
    if alt.is_empty() {
        // Together the changes delete every base of the span. A deletion
        // keeps one unchanged base in REF and ALT (VCF v4.3, section
        // 1.6.1): the base before, or at the start of the sequence the
        // base after. With neither, there is no valid record.
        if lead == 1 {
            pos -= 1;
            ref_.insert(0, seq[0]);
            alt.push(seq[0]);
        } else if seq.len() > end {
            ref_.push(seq[end]);
            alt.push(seq[end]);
        } else {
            return None;
        }
    }
    while ref_.len() > 1 && alt.len() > 1 && ref_.last() == alt.last() {
        ref_.pop();
        alt.pop();
    }
    let k = ref_
        .iter()
        .zip(&alt)
        .take_while(|(x, y)| x == y)
        .count()
        .min(ref_.len() - 1)
        .min(alt.len() - 1);
    let (ref_, alt) = (ref_[k..].to_vec(), alt[k..].to_vec());
    (alt != ref_).then_some((pos + k as i64, ref_, alt))
}

/// Whether parts with REF spans that overlap can be one allele: the
/// signature puts both surely on one copy (phased, or every allele an ALT,
/// such as 1/1), and their changes are apart as written.
fn joinable_overlap(hap: &Hap, first: (i64, &[u8], &[u8]), second: (i64, &[u8], &[u8])) -> bool {
    let one_copy = match hap {
        Hap::Phased { .. } => true,
        Hap::Unphased(gt) => split(gt, b'/').iter().all(|a| *a != b"0"),
    };
    if second.0 < first.0 {
        return false;
    }
    let off = (second.0 - first.0) as usize;
    let (r1, a1, r2, a2) = (
        upper(first.1),
        upper(first.2),
        upper(second.1),
        upper(second.2),
    );
    one_copy && apart(&Edit::of(0, &r1, &a1), &Edit::of(off, &r2, &a2), None)
}

/// A call already read, for the check of a pair whose REF spans overlap:
/// its change to the reference ([`Edit`], in sequence positions) and, if
/// phased, its phase set and original GT. A missing copy is not reference.
struct Seen {
    id: u64,
    end: i64,
    start: i64,
    stop: i64,
    insertion: bool,
    phased: Option<(Vec<u8>, Vec<u8>)>,
}

impl Seen {
    /// Whether the call changes a base of the span `lo..hi` or inserts
    /// strictly inside it. A change that only touches an edge leaves the
    /// span's bases as the pair says.
    fn changes(&self, lo: i64, hi: i64) -> bool {
        if self.insertion {
            lo < self.start && self.start < hi
        } else {
            self.start < hi && self.stop > lo
        }
    }

    /// Only a called reference on each copy carrying the pair rules out
    /// this edit. The pair signature alone normalizes missing alleles to 0.
    fn may_share_copy(&self, pair: &Hap) -> bool {
        let (Hap::Phased { ps, alleles }, Some((other_ps, gt))) = (pair, &self.phased) else {
            return true;
        };
        let mut other = gt.split(|&c| c == b'|');
        ps != other_ps
            || alleles.split(|&c| c == b'|').any(|a| {
                let on_copy = other.next();
                a != b"0" && on_copy != Some(&b"0"[..])
            })
    }
}

/// A written pair whose REF spans overlap, still open to a later call
/// that changes its span (see [`Seen`]).
struct Open {
    key: (i64, u64),
    lo: i64,
    hi: i64,
    hap: Hap,
}

/// The length `##contig=<ID=…,length=…>` declares, with the contig's name.
fn contig_length(line: &[u8]) -> Option<(Vec<u8>, i64)> {
    let inner = line.strip_prefix(b"##contig=<")?.strip_suffix(b">")?;
    let (mut id, mut length) = (None, None);
    for field in split(inner, b',') {
        if let Some(v) = field.strip_prefix(b"ID=") {
            id = Some(v.to_vec());
        } else if let Some(v) = field.strip_prefix(b"length=") {
            length = whole(v).map(|n| n as i64);
        }
    }
    Some((id?, length?))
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

/// The record a pair gives: the candidate line with `prepare`, the combined
/// record with `build` (none when the parts cannot be one allele).
fn record(pair: &Pair, mode: &mut Mode<'_>, samples: usize) -> Result<Option<Vec<u8>>, JoinError> {
    match mode {
        Mode::Prepare => Ok(Some(pair.prepare())),
        Mode::Build(fasta) => {
            if samples != 1 {
                return Err(JoinError::Samples(samples));
            }
            let name = String::from_utf8_lossy(&pair.chrom).into_owned();
            let beg = (pair.first.0 - 1 - pair.lead()).max(0) as u64;
            let span = (pair.lead() + pair.span() + i64::from(pair.d < 1)) as u64;
            let seq = fasta
                .fetch(&name, beg, beg + span)?
                .ok_or(JoinError::NoSequence(name))?;
            Ok(pair.finish(&seq))
        }
    }
}

/// The POS column of a record line (0 when it has none).
fn pos_of(record: &[u8]) -> i64 {
    whole(nth(&split(record, b'\t'), 2)).map_or(0, |p| p as i64)
}

/// Writes the pending records whose POS is before `limit` (all of them
/// with none), lowest POS first and, at one POS, in the order found.
fn flush(
    pending: &mut BTreeMap<(i64, u64), Vec<u8>>,
    limit: Option<i64>,
    out: &mut impl Write,
) -> io::Result<()> {
    while let Some(entry) = pending.first_entry() {
        if limit.is_some_and(|l| entry.key().0 >= l) {
            break;
        }
        put(out, &entry.remove())?;
    }
    Ok(())
}

/// Reads the sample's split, left-aligned calls (sorted by POS) and writes
/// the header and one record per pair of neighbours that can be one allele,
/// lowest POS first and, at one POS, in the order the pairs were found.
///
/// The POS is the record's own, not its first part's: parts that together
/// delete their whole span are written from the base before it, one before
/// the first part, and a combined allele whose REF and ALT share leading
/// bases starts after them. A pair is never written before its first part's
/// POS less one, and every later pair starts at or after the first part a
/// later record can still pair with, so the records before that part's POS
/// are written as soon as it is known. A pair whose REF spans overlap is
/// held until the input passes its span, as a later call can still change
/// it; one that such a call changes is dropped.
///
/// With `prepare`, the candidate of a pair whose REF spans overlap reads
/// the base after the span only when the `##contig` line of its sequence
/// declares a length past it; a sequence with no declared length gives no
/// such candidate, as the fill would fail on a base past its end. `build`
/// reads the lengths from the FASTA.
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
    let mut pending: BTreeMap<(i64, u64), Vec<u8>> = BTreeMap::new();
    let mut found = 0u64;
    let mut lengths: HashMap<Vec<u8>, i64> = HashMap::new();
    let (mut seen, mut open): (Vec<Seen>, Vec<Open>) = (Vec::new(), Vec::new());
    let mut id = 0u64;
    // How the header defines FORMAT/GQ and FORMAT/DP.
    let (mut has_gq, mut has_dp) = (Declared::Absent, Declared::Absent);
    let mut line = Vec::new();
    while read_line(&mut input, &mut line)? {
        if line.starts_with(b"##") {
            has_gq = Declared::of_line(&line, b"GQ").unwrap_or(has_gq);
            has_dp = Declared::of_line(&line, b"DP").unwrap_or(has_dp);
            if let Some((name, n)) = contig_length(&line) {
                lengths.insert(name, n);
            }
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
            flush(&mut pending, None, out)?;
            parts.clear();
            seen.clear();
            open.clear();
            chrom = Some(c.to_vec());
        }
        let (ref_, alt) = (nth(&f, 4), nth(&f, 5));
        if !plain(ref_) || !plain(alt) || f.len() < 10 {
            continue;
        }
        let hap = Hap::of(f[8], f[9]);
        let gt = gt_of(f[8], f[9]);
        // An unphased partial call with an ALT cannot form a pair, but
        // it can still invalidate a pair on either copy.
        if hap.is_none() && !(gt.contains(&b'.') && gt.iter().any(|c| (b'1'..=b'9').contains(c))) {
            continue;
        }
        let Some(pos) = whole(f[1]).map(|p| p as i64) else {
            continue;
        };
        let gq = metric(f[8], f[9], b"GQ");
        let dp = metric(f[8], f[9], b"DP");
        let failed_filter = f[8]
            .split(|&c| c == b':')
            .zip(f[9].split(|&c| c == b':'))
            .find_map(|(key, value)| (key == b"FT").then_some(value))
            .filter(|value| !matches!(*value, b"" | b"." | b"PASS"));
        let end = pos + ref_.len() as i64 - 1;
        let chrom_now = chrom.clone().unwrap_or_default();
        id += 1;
        let edit = Edit::of(pos as usize, &upper(ref_), &upper(alt));
        let call = Seen {
            id,
            end,
            start: edit.start as i64,
            stop: edit.end as i64,
            insertion: edit.insertion(),
            phased: match &hap {
                Some(Hap::Phased { ps, .. }) => Some((ps.clone(), gt.to_vec())),
                _ => None,
            },
        };
        // A pair written before this call whose span it changes is no
        // allele of the copy; a pair this call starts past is settled.
        open.retain(|o| {
            if call.changes(o.lo, o.hi) && call.may_share_copy(&o.hap) {
                pending.remove(&o.key);
                return false;
            }
            o.hi > pos
        });
        parts.retain(|b| b.end >= pos - window);
        // A call can still change a later pair's span, which starts at a
        // kept part, or an open pair's span.
        let from = open
            .iter()
            .map(|o| o.lo)
            .chain(parts.iter().map(|b| b.pos))
            .min()
            .unwrap_or(pos);
        seen.retain(|x| x.end + 1 >= from);
        let Some(hap) = hap else {
            seen.push(call);
            continue;
        };
        for b in &parts {
            let d = pos - b.end;
            if d > window || b.hap != hap {
                continue;
            }
            if d < 1 && !joinable_overlap(&hap, (b.pos, &b.ref_, &b.alt), (pos, ref_, alt)) {
                continue;
            }
            let (mut fmt, mut smp) = hap.format_columns(
                &hap.joined_gt(&b.gt, gt),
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
            let mut pair = Pair {
                chrom: chrom_now.clone(),
                first: (b.pos, b.ref_.clone(), b.alt.clone()),
                second: (pos, ref_.to_vec(), alt.to_vec()),
                d,
                after: true,
                fmt,
                smp,
            };
            let (lo, hi) = (b.pos, b.pos + pair.span());
            if d < 1 {
                // A third call on the copy inside the span: the copy does
                // not read the pair's allele there.
                if seen
                    .iter()
                    .any(|x| x.id != b.id && x.changes(lo, hi) && x.may_share_copy(&hap))
                {
                    continue;
                }
                if !build {
                    match lengths.get(&chrom_now) {
                        Some(&n) if hi - 1 <= n => pair.after = hi - 1 < n,
                        _ => continue,
                    }
                }
            }
            if let Some(rec) = record(&pair, &mut mode, samples)? {
                let key = (pos_of(&rec), found);
                pending.insert(key, rec);
                if d < 1 {
                    open.push(Open {
                        key,
                        lo,
                        hi,
                        hap: hap.clone(),
                    });
                }
            }
            found += 1;
        }
        // Keep this call for later pairs.
        parts.push(Part {
            id,
            pos,
            end,
            ref_: ref_.to_vec(),
            alt: alt.to_vec(),
            hap,
            gt: gt.to_vec(),
            gq: gq.map(<[u8]>::to_vec),
            dp: dp.map(<[u8]>::to_vec),
            failed_filter: failed_filter.map(<[u8]>::to_vec),
        });
        seen.push(call);
        let held = open.iter().map(|o| o.key.0).min().unwrap_or(i64::MAX);
        flush(&mut pending, Some(parts[0].pos.min(held)), out)?;
    }
    for h in header.drain(..) {
        put(out, &h)?;
    }
    flush(&mut pending, None, out)?;
    Ok(())
}

/// `bcftools +fill-from-fasta`'s filled candidates in, the combined records
/// out: REF from INFO/PGP_JOIN_SEQ, ALT built, INFO only PGP_JOINED_FROM.
///
/// A combined record can start after its candidate's POS (REF and ALT share
/// leading bases), never before it, so the records are held until a
/// candidate at a later POS, or another contig, shows none can come before
/// them, and written lowest POS first, as `build` writes them.
pub fn finish(mut input: impl BufRead, out: &mut impl Write) -> io::Result<()> {
    let mut line = Vec::new();
    let mut held: BTreeMap<(i64, u64), Vec<u8>> = BTreeMap::new();
    let mut chrom: Option<Vec<u8>> = None;
    let mut n = 0u64;
    while read_line(&mut input, &mut line)? {
        if line.starts_with(b"##INFO=<ID=PGP_JOIN_SEQ,") {
            continue;
        }
        if line.starts_with(b"#") {
            flush(&mut held, None, out)?;
            put(out, &line)?;
            continue;
        }
        let f = split(&line, b'\t');
        if chrom.as_deref().is_none_or(|x| !same(x, nth(&f, 1))) {
            flush(&mut held, None, out)?;
            chrom = Some(nth(&f, 1).to_vec());
        }
        if let Some(at) = whole(nth(&f, 2)) {
            flush(&mut held, Some(at as i64), out)?;
        }
        let info = nth(&f, 8);
        let seq = info_get(info, b"PGP_JOIN_SEQ");
        let from = info_get(info, b"PGP_JOINED_FROM");
        let ends = split(from, b'|');
        if ends.len() != 2 {
            continue;
        }
        let (a, b) = (split(ends[0], b':'), split(ends[1], b':'));
        let (Some(p1), Some(p2), Some(at)) =
            (whole(nth(&a, 2)), whole(nth(&b, 2)), whole(nth(&f, 2)))
        else {
            continue;
        };
        let Some((pos, seq, alt)) = combine(
            p1 as i64,
            nth(&a, 3),
            nth(&a, 4),
            p2 as i64,
            nth(&b, 3),
            nth(&b, 4),
            seq,
            p1 as i64 - at as i64,
        ) else {
            continue;
        };
        let mut rec = set_column(&line, 2, pos.to_string().as_bytes());
        rec = set_column(&rec, 4, &seq);
        rec = set_column(&rec, 5, &alt);
        rec = set_column(&rec, 8, &[&b"PGP_JOINED_FROM="[..], from].concat());
        held.insert((pos, n), rec);
        n += 1;
    }
    flush(&mut held, None, out)
}

/// One hit of the step 06 hits VCF, as the tag pass sees it.
struct Hit {
    key: Vec<u8>,
    chrom: Vec<u8>,
    span: Option<(i64, i64)>,
    genes: Vec<Vec<u8>>,
    hap: Option<Hap>,
    combined: bool,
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
    let window = window as i64;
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
        });
    }
    let mut r = 0;
    for line in &lines {
        if line.starts_with(b"#") {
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
        } else if let (false, Some(hap), Some((pos, end))) = (h.combined, &h.hap, h.span) {
            let mut other = Vec::new();
            for (j, o) in hits.iter().enumerate() {
                if j == r
                    || o.combined
                    || part_of.contains_key(&o.key)
                    || !same(&o.chrom, &h.chrom)
                    || o.hap.as_ref() != Some(hap)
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
            if other.is_empty() {
                put(out, line)?;
            } else {
                put(
                    out,
                    &set_column(
                        line,
                        8,
                        &info_add(info, &[&b"PGP_ONE_ALLELE="[..], &other].concat()),
                    ),
                )?;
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

    #[test]
    fn a_deletion_of_the_whole_span_keeps_a_padding_base_or_gives_nothing() {
        // AC>C deletes the A and AC>A deletes the C: together, AC.
        let whole = |p, seq: &[u8], lead| overlapping(p, b"AC", b"C", p, b"AC", b"A", seq, lead);
        // The base before the span is kept.
        assert_eq!(
            whole(2, b"TACG", 1),
            Some((1, b"TAC".to_vec(), b"T".to_vec()))
        );
        // At the start of the sequence, the base after.
        assert_eq!(
            whole(1, b"ACG", 0),
            Some((1, b"ACG".to_vec(), b"G".to_vec()))
        );
        // The span is the whole sequence: no base to keep, no record.
        assert_eq!(whole(1, b"AC", 0), None);
    }
}
