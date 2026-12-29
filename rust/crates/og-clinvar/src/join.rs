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
//! bases after the first ends and their [`Hap`] signatures can be one allele ([`Hap::joins`]):
//! equal, or one part a complete hom alt, which sits on every copy, so the
//! combined allele takes the other part's copies.
//! No intervening call may change the reference bases in the gap on a
//! copy carrying the combined allele. A call phased onto other copies
//! in the same phase set does not block the join (`may_share`).
//!
//! Two records whose REF spans overlap can also be one allele, when they
//! change different bases: at one position, A>G and AC>A (whose first A is
//! only the padding base of the deletion) are AC>G on the haplotype that
//! carries both. Such a pair is joined only when both parts are surely on
//! one copy (phased in one phase set, or one of them a complete hom alt; an
//! unphased het pair can sit on the two copies) and their changes neither overlap nor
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
//! defines it). A GQ defined as a decimal (`Type=Float`, as FreeBayes writes
//! it) is read as a value, `12.5` say: a part without one counts as `0`
//! when the other part has one, and with none on either part the combined
//! record has none. A metric defined with another type is never read as 0:
//! a part without a value leaves it off the combined record. So a combined
//! allele of weak or unmeasured parts is a low-confidence call to `og clinvar
//! hits` and the reports, and leaves the headline count as any
//! low-confidence call does.
//!
//! - [`Mode::Build`] reads the sample's split, left-aligned calls and writes
//!   the combined records, reading the reference bases from the FASTA.
//! - [`Mode::Prepare`] and [`finish`] are the two halves of the same
//!   thing around `bcftools +fill-from-fasta -- -c INFO/PGP_JOIN_SEQ`.
//! - [`tag`] marks the hits: each part of a matched combined allele gets
//!   `PGP_PART_OF`, and two hits in one gene that can be one allele but
//!   matched no combined record get `PGP_ONE_ALLELE`.
//!
//! Next to an unphased het part, a hom alt part gives a combined record whose
//! own GT is an unphased het, as two unphased hets do, though its ALTs do
//! share a copy. The combined record and the tagged hits keep the difference
//! as the flag [`SHARED_COPY`], which the notes read.
//!
//! The combined record has no allele depths, since no read count of a part is
//! one of the whole allele. A part whose own call is in doubt
//! ([`crate::call_doubt`]) leaves its reason in [`PART_DOUBT`].

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::io::{self, BufRead, Write};

use og_intervals::fasta::{FastaError, Indexed};

use crate::hap::{Declared, Hap, gt_of, metric, unphased_by_psl, weakest};
use crate::text::{
    info_add, info_flag, info_get, info_without, nth, same, set_column, split, upper, whole,
};
use crate::{PART_DOUBT, SHARED_COPY, call_doubt, info_text};

/// The default distance: the second part starts at most this many bases
/// after the first ends.
pub const WINDOW: u64 = 10;

/// The INFO header lines step 06 adds, in the order it writes them.
const JOIN_SEQ_LINE: &[u8] = b"##INFO=<ID=PGP_JOIN_SEQ,Number=1,Type=String,Description=\"Step 06, temporary: the reference bases under REF\">";
const HEADER_LINES: [&[u8]; 5] = [
    b"##INFO=<ID=PGP_JOINED_FROM,Number=1,Type=String,Description=\"Step 06: the combined allele of these two neighbouring sample records, CHROM:POS:REF:ALT joined by |\">",
    b"##INFO=<ID=PGP_PART_OF,Number=1,Type=String,Description=\"Step 06: this hit is part of a combined allele that also matched ClinVar, CHROM:POS:REF:ALT (several joined by |)\">",
    b"##INFO=<ID=PGP_ONE_ALLELE,Number=1,Type=String,Description=\"Step 06: this hit and the one named, CHROM:POS:REF:ALT, are in one gene and can be one allele, but no combined ClinVar record matched: check ClinVar for one\">",
    b"##INFO=<ID=PGP_SHARED_COPY,Number=0,Type=Flag,Description=\"Step 06: in every pair the combined-allele tag names, one part is a complete hom alt call, so the two ALT alleles share a copy even when GT is an unphased het\">",
    b"##INFO=<ID=PGP_PART_DOUBT,Number=1,Type=String,Description=\"Step 06: why the call of a part of this combined allele is in doubt, a failed FORMAT/FT or a FORMAT/AD that does not fit its genotype; a space is written _ and a reserved character percent-encoded\">",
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
    /// The record's place in the input, to tell a part from its own call.
    rec: u64,
    pos: i64,
    end: i64,
    ref_: Vec<u8>,
    alt: Vec<u8>,
    hap: Hap,
    gt: Vec<u8>,
    gq: Option<Vec<u8>>,
    dp: Option<Vec<u8>>,
    failed_filter: Option<Vec<u8>>,
    /// Why its own call is in doubt, with the part named.
    doubt: Option<String>,
}

/// A call with an ALT allele that can lie between two parts.
struct Call {
    rec: u64,
    pos: i64,
    end: i64,
    /// An ALT adds bases after the last reference base (an insertion
    /// anchored there): they lie between two parts when the first part ends
    /// on that base.
    inserts_after: bool,
    /// The bases it changes, `start` up to but not `stop` (none for an
    /// insertion, whose bases go before `start`): see [`changed`].
    start: i64,
    stop: i64,
    hap: Option<Hap>,
    gt: Vec<u8>,
}

impl Call {
    /// Whether the call changes a base of the span `lo..hi` or inserts
    /// strictly inside it. A change that only touches an edge leaves the
    /// span's bases as the pair says.
    fn changes(&self, lo: i64, hi: i64) -> bool {
        if self.start == self.stop {
            lo < self.start && self.start < hi
        } else {
            self.start < hi && self.stop > lo
        }
    }
}

/// The bases a call at `pos` that ends at `end` changes ([`Call::start`]):
/// those of its [`Edit`], or for an ALT that is not plain bases (symbolic,
/// `*`, a breakend) its whole interval, anchor base included, since the
/// record does not say which of them stay.
fn changed(pos: i64, end: i64, ref_: &[u8], alt: &[u8]) -> (i64, i64) {
    if !plain(ref_) || !plain(alt) {
        return (pos, end + 1);
    }
    let e = Edit::of(0, &upper(ref_), &upper(alt));
    (pos + e.start as i64, pos + e.end as i64)
}

/// The last reference base a call covers: its REF, or its declared
/// interval when that is further, as for a symbolic `<DEL>` whose REF is
/// only its anchor base. The interval is INFO/END, or else the anchor plus
/// the longest SVLEN of a symbolic ALT that spans reference (not `<INS>`).
fn call_end(pos: i64, ref_: &[u8], alt: &[u8], info: &[u8]) -> i64 {
    let by_ref = pos + ref_.len().max(1) as i64 - 1;
    if let Some(e) = whole(info_get(info, b"END")) {
        return by_ref.max(e as i64);
    }
    let spans = split(alt, b',')
        .iter()
        .any(|a| a.starts_with(b"<") && !a.starts_with(b"<INS"));
    if !spans {
        return by_ref;
    }
    split(info_get(info, b"SVLEN"), b',')
        .iter()
        .filter_map(|l| whole(l.strip_prefix(b"-").unwrap_or(l)))
        .map(|l| pos + l as i64)
        .fold(by_ref, i64::max)
}

/// Whether an ALT of the call adds bases after its last reference base: a
/// plain ALT that starts with REF and is longer, or a symbolic `<INS>`.
fn inserts_after(ref_: &[u8], alt: &[u8]) -> bool {
    split(alt, b',').iter().any(|a| {
        a.starts_with(b"<INS")
            || (plain(a) && a.len() > ref_.len() && upper(&a[..ref_.len()]) == upper(ref_))
    })
}

/// The signature of a call between two parts. A phased call with no ALT
/// digit (`.|0`) has none from [`Hap::of`]; it keeps its phase set here, so
/// a missing allele on the other haplotype does not stop the pair. Without
/// PS it takes the implicit phase set `.`, as `Hap::of` gives the parts.
fn mid_hap(fmt: &[u8], smp: &[u8], gt: &[u8]) -> Option<Hap> {
    Hap::of(fmt, smp).or_else(|| {
        let alleles = split(gt, b'|');
        let ps = metric(fmt, smp, b"PS").unwrap_or(b".");
        (alleles.len() > 1
            && alleles
                .iter()
                .all(|a| *a == b"." || (!a.is_empty() && a.iter().all(u8::is_ascii_digit))))
        .then(|| Hap::Phased {
            ps: ps.to_vec(),
            alleles: gt.to_vec(),
        })
    })
}

/// Whether a call with signature `mid` and GT `gt` may carry its ALT on a
/// copy that the pair with signature `pair` carries its ALTs on. Only a
/// call phased in the pair's phase set, with every ALT on a haplotype where
/// the pair has none, may not; a missing allele there may be an ALT.
fn may_share(pair: &Hap, mid: Option<&Hap>, gt: &[u8]) -> bool {
    let (Hap::Phased { ps, alleles }, Some(Hap::Phased { ps: mps, .. })) = (pair, mid) else {
        return true;
    };
    if ps != mps {
        return true;
    }
    let (p, m) = (split(alleles, b'|'), split(gt, b'|'));
    p.len() != m.len() || p.iter().zip(&m).any(|(a, b)| *a != b"0" && *b != b"0")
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
    /// One part is a hom alt, so the ALTs share a copy ([`SHARED_COPY`]).
    shared: bool,
    /// The doubts of both parts, as [`PART_DOUBT`] holds them.
    doubt: Vec<u8>,
    fmt: Vec<u8>,
    smp: Vec<u8>,
}

impl Pair {
    /// The combined record's INFO.
    fn info(&self) -> Vec<u8> {
        joined_info(&self.joined_from(), self.shared, &self.doubt)
    }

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
        let info = [&b"PGP_JOIN_SEQ=.;"[..], &self.info()].concat();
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
        let (p1, r1, a1) = &self.first;
        let (p2, r2, a2) = &self.second;
        combine(*p1, r1, a1, *p2, r2, a2, seq, self.lead())
            .map(|(pos, seq, alt)| self.line(pos, &seq, &alt, &self.info()))
    }
}

/// The INFO of the combined record of the parts `from` names.
fn joined_info(from: &[u8], shared: bool, doubt: &[u8]) -> Vec<u8> {
    let mut info = [&b"PGP_JOINED_FROM="[..], from].concat();
    if shared {
        info = info_add(&info, SHARED_COPY);
    }
    if !doubt.is_empty() {
        info = info_add(&info, &[PART_DOUBT, b"=", doubt].concat());
    }
    info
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

/// Whether parts with REF spans that overlap can be one allele: both are
/// surely on one copy (`shared`, one of them a hom alt; or the signature
/// `pair` is phased or, as on a haploid contig, has every allele an ALT),
/// and their changes are apart as written.
fn joinable_overlap(
    pair: &Hap,
    shared: bool,
    first: (i64, &[u8], &[u8]),
    second: (i64, &[u8], &[u8]),
) -> bool {
    let one_copy = shared
        || match pair {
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

/// A written pair whose REF spans overlap, still open to a later call
/// that changes its span ([`Call::changes`]).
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
        b"SHARED_COPY,",
        b"PART_DOUBT,",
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
    // Every call with an ALT allele that can still lie between two parts.
    let mut calls: Vec<Call> = Vec::new();
    let mut rec = 0u64;
    let mut pending: BTreeMap<(i64, u64), Vec<u8>> = BTreeMap::new();
    let mut found = 0u64;
    let mut open: Vec<Open> = Vec::new();
    let mut lengths: HashMap<Vec<u8>, i64> = HashMap::new();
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
            calls.clear();
            open.clear();
            chrom = Some(c.to_vec());
        }
        let (ref_, alt) = (nth(&f, 4), nth(&f, 5));
        if f.len() < 10 {
            continue;
        }
        rec += 1;
        let Some(pos) = whole(f[1]).map(|p| p as i64) else {
            continue;
        };
        // Any call with an ALT allele, joinable or not (a `*` or symbolic
        // ALT, or an unphased missing allele such as `./1`), can change the
        // bases between two parts. So can a missing allele (`.|0`, `./.`)
        // where the record has an ALT: VCF's `.` is a call not made, so that
        // copy may hold the ALT.
        let mid_gt = gt_of(f[8], f[9]);
        let missing = !matches!(alt, b"" | b".")
            && mid_gt.split(|&c| c == b'/' || c == b'|').any(|a| a == b".");
        let carries = missing || mid_gt.iter().any(|c| (b'1'..=b'9').contains(c));
        // A call whose phase sets are a per-allele list (PSL) has no phase
        // this reads: it may share a copy with any pair. As an endpoint it
        // is unphased, as in Hap::of.
        let psl = unphased_by_psl(f[8], f[9]);
        // Keep only parts a later record can still pair with (the input is
        // sorted by POS), and only calls that can still lie between two
        // parts or change the span of a pair whose REF spans overlap, which
        // starts at a kept part or is open.
        parts.retain(|b| b.end >= pos - window);
        let from = open
            .iter()
            .map(|o| o.lo)
            .chain(parts.iter().map(|b| b.pos))
            .min()
            .unwrap_or(pos);
        calls.retain(|m| m.end >= pos - window || m.end + 1 >= from);
        if carries {
            let end = call_end(pos, ref_, alt, nth(&f, 8));
            let (start, stop) = changed(pos, end, ref_, alt);
            let call = Call {
                rec,
                pos,
                end,
                inserts_after: inserts_after(ref_, alt),
                start,
                stop,
                hap: if psl {
                    None
                } else {
                    mid_hap(f[8], f[9], mid_gt)
                },
                gt: mid_gt.to_vec(),
            };
            // A pair written before this call whose span it changes is no
            // allele of the copy.
            open.retain(|o| {
                let hit =
                    call.changes(o.lo, o.hi) && may_share(&o.hap, call.hap.as_ref(), &call.gt);
                if hit {
                    pending.remove(&o.key);
                }
                !hit
            });
            calls.push(call);
        }
        // A pair this record starts past is settled.
        open.retain(|o| o.hi > pos);
        if !plain(ref_) || !plain(alt) {
            continue;
        }
        let Some(hap) = Hap::of(f[8], f[9]) else {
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
        let doubt = call_doubt(f[8], f[9]).map(|why| {
            let [c, r, a] = [&chrom_now[..], ref_, alt].map(String::from_utf8_lossy);
            format!("{c}:{pos} {r}>{a}: {why}")
        });
        for b in &parts {
            let d = pos - b.end;
            if d > window {
                continue;
            }
            let Some(pair) = b.hap.joins(&hap) else {
                continue;
            };
            let shared = b.hap.shares_a_copy(&hap);
            if d < 1 && !joinable_overlap(&pair, shared, (b.pos, &b.ref_, &b.alt), (pos, ref_, alt))
            {
                continue;
            }
            // The bases both REFs cover.
            let (lo, hi) = (b.pos, b.end.max(end) + 1);
            // A call over the bases between the parts, on a copy the pair
            // may be on, means the combined ALT is not what that copy holds.
            // So does an insertion anchored on the first part's last base:
            // its bases go right after that base, so between the parts. For
            // parts whose REF spans overlap, the call is one that changes
            // their span; one still to come is checked while the pair is open.
            if calls.iter().any(|m| {
                let between = if d < 1 {
                    m.rec != b.rec && m.rec != rec && m.changes(lo, hi)
                } else {
                    m.pos < pos
                        && (m.end > b.end || m.end == b.end && m.inserts_after && m.rec != b.rec)
                };
                between && may_share(&pair, m.hap.as_ref(), &m.gt)
            }) {
                continue;
            }
            // The base after the span, for a pair whose REF spans overlap.
            let mut after = true;
            if d < 1 && !build {
                match lengths.get(&chrom_now) {
                    Some(&n) if hi - 1 <= n => after = hi - 1 < n,
                    _ => continue,
                }
            }
            let (mut fmt, mut smp) = pair.format_columns(
                &pair.joined_gt(&b.gt, &gt),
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
            let joined = Pair {
                chrom: chrom_now.clone(),
                first: (b.pos, b.ref_.clone(), b.alt.clone()),
                second: (pos, ref_.to_vec(), alt.to_vec()),
                d,
                after,
                shared,
                doubt: info_text(
                    &[b.doubt.as_deref(), doubt.as_deref()]
                        .into_iter()
                        .flatten()
                        .collect::<Vec<_>>()
                        .join("; "),
                ),
                fmt,
                smp,
            };
            if let Some(line) = record(&joined, &mut mode, samples)? {
                let key = (pos_of(&line), found);
                pending.insert(key, line);
                if d < 1 {
                    open.push(Open {
                        key,
                        lo,
                        hi,
                        hap: pair,
                    });
                }
            }
            found += 1;
        }
        // Keep this call for later pairs, then write every record that no
        // later pair or call can come before or change.
        parts.push(Part {
            rec,
            pos,
            end,
            ref_: ref_.to_vec(),
            alt: alt.to_vec(),
            hap,
            gt,
            gq: gq.map(<[u8]>::to_vec),
            dp: dp.map(<[u8]>::to_vec),
            failed_filter: failed_filter.map(<[u8]>::to_vec),
            doubt,
        });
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
/// out: REF from INFO/PGP_JOIN_SEQ, ALT built, INFO only PGP_JOINED_FROM,
/// its PGP_SHARED_COPY flag and its PGP_PART_DOUBT.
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
        let info = joined_info(
            from,
            info_flag(info, SHARED_COPY),
            info_get(info, PART_DOUBT),
        );
        rec = set_column(&rec, 8, &info);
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
/// gene that can be one allele with it ([`Hap::joins`]), at most `window`
/// bases away, when neither is a combined record or a part of one (naming
/// those hits in file order). A tagged hit also gets the flag
/// `PGP_SHARED_COPY` when, in every pair its tag names, one part is a hom alt.
/// The marks of an earlier pass are replaced; a combined record keeps its own
/// flag, which says how its two parts were joined.
pub fn tag(input: impl BufRead, window: u64, out: &mut impl Write) -> io::Result<()> {
    let window = window as i64;
    let mut lines = Vec::new();
    for l in input.split(b'\n') {
        lines.push(l?);
    }
    let mut hits = Vec::new();
    // The combined records each part is in, and whether all are PGP_SHARED_COPY.
    let mut part_of: HashMap<Vec<u8>, (Vec<u8>, bool)> = HashMap::new();
    for line in lines.iter().filter(|l| !l.starts_with(b"#")) {
        let f = split(line, b'\t');
        let (c, p, r, a) = (nth(&f, 1), nth(&f, 2), nth(&f, 4), nth(&f, 5));
        let key = [c, b":", p, b":", r, b":", a].concat();
        let from = info_get(nth(&f, 8), b"PGP_JOINED_FROM");
        let shared = info_flag(nth(&f, 8), SHARED_COPY);
        for part in split(from, b'|') {
            part_of
                .entry(part.to_vec())
                .and_modify(|(of, all)| {
                    of.extend([&b"|"[..], &key].concat());
                    *all &= shared;
                })
                .or_insert_with(|| (key.clone(), shared));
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
        let old: &[&[u8]] = if h.combined {
            &[b"PGP_PART_OF", b"PGP_ONE_ALLELE"]
        } else {
            &[b"PGP_PART_OF", b"PGP_ONE_ALLELE", SHARED_COPY, PART_DOUBT]
        };
        let info = nth(&split(line, b'\t'), 8).to_vec();
        let clean = info_without(&info, old);
        let line = &if clean == info {
            line.clone()
        } else {
            set_column(line, 8, &clean)
        };
        let f = split(line, b'\t');
        let info = nth(&f, 8);
        let tagged = |tag: &[u8], names: &[u8], shared: bool| {
            let mut info = info_add(info, &[tag, b"=", names].concat());
            if shared {
                info = info_add(&info, SHARED_COPY);
            }
            set_column(line, 8, &info)
        };
        if let Some((of, shared)) = part_of.get(&h.key) {
            put(out, &tagged(b"PGP_PART_OF", of, *shared))?;
        } else if let (false, Some(hap), Some((pos, end))) = (h.combined, &h.hap, h.span) {
            let mut other = Vec::new();
            let mut shared = true;
            for (j, o) in hits.iter().enumerate() {
                if j == r || o.combined || part_of.contains_key(&o.key) || !same(&o.chrom, &h.chrom)
                {
                    continue;
                }
                let Some(ohap) = o.hap.as_ref().filter(|x| x.joins(hap).is_some()) else {
                    continue;
                };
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
                shared &= ohap.shares_a_copy(hap);
            }
            if other.is_empty() {
                put(out, line)?;
            } else {
                put(out, &tagged(b"PGP_ONE_ALLELE", &other, shared))?;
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

    /// Two neighbours, 34 and 6 reads on the first and 20 and 20 on the second.
    fn skewed(gt: &str) -> String {
        let a = format!("t\t4\t.\tT\tA\t50\tPASS\t.\tGT:GQ:DP:AD\t{gt}:60:40:34,6");
        let b = format!("t\t9\t.\tT\tC\t50\tPASS\t.\tGT:GQ:DP:AD:FT\t{gt}:60:40:20,20:LowGQ");
        vcf("S", &[&a, &b])
    }

    #[test]
    fn a_combined_record_keeps_every_doubt_of_its_parts_and_no_depths() {
        let info = "PGP_JOINED_FROM=t:4:T:A|t:9:T:C;PGP_PART_DOUBT=t:4_T>A:_15.0%25_of_the_reads_have_the_change%2C_and_a_call_of_one_changed_copy_needs_20%25_to_80%25%3B_t:9_T>C:_the_caller_failed_this_genotype_(FORMAT/FT_LowGQ)";
        let out = build("doubt", &skewed("0|1")).unwrap();
        let [record] = records(&out)[..] else {
            panic!("{out}")
        };
        assert_eq!(
            record,
            format!("t\t4\t.\tTGTAAT\tAGTAAC\t.\tPASS\t{info}\tGT:GQ:DP:FT\t0|1:60:40:LowGQ")
        );
        assert!(out.contains("##INFO=<ID=PGP_PART_DOUBT,"), "{out}");

        // The two halves around bcftools +fill-from-fasta give the same one.
        let mut candidates = Vec::new();
        join(
            Mode::Prepare,
            WINDOW,
            skewed("0|1").as_bytes(),
            &mut candidates,
        )
        .unwrap();
        let filled = String::from_utf8(candidates)
            .unwrap()
            .replace("PGP_JOIN_SEQ=.", "PGP_JOIN_SEQ=TGTAAT");
        let mut finished = Vec::new();
        finish(filled.as_bytes(), &mut finished).unwrap();
        assert_eq!(records(&String::from_utf8(finished).unwrap()), [record]);

        // The tag pass leaves it, and the hits table reads it.
        let mut tagged = Vec::new();
        tag(out.as_bytes(), WINDOW, &mut tagged).unwrap();
        assert_eq!(records(&String::from_utf8(tagged).unwrap()), [record]);
        let mut rows = Vec::new();
        crate::hits::hits(out.as_bytes(), &mut rows).unwrap();
        assert!(rows.ends_with(b"\t40\t60\tyes\n"));
    }

    #[test]
    fn a_combined_record_of_sound_parts_has_no_doubt() {
        let sound = skewed("0|1")
            .replace("34,6", "19,21")
            .replace(":LowGQ", ":PASS");
        let out = build("sound", &sound).unwrap();
        assert_eq!(records(&out).len(), 1, "{out}");
        assert!(!records(&out)[0].contains("PGP_PART_DOUBT"), "{out}");
        let mut rows = Vec::new();
        crate::hits::hits(out.as_bytes(), &mut rows).unwrap();
        assert!(rows.ends_with(b"\t40\t60\tno\n"));
    }

    /// A third copy, or the sign of VCF 4.4 before the first allele, shows no
    /// more of the phase than `0/1` does.
    #[test]
    fn a_pair_without_phase_says_so_however_its_genotype_is_written() {
        for (gt, joined) in [("0/1", "0/1"), ("/0/1", "0/1"), ("0/0/1", "0/0/1")] {
            let out = build("written", &skewed(gt)).unwrap();
            let [record] = records(&out)[..] else {
                panic!("{gt}: {out}")
            };
            assert!(
                record.contains(&format!("\t{joined}:60:40:")),
                "{gt}: {record}"
            );
            let mut rows = Vec::new();
            crate::hits::hits(out.as_bytes(), &mut rows).unwrap();
            let rows = String::from_utf8(rows).unwrap();
            let note = rows.split('\t').nth(9).unwrap();
            assert!(crate::unphased_combined(note), "{gt}: {note}");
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
        // The deletion and the last call on one haplotype, the two calls
        // inside the deletion on the other: no call lies between the parts
        // of a pair on its haplotype.
        let recs = [
            "t\t2\t.\tCCTGTAATCCCA\tC\t50\tPASS\t.\tGT\t1|0",
            "t\t6\t.\tT\tG\t50\tPASS\t.\tGT\t0|1",
            "t\t9\t.\tT\tC\t50\tPASS\t.\tGT\t0|1",
            "t\t15\t.\tC\tA\t50\tPASS\t.\tGT\t1|0",
        ];
        let mut out = Vec::new();
        join(Mode::Prepare, WINDOW, vcf("S", &recs).as_bytes(), &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let pos: Vec<&str> = records(&out)
            .iter()
            .map(|l| l.split('\t').nth(1).unwrap())
            .collect();
        assert_eq!(pos, ["2", "6"]);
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

    /// The notes `og clinvar hits` gives the records of `text`, tagged.
    fn notes(text: &str) -> Vec<String> {
        let (mut tagged, mut rows) = (Vec::new(), Vec::new());
        tag(text.as_bytes(), WINDOW, &mut tagged).unwrap();
        crate::hits::hits(&tagged[..], &mut rows).unwrap();
        String::from_utf8(rows)
            .unwrap()
            .lines()
            .map(|l| l.split('\t').nth(9).unwrap().to_owned())
            .collect()
    }

    /// A hom alt call is on every copy, so with a het neighbour the combined
    /// allele exists: the join says so, the tags of the three hits keep it,
    /// and no note says the parts may sit apart. Two unphased hets keep it.
    #[test]
    fn a_hom_alt_part_and_a_het_part_share_a_copy_in_every_note() {
        const CAVEAT: &str = "unphased, so the parts may sit on different haplotypes";
        for (tag, g1, g2, shared) in [
            ("hom-het", "1/1", "0/1", true),
            ("het-hom", "1/0", "1/1", true),
            ("het-het", "0/1", "0/1", false),
        ] {
            let parts = [
                format!("t\t4\t.\tT\tA\t50\tPASS\t.\tGT\t{g1}"),
                format!("t\t9\t.\tT\tC\t50\tPASS\t.\tGT\t{g2}"),
            ];
            let sample = vcf("S", &[&parts[0], &parts[1]]);
            let built = build(tag, &sample).unwrap();
            let joined = records(&built);
            assert_eq!(joined.len(), 1, "{built}");
            assert_eq!(joined[0].contains(";PGP_SHARED_COPY\t"), shared, "{built}");
            assert!(joined[0].ends_with("\tGT\t0/1"), "{built}");
            // prepare and finish carry the flag as build does.
            let mut prepared = Vec::new();
            join(Mode::Prepare, WINDOW, sample.as_bytes(), &mut prepared).unwrap();
            let filled = String::from_utf8(prepared)
                .unwrap()
                .replace("PGP_JOIN_SEQ=.", "PGP_JOIN_SEQ=TGTAAT");
            let mut finished = Vec::new();
            finish(filled.as_bytes(), &mut finished).unwrap();
            assert_eq!(records(&String::from_utf8(finished).unwrap()), joined);

            let hits = notes(&vcf("S", &[&parts[0], joined[0], &parts[1]]));
            assert!(hits[1].starts_with("combined allele of t:4 T>A + t:9 T>C"));
            assert!(hits[0].starts_with("part of a combined allele: t:4 TGTAAT>AGTAAC"));
            for (note, gt) in hits.iter().zip([g1, "0/1", g2]) {
                assert_eq!(note.ends_with(CAVEAT), !shared && gt != "1/1", "{note}");
            }
        }
    }

    /// Without a combined record, the pair's hits say "possibly one allele"
    /// and not that they may be on opposite copies. A het hit near a hom alt
    /// and another het keeps the caveat, as the other het may be apart.
    #[test]
    fn a_possible_single_allele_with_a_hom_alt_part_needs_no_phasing() {
        let hit =
            |pos: u32, gt: &str| format!("c\t{pos}\t.\tA\tG\t.\tPASS\tGENEINFO=H:1\tGT\t{gt}");
        let of = |gts: &[&str]| {
            let recs: Vec<String> = (0..).zip(gts).map(|(i, g)| hit(300 + 3 * i, g)).collect();
            notes(&vcf(
                "S",
                &recs.iter().map(String::as_str).collect::<Vec<_>>(),
            ))
        };
        assert_eq!(
            of(&["1/1", "0/1"]),
            [
                "possibly one allele with c:303 A>G: check ClinVar for a combined record",
                "possibly one allele with c:300 A>G: check ClinVar for a combined record",
            ]
        );
        assert!(
            of(&["0/1", "0/1"])
                .iter()
                .all(|n| n.starts_with("unphased: "))
        );
        let mixed = of(&["1/1", "0/1", "0/1"]);
        assert!(!mixed[0].starts_with("unphased: "), "{mixed:?}");
        assert!(mixed[1].starts_with("unphased: "), "{mixed:?}");
        assert!(mixed[2].starts_with("unphased: "), "{mixed:?}");
    }

    /// A hits file that already has tags gets them anew: a wider window can
    /// name a pair that shares no copy, so the old flag must go. The flag of
    /// a combined record is its own, from the join, and stays.
    #[test]
    fn a_second_tag_pass_replaces_the_marks_of_the_first() {
        let hit =
            |pos: u32, gt: &str| format!("c\t{pos}\t.\tA\tG\t.\tPASS\tGENEINFO=H:1\tGT\t{gt}");
        let run = |text: &str, window: u64| {
            let mut out = Vec::new();
            tag(text.as_bytes(), window, &mut out).unwrap();
            String::from_utf8(out).unwrap()
        };
        let recs = [hit(300, "1/1"), hit(303, "0/1"), hit(320, "0/1")];
        let raw = vcf("S", &[&recs[0], &recs[1], &recs[2]]);
        let near = run(&raw, WINDOW);
        assert_eq!(near.matches(";PGP_SHARED_COPY\t").count(), 2, "{near}");
        let wide = run(&raw, 50);
        // Only the hom alt still shares a copy in every pair it is in.
        assert_eq!(wide.matches("PGP_SHARED_COPY").count(), 1, "{wide}");
        assert_eq!(run(&near, 50), wide);
        // A narrower window takes the tags off again.
        assert_eq!(run(&wide, WINDOW), near);
        assert_eq!(run(&near, 1), raw);

        let joined = "c\t300\t.\tAAAA\tGAAG\t.\tPASS\tPGP_JOINED_FROM=c:300:A:G|c:303:A:G;PGP_SHARED_COPY;GENEINFO=H:1\tGT\t0/1";
        let once = run(&vcf("S", &[&recs[0], joined, &recs[1]]), WINDOW);
        assert_eq!(records(&once)[1], joined);
        assert_eq!(once.matches("PGP_SHARED_COPY").count(), 3, "{once}");
        assert_eq!(run(&once, WINDOW), once);
        let apart = once.replace("|c:303:A:G;PGP_SHARED_COPY", "|c:303:A:G");
        assert_eq!(run(&apart, WINDOW).matches("PGP_SHARED_COPY").count(), 0);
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
