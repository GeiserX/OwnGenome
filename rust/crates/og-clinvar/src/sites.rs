//! The always-report list (`og clinvar deep-intronic`): the sample's call
//! at every site of a list of known pathogenic alleles, carrier or not.
//!
//! The list (`assets/deep_intronic_sites.tsv`) has `#` comment lines, a
//! header row and the columns `chrom pos ref alt gene hgvs clinvar_id`. The
//! calls are `bcftools query
//! '%CHROM\t%POS\t%END\t%REF\t%ALT\t[%GT]\t[%GQ]\t[%DP]\t%FILTER\t[%MIN_DP]\n'`
//! of the split PASS VCF and of the gVCF over those sites (an input without
//! the FILTER column reads as FILTER `.`, one without MIN_DP as no MIN_DP).
//! One row per site comes out, with two columns more:
//!
//! - `call`: the genotype in words when the sample carries the site's
//!   allele (`hemizygous` for one copy on chrX or chrY outside the
//!   pseudoautosomal regions), followed by ` (low confidence)` when its GQ
//!   or DP is below the floors, it has neither, or one copy is not called
//!   (`./1`); `ref` for a reference call (a record whose alleles are all
//!   `0`, or a gVCF reference block over the site) with FILTER `PASS` or
//!   `.`, a GQ at or above the call floor (never below GQ 20) and a depth at
//!   or above the depth floor; `ref (RefCall: alt reads seen, the model
//!   called reference)` for a `RefCall` that passes the call (GQ) floor
//!   (DeepVariant writes one only for a candidate, a site where reads
//!   carried an alt allele, and its model then called reference; a depth
//!   below the depth floor on the record or an overlapping reference span
//!   stays in `detail` rather than switching the label to `ref (shallow)`);
//!   `ref (low confidence)` for a reference call with another FILTER, a GQ
//!   below the call floor or no GQ; `ref (shallow)` for a `PASS` or `.`
//!   reference call whose only fault is its depth: below the depth floor, or
//!   not given at all. The depth of such a call is the lower of its DP and
//!   its MIN_DP (a gVCF block's DP can be the block's median, its MIN_DP the
//!   lowest depth in it). `other allele` when the sample carries another
//!   allele there, followed by ` (low confidence)` by the same rules as a
//!   carried call of the site's allele; `no call` otherwise.
//! - `detail`: the call's `GQ n, DP n` (`GQ n (gVCF block)` for a block,
//!   with its depth when that is below the depth floor), whether a
//!   `RefCall`'s ALT is the site's allele, each reason a call is not plain,
//!   the other allele, or what the record at the site holds when there is no
//!   call.

use std::io::{self, Write};

use crate::text::{is_digits, is_quality, nth, number, same, split};
use crate::zygosity;

/// The floors and whether there is a gVCF to read reference blocks from.
pub struct Options {
    /// The GQ floor as given, for the words.
    pub min_gq: String,
    /// The GQ floor.
    pub min_gq_value: u64,
    /// The depth floor as given, for the words.
    pub min_dp: String,
    /// The depth floor.
    pub min_dp_value: u64,
    pub gvcf: bool,
    /// The contigs the input's headers declare (`--contigs`), when they
    /// declare any: a site on another contig was not in the input.
    pub contigs: Option<Vec<Vec<u8>>>,
}

impl Options {
    /// Whether the input declares the site's contig (`chr` prefix or not);
    /// true when the headers declare no contig at all.
    fn has_contig(&self, chrom: &[u8]) -> bool {
        let bare = |c: &[u8]| c.strip_prefix(b"chr").unwrap_or(c).to_vec();
        self.contigs
            .as_ref()
            .is_none_or(|cs| cs.iter().any(|c| bare(c) == bare(chrom)))
    }
}

/// The number at the start of a field (after blanks), 0 when there is none.
fn leading_number(s: &[u8]) -> f64 {
    let t = s.trim_ascii_start();
    let n = t.iter().take_while(|c| c.is_ascii_digit()).count();
    std::str::from_utf8(&t[..n])
        .ok()
        .and_then(|d| d.parse().ok())
        .unwrap_or(0.0)
}

/// What a record's GT says.
#[derive(Clone, Copy, PartialEq)]
enum Gt {
    /// Every allele `0`.
    Ref,
    /// An alt allele.
    Carries,
    /// No allele called.
    NoGenotype,
    /// One allele where the genome has two.
    OneCopyWhereTwo,
    /// Anything else, such as `0/.`.
    Other,
}

impl Gt {
    fn of(gt: &[u8], one_copy_site: bool) -> Gt {
        let alleles: Vec<&[u8]> = gt
            .split(|&c| c == b'/' || c == b'|')
            .filter(|a| !a.is_empty())
            .collect();
        if alleles.iter().all(|&a| a == b".") {
            Gt::NoGenotype
        } else if alleles.len() == 1 && !one_copy_site {
            Gt::OneCopyWhereTwo
        } else if alleles.iter().all(|&a| a == b"0") {
            Gt::Ref
        } else if gt.iter().any(|c| (b'1'..=b'9').contains(c)) {
            Gt::Carries
        } else {
            Gt::Other
        }
    }
}

/// A carried GT in words: `hemizygous` for one copy, else as the hits word it.
fn words(gt: &[u8]) -> Vec<u8> {
    let n = gt
        .split(|&c| c == b'/' || c == b'|')
        .filter(|a| !a.is_empty())
        .count();
    if n <= 1 {
        b"hemizygous".to_vec()
    } else {
        zygosity(gt)
    }
}

/// True for a FILTER that leaves a reference call plain: `PASS`, `.` or none.
fn clean(filter: &[u8]) -> bool {
    matches!(filter, b"" | b"." | b"PASS")
}

/// DeepVariant's FILTER for a candidate its model called reference. It
/// writes a record only for a candidate (for an SNV, at least 2 reads and
/// 12% of the reads carry an alt allele), so a `RefCall` is never a plain
/// reference block: alt reads were seen there.
const REF_CALL: &[u8] = b"RefCall";

/// The call word of a `RefCall` that passes the call (GQ) floor.
const REF_CALL_WORDS: &[u8] = b"ref (RefCall: alt reads seen, the model called reference)";

/// Whether a query row (`CHROM POS END REF ALT ...`) is a record of the
/// site's allele (`CHROM POS REF ALT`): same position and REF, and the
/// site's ALT among its ALTs.
fn same_allele(row: &[&[u8]], st: &[&[u8]]) -> bool {
    same(nth(row, 2), nth(st, 2))
        && same(nth(row, 4), nth(st, 3))
        && nth(row, 5)
            .split(|&c| c == b',')
            .any(|a| same(a, nth(st, 4)))
}

/// What a `RefCall` record's candidate was: the site's allele, or another.
fn ref_call_alt(alt: &[u8], matches: bool) -> Vec<u8> {
    if matches {
        b"ALT matches the queried allele".to_vec()
    } else {
        [b"ALT ", alt, b" is not the queried allele"].concat()
    }
}

/// `GQ n, DP n`: the GQ when it is a quality ([`is_quality`], so the
/// `Type=Float` GQ FreeBayes writes too), the DP when it is a whole number.
fn quality(gq: &[u8], dp: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    if is_quality(gq) {
        out.extend([b"GQ ", gq].concat());
    }
    if is_digits(dp) {
        if !out.is_empty() {
            out.extend_from_slice(b", ");
        }
        out.extend([b"DP ", dp].concat());
    }
    out
}

/// The lowest GQ a plain `ref` may have, whatever the step's call floor:
/// a lower `CLINVAR_MIN_GQ` lowers the hits' floor, not this one.
const REF_GQ_FLOOR: u64 = 20;

impl Options {
    /// The GQ floor of a reference call: the call floor, never below
    /// [`REF_GQ_FLOOR`], with its words.
    fn ref_gq_floor(&self) -> (u64, Vec<u8>) {
        if self.min_gq_value < REF_GQ_FLOOR {
            (REF_GQ_FLOOR, REF_GQ_FLOOR.to_string().into_bytes())
        } else {
            (self.min_gq_value, self.min_gq.as_bytes().to_vec())
        }
    }

    /// Whether `dp` is a whole number below the depth floor.
    fn is_shallow(&self, dp: &[u8]) -> bool {
        is_digits(dp) && leading_number(dp) < self.min_dp_value as f64
    }

    /// A reference call: its words and detail from its GQ, depth (DP and
    /// MIN_DP) and FILTER.
    /// `span` says the record is a gVCF block over more than one base: its
    /// DP alone can be the block's median, so without MIN_DP the depth at
    /// the site is not known.
    /// `alt` is the record's ALT and `matches` whether the record is of the
    /// site's allele: a `RefCall` record says whether its candidate was. It
    /// is not a block, so its depth is its own DP.
    fn reference(
        &self,
        gq: &[u8],
        (dp, min_dp): (&[u8], &[u8]),
        filter: &[u8],
        block: bool,
        span: bool,
        (alt, matches): (&[u8], bool),
    ) -> (Vec<u8>, Vec<u8>) {
        let (floor, floor_words) = self.ref_gq_floor();
        let ref_call = filter == REF_CALL;
        // A RefCall record is a candidate DeepVariant wrote, not a block.
        let block = block && !ref_call;
        let filtered = !clean(filter) && !ref_call;
        let no_gq = !is_quality(gq);
        let low_gq = !no_gq && number(gq).unwrap_or(0.0) < floor as f64;
        let median_only = block && span && !is_digits(min_dp) && is_digits(dp);
        let depth = if median_only {
            None
        } else if ref_call {
            depth(dp, b"")
        } else {
            depth(dp, min_dp)
        };
        let no_depth = depth.is_none() && !ref_call;
        let shallow = no_depth || depth.is_some_and(|(_, v)| self.is_shallow(v));
        let call: &[u8] = if filtered || no_gq || low_gq {
            b"ref (low confidence)"
        } else if ref_call {
            REF_CALL_WORDS
        } else if shallow {
            b"ref (shallow)"
        } else {
            b"ref"
        };
        let mut detail = quality(gq, b"");
        if let Some((key, v)) = depth.filter(|_| !block || shallow) {
            if !detail.is_empty() {
                detail.extend_from_slice(b", ");
            }
            detail.extend([key, b" ", v].concat());
        }
        if block {
            if !detail.is_empty() {
                detail.push(b' ');
            }
            detail.extend_from_slice(b"(gVCF block)");
        }
        let mut notes: Vec<Vec<u8>> = Vec::new();
        if ref_call {
            if call != REF_CALL_WORDS {
                notes.push(b"RefCall: alt reads seen, the model called reference".to_vec());
            }
            notes.push(ref_call_alt(alt, matches));
        }
        if filtered {
            notes.push([b"FILTER ", filter].concat());
        }
        if low_gq {
            notes.push([&b"below the call floor of GQ "[..], &floor_words].concat());
        }
        if no_gq {
            notes.push(
                [
                    &b"no GQ to check against the call floor of GQ "[..],
                    &floor_words,
                ]
                .concat(),
            );
        }
        if median_only {
            notes.push(
                [
                    &b"DP "[..],
                    dp,
                    b" of a gVCF block over several bases, which can be the block's median, and no \
                      MIN_DP: the depth at the site is not known, so it is not checked against the \
                      depth floor of DP ",
                    self.min_dp.as_bytes(),
                ]
                .concat(),
            );
        } else if no_depth {
            notes.push(
                [
                    &b"no depth (DP or MIN_DP) to check against the depth floor of DP "[..],
                    self.min_dp.as_bytes(),
                ]
                .concat(),
            );
        } else if shallow {
            notes.push([b"below the depth floor of DP ", self.min_dp.as_bytes()].concat());
        }
        (call.to_vec(), with_notes(detail, notes))
    }

    /// A call that carries the site's allele: its genotype in words and its
    /// GQ and DP, marked low confidence as the hits are: a GQ or DP below
    /// the floors, neither of them, or one copy not called (`./1`).
    fn carried(&self, gt: &[u8], gq: &[u8], dp: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let mut notes: Vec<Vec<u8>> = Vec::new();
        let (has_gq, has_dp) = (is_quality(gq), is_digits(dp));
        if has_gq && number(gq).unwrap_or(0.0) < self.min_gq_value as f64 {
            notes.push([b"below the call floor of GQ ", self.min_gq.as_bytes()].concat());
        }
        if has_dp && leading_number(dp) < self.min_dp_value as f64 {
            notes.push([b"below the depth floor of DP ", self.min_dp.as_bytes()].concat());
        }
        if !has_gq && !has_dp {
            notes.push(b"no GQ or DP to check against the floors".to_vec());
        }
        if gt.split(|&c| c == b'/' || c == b'|').any(|a| a == b".") {
            notes.push([b"one copy not called (GT ", gt, b"): confirm the genotype"].concat());
        }
        let mut call = words(gt);
        if !notes.is_empty() {
            call.extend_from_slice(b" (low confidence)");
        }
        (call, with_notes(quality(gq, dp), notes))
    }
}

/// The depth of a reference call: the lower of its DP and its MIN_DP (a
/// gVCF block's DP can be the median over the block, its MIN_DP the lowest
/// depth in it), with the key it came from; none when it has neither.
fn depth<'a>(dp: &'a [u8], min_dp: &'a [u8]) -> Option<(&'static [u8], &'a [u8])> {
    [(&b"DP"[..], dp), (&b"MIN_DP"[..], min_dp)]
        .into_iter()
        .filter(|(_, v)| is_digits(v))
        .min_by(|a, b| {
            leading_number(a.1)
                .partial_cmp(&leading_number(b.1))
                .unwrap_or(std::cmp::Ordering::Equal)
        })
}

/// `detail`, then each note, `, ` apart.
fn with_notes(mut detail: Vec<u8>, notes: Vec<Vec<u8>>) -> Vec<u8> {
    for n in notes {
        if !detail.is_empty() {
            detail.extend_from_slice(b", ");
        }
        detail.extend(n);
    }
    detail
}

/// Why a record (`what`) gives no call.
fn unread(what: &[u8], gt: &[u8], filter: &[u8], state: Gt) -> Vec<u8> {
    let gt: &[u8] = if gt.is_empty() { b"." } else { gt };
    match state {
        Gt::NoGenotype => [what, b" has no genotype (GT ", gt, b")"].concat(),
        Gt::OneCopyWhereTwo => [
            what,
            b" has one copy (GT ",
            gt,
            b") where the genome has two",
        ]
        .concat(),
        _ if !clean(filter) => [
            what,
            b" is not a reference call (GT ",
            gt,
            b", FILTER ",
            filter,
            b")",
        ]
        .concat(),
        _ => [what, b" is not a reference call (GT ", gt, b")"].concat(),
    }
}

/// Whether a gVCF record covers more than one base (END after POS).
fn spans_bases(gr: &[&[u8]]) -> bool {
    is_digits(nth(gr, 3)) && leading_number(nth(gr, 3)) > leading_number(nth(gr, 2))
}

/// The lines of a text, without line endings.
fn lines(text: &[u8]) -> Vec<&[u8]> {
    let mut v: Vec<&[u8]> = text.split(|&c| c == b'\n').collect();
    if text.is_empty() || text.ends_with(b"\n") {
        v.pop();
    }
    v
}

/// The call at one site.
fn call(st: &[&[u8]], vcf: &[Vec<&[u8]>], gvcf: &[Vec<&[u8]>], o: &Options) -> (Vec<u8>, Vec<u8>) {
    let pos = leading_number(nth(st, 2));
    let haploid = og_io::one_copy(nth(st, 1), pos as u64);
    let (mut found, mut other, mut why, mut why_other) = (None, None, None, None);
    for vr in vcf {
        if !same(nth(vr, 1), nth(st, 1)) || !same(nth(vr, 2), nth(st, 2)) {
            continue;
        }
        let (gt, gq, dp, filter) = (nth(vr, 6), nth(vr, 7), nth(vr, 8), nth(vr, 9));
        let state = Gt::of(gt, haploid);
        if same(nth(vr, 4), nth(st, 3)) && same(nth(vr, 5), nth(st, 4)) {
            match state {
                Gt::Carries => found = Some(o.carried(gt, gq, dp)),
                Gt::Ref => {
                    let depths = (dp, nth(vr, 10));
                    found = Some(o.reference(gq, depths, filter, false, false, (nth(vr, 5), true)));
                }
                _ => {
                    why.get_or_insert_with(|| {
                        unread(b"the VCF record at the site", gt, filter, state)
                    });
                }
            }
        } else if state == Gt::Carries {
            // Held to the same floors as a carried call of the site's own
            // allele: a weak, unmeasured or half-called genotype is low
            // confidence, with its metrics and reasons.
            other.get_or_insert_with(|| {
                let (genotype, detail) = o.carried(gt, gq, dp);
                let (genotype, low) = match genotype.strip_suffix(b" (low confidence)") {
                    Some(g) => (g.to_vec(), true),
                    None => (genotype, false),
                };
                let call: &[u8] = if low {
                    b"other allele (low confidence)"
                } else {
                    b"other allele"
                };
                let what = [nth(vr, 4), b">", nth(vr, 5), b" ", &genotype].concat();
                (
                    call.to_vec(),
                    with_notes(
                        what,
                        vec![detail].into_iter().filter(|d| !d.is_empty()).collect(),
                    ),
                )
            });
        } else {
            // A record for another allele that carries nothing readable:
            // it is still a record, so the no-call text says what it holds.
            why_other.get_or_insert_with(|| {
                let what = [
                    b"the VCF record ",
                    nth(vr, 4),
                    b">",
                    nth(vr, 5),
                    b" at the site",
                ]
                .concat();
                if state == Gt::Ref {
                    [
                        &what[..],
                        b" is a reference call for another allele (GT ",
                        gt,
                        b")",
                    ]
                    .concat()
                } else {
                    unread(&what, gt, filter, state)
                }
            });
        }
    }
    if let Some(f) = found {
        return f;
    }
    if let Some(got) = other {
        return got;
    }
    let ref_len = nth(st, 3).len() as u64;
    let site_pos = pos as u64;
    let site_end = site_pos.saturating_add(ref_len.saturating_sub(1));
    // Every gVCF record over the site counts, a 1-bp site too: records come
    // in POS order, so an upstream multi-base record (a RefCall deletion
    // candidate) can sit before the record at the site itself.
    let mut ref_spans: Vec<(u64, u64, &Vec<&[u8]>)> = Vec::new();
    let mut first_non_ref: Option<(&[u8], &[u8], Gt)> = None;
    for gr in gvcf {
        if !same(nth(gr, 1), nth(st, 1)) {
            continue;
        }
        let s = leading_number(nth(gr, 2)) as u64;
        let e = leading_number(nth(gr, 3)) as u64;
        if s == 0 || e < s || s > site_end || e < site_pos {
            continue;
        }
        let (gt, filter) = (nth(gr, 6), nth(gr, 9));
        match Gt::of(gt, haploid) {
            Gt::Ref => ref_spans.push((s.max(site_pos), e.min(site_end), gr)),
            state => {
                first_non_ref.get_or_insert((gt, filter, state));
            }
        }
    }
    if !ref_spans.is_empty() || first_non_ref.is_some() {
        ref_spans.sort_by_key(|&(s, e, _)| (s, e));
        let mut covered_to: Option<u64> = None;
        let mut gap = false;
        for &(s, e, _) in &ref_spans {
            match covered_to {
                None => {
                    if s > site_pos {
                        gap = true;
                        break;
                    }
                    covered_to = Some(e);
                }
                Some(cur) => {
                    if s > cur.saturating_add(1) {
                        gap = true;
                        break;
                    }
                    if e > cur {
                        covered_to = Some(e);
                    }
                }
            }
        }
        if first_non_ref.is_none() && !gap && covered_to.is_some_and(|cur| cur >= site_end) {
            // The weakest span speaks for the site; a RefCall comes
            // before a plain reference block.
            let rank = |call: &[u8]| match call {
                b"ref (low confidence)" => 0u8,
                REF_CALL_WORDS => 1,
                b"ref (shallow)" => 2,
                _ => 3,
            };
            let mut best = None;
            let mut shallow = false;
            for &(_, _, gr) in &ref_spans {
                let (gq, dp, min_dp) = (nth(gr, 7), nth(gr, 8), nth(gr, 10));
                let candidate = (nth(gr, 5), same_allele(gr, st));
                let res = o.reference(
                    gq,
                    (dp, min_dp),
                    nth(gr, 9),
                    true,
                    spans_bases(gr),
                    candidate,
                );
                shallow |= o.is_shallow(dp) || o.is_shallow(min_dp);
                let gq_num = if is_quality(gq) {
                    number(gq).unwrap_or(0.0)
                } else {
                    0.0
                };
                let key = (rank(&res.0), gq_num);
                let ref_call = nth(gr, 9) == REF_CALL;
                if best.as_ref().is_none_or(|(bk, _, _)| key < *bk) {
                    best = Some((key, res, ref_call));
                }
            }
            if let Some((_, mut res, ref_call)) = best {
                let depth_note = b"below the depth floor of DP ";
                if ref_call && shallow && !res.1.windows(depth_note.len()).any(|w| w == depth_note)
                {
                    if !res.1.is_empty() {
                        res.1.extend_from_slice(b", ");
                    }
                    res.1.extend_from_slice(depth_note);
                    res.1.extend_from_slice(o.min_dp.as_bytes());
                }
                return res;
            }
        }
        if let Some((gt, filter, state)) = first_non_ref {
            return (
                b"no call".to_vec(),
                unread(b"the gVCF record over the site", gt, filter, state),
            );
        }
        return (
            b"no call".to_vec(),
            b"the gVCF reference blocks do not cover the full span of the site".to_vec(),
        );
    }
    if let Some(w) = why.or(why_other) {
        return (b"no call".to_vec(), w);
    }
    let chrom = nth(st, 1);
    if !o.has_contig(chrom) {
        return (
            b"no call".to_vec(),
            [
                &b"not assessed: the input has no "[..],
                chrom,
                b" (its header declares no such contig), so the site was not in it",
            ]
            .concat(),
        );
    }
    let why: &[u8] = if o.gvcf {
        b"no record in the VCF or the gVCF covers the site"
    } else {
        b"no record in the VCF, and no gVCF to tell a reference call from no call"
    };
    (b"no call".to_vec(), why.to_vec())
}

/// Writes the header and one row per site of `sites`, in its order.
pub fn deep_intronic(
    sites: &[u8],
    vcf: &[u8],
    gvcf: &[u8],
    o: &Options,
    out: &mut impl Write,
) -> io::Result<()> {
    let table = |t| {
        lines(t)
            .into_iter()
            .map(|l| split(l, b'\t'))
            .collect::<Vec<_>>()
    };
    let (vcf, gvcf) = (table(vcf), table(gvcf));
    out.write_all(b"chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\tcall\tdetail\n")?;
    for line in lines(sites) {
        let st = split(line, b'\t');
        if line.starts_with(b"#") || nth(&st, 1) == b"chrom" || st.len() < 7 {
            continue;
        }
        let (c, d) = call(&st, &vcf, &gvcf, o);
        let cols: Vec<&[u8]> = (1..=7)
            .map(|k| nth(&st, k))
            .chain([&c[..], &d[..]])
            .collect();
        out.write_all(&cols.join(&b'\t'))?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The call and detail at `site` (CHROM POS REF ALT), joined by `|`.
    fn run_at(site: &str, vcf: &str, gvcf: &str, gvcf_on: bool) -> String {
        let sites = format!(
            "# test\nchrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\n{site}\tG1\tc.1A>G\t1\n"
        );
        let o = Options {
            min_gq: "30".into(),
            min_gq_value: 30,
            min_dp: "10".into(),
            min_dp_value: 10,
            gvcf: gvcf_on,
            contigs: None,
        };
        let mut out = Vec::new();
        deep_intronic(
            sites.as_bytes(),
            vcf.as_bytes(),
            gvcf.as_bytes(),
            &o,
            &mut out,
        )
        .unwrap();
        let s = String::from_utf8(out).unwrap();
        s.lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .skip(7)
            .collect::<Vec<_>>()
            .join("|")
    }

    fn run(vcf: &str, gvcf: &str, gvcf_on: bool) -> String {
        run_at("chr1\t100\tA\tG", vcf, gvcf, gvcf_on)
    }

    #[test]
    fn every_kind_of_call() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t40\t30\n", "", true),
            "het|GQ 40, DP 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t20\t30\n", "", true),
            "ref (low confidence)|GQ 20, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tT\t1/1\t40\t30\n", "", true),
            "other allele|A>T hom, GQ 40, DP 30"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t50\t.\tPASS\t30\n", true),
            "ref|GQ 50 (gVCF block)"
        );
        assert_eq!(
            run("", "", true),
            "no call|no record in the VCF or the gVCF covers the site"
        );
        assert_eq!(
            run("", "", false),
            "no call|no record in the VCF, and no gVCF to tell a reference call from no call"
        );
    }

    /// Only PASS and `.` (or no FILTER column) read as plain reference; any
    /// other FILTER on a `0/0` is a low-confidence reference call that names
    /// it (a RefCall has words of its own, below).
    #[test]
    fn a_filtered_reference_call_is_low_confidence() {
        for f in ["PASS", "."] {
            assert_eq!(
                run(
                    "",
                    &format!("chr1\t90\t120\tA\t<*>\t0/0\t99\t.\t{f}\t30\n"),
                    true
                ),
                "ref|GQ 99 (gVCF block)",
                "FILTER {f}"
            );
        }
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t99\t.\tLowQual\t30\n", true),
            "ref (low confidence)|GQ 99 (gVCF block), FILTER LowQual"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t30\tLowGQ;LowDP\n", "", true),
            "ref (low confidence)|GQ 99, DP 30, FILTER LowGQ;LowDP"
        );
    }

    /// DeepVariant writes a RefCall only for a candidate (alt reads seen),
    /// so it is never read as a plain reference block, and its detail says
    /// whether the candidate was the site's allele.
    #[test]
    fn a_ref_call_is_not_a_plain_reference_block() {
        const WORDS: &str = "ref (RefCall: alt reads seen, the model called reference)";
        assert_eq!(
            run("", "chr1\t100\t100\tA\tG,<*>\t0/0\t45\t18\tRefCall\n", true),
            format!("{WORDS}|GQ 45, DP 18, ALT matches the queried allele")
        );
        assert_eq!(
            run("", "chr1\t100\t100\tA\tT,<*>\t0/0\t45\t18\tRefCall\n", true),
            format!("{WORDS}|GQ 45, DP 18, ALT T,<*> is not the queried allele")
        );
        // A plain block over the site stays plain.
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t99\t.\tPASS\t30\n", true),
            "ref|GQ 99 (gVCF block)"
        );
        // Below the call floor it is low confidence, and still says RefCall.
        assert_eq!(
            run("", "chr1\t100\t100\tA\tG,<*>\t0/0\t25\t18\tRefCall\n", true),
            "ref (low confidence)|GQ 25, DP 18, RefCall: alt reads seen, the model called \
             reference, ALT matches the queried allele, below the call floor of GQ 30"
        );
        // On a shallow record the RefCall words win, and the depth is named.
        assert_eq!(
            run("", "chr1\t100\t100\tA\tG,<*>\t0/0\t45\t4\tRefCall\n", true),
            format!(
                "{WORDS}|GQ 45, DP 4, ALT matches the queried allele, below the depth floor of DP 10"
            )
        );
        // A RefCall in the VCF itself reads the same way.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t45\t18\tRefCall\n", "", true),
            format!("{WORDS}|GQ 45, DP 18, ALT matches the queried allele")
        );
        // Over a longer site, a RefCall span speaks before a plain block.
        assert_eq!(
            run_at(
                "chr1\t100\tAC\tA",
                "",
                "chr1\t90\t100\tA\t<*>\t0/0\t99\t.\tPASS\n\
                 chr1\t101\t101\tC\tT,<*>\t0/0\t50\t20\tRefCall\n",
                true
            ),
            format!("{WORDS}|GQ 50, DP 20, ALT T,<*> is not the queried allele")
        );
    }

    /// Beside a block whose MIN_DP is below the depth floor, a RefCall keeps
    /// its words and the detail names the depth; a RefCall with no depth of
    /// its own is not called shallow.
    #[test]
    fn a_ref_call_names_the_low_min_dp_of_a_block_beside_it() {
        const WORDS: &str = "ref (RefCall: alt reads seen, the model called reference)";
        assert_eq!(
            run(
                "",
                "chr1\t90\t120\tA\t<*>\t0/0\t99\t30\tPASS\t3\n\
                 chr1\t100\t100\tA\tG,<*>\t0/0\t45\t18\tRefCall\t.\n",
                true
            ),
            format!(
                "{WORDS}|GQ 45, DP 18, ALT matches the queried allele, below the depth floor of DP 10"
            )
        );
        assert_eq!(
            run(
                "",
                "chr1\t100\t100\tA\tG,<*>\t0/0\t45\t.\tRefCall\t.\n",
                true
            ),
            format!("{WORDS}|GQ 45, ALT matches the queried allele")
        );
    }

    /// A reference call on fewer reads than the step's depth floor is
    /// shallow, from the record's DP or the block's MIN_DP.
    #[test]
    fn a_shallow_reference_call_says_so() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t1\n", "", true),
            "ref (shallow)|GQ 99, DP 1, below the depth floor of DP 10"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t99\t1\tPASS\t1\n", true),
            "ref (shallow)|GQ 99, DP 1 (gVCF block), below the depth floor of DP 10"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t10\n", "", true),
            "ref|GQ 99, DP 10"
        );
        // Below both floors: the GQ makes it low confidence, and both are named.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t3\t1\n", "", true),
            "ref (low confidence)|GQ 3, DP 1, below the call floor of GQ 30, below the depth floor of DP 10"
        );
        // A carrier's call is floored too, as the hits are.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t45\t4\n", "", true),
            "het (low confidence)|GQ 45, DP 4, below the depth floor of DP 10"
        );
    }

    /// A gVCF block's DP can be its median depth; its MIN_DP is the lowest
    /// depth in it. The lower of the two is held to the depth floor, and a
    /// reference call with neither was never checked against it.
    #[test]
    fn a_block_is_judged_on_its_lowest_depth() {
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t60\t30\tPASS\t3\n", true),
            "ref (shallow)|GQ 60, MIN_DP 3 (gVCF block), below the depth floor of DP 10"
        );
        // DeepVariant's blocks carry MIN_DP and no DP.
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t50\t.\tPASS\t25\n", true),
            "ref|GQ 50 (gVCF block)"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t50\t.\tPASS\t.\n", true),
            "ref (shallow)|GQ 50 (gVCF block), no depth (DP or MIN_DP) to check against the depth floor of DP 10"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t99\t.\n", "", true),
            "ref (shallow)|GQ 99, no depth (DP or MIN_DP) to check against the depth floor of DP 10"
        );
    }

    /// A gVCF block over several bases with DP and no MIN_DP: the DP can be
    /// the block's median, so the depth at the site is not known. A record
    /// of one base keeps its DP as the site's depth.
    #[test]
    fn a_block_with_only_dp_leaves_the_site_depth_unknown() {
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t60\t45\tPASS\t.\n", true),
            "ref (shallow)|GQ 60 (gVCF block), DP 45 of a gVCF block over several bases, which \
             can be the block's median, and no MIN_DP: the depth at the site is not known, so it \
             is not checked against the depth floor of DP 10"
        );
        assert_eq!(
            run("", "chr1\t100\t100\tA\t<*>\t0/0\t60\t45\tPASS\t.\n", true),
            "ref|GQ 60 (gVCF block)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t60\t45\n", "", true),
            "ref|GQ 60, DP 45"
        );
        // With MIN_DP the block is judged on it.
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t60\t45\tPASS\t20\n", true),
            "ref|GQ 60 (gVCF block)"
        );
    }

    /// A site on a contig the input's headers do not declare was not in the
    /// input: told apart from a site with no record on a declared contig.
    #[test]
    fn a_site_off_the_input_contigs_is_not_assessed() {
        let at = |site: &str, contigs: Option<Vec<Vec<u8>>>| {
            let o = Options {
                min_gq: "30".into(),
                min_gq_value: 30,
                min_dp: "10".into(),
                min_dp_value: 10,
                gvcf: true,
                contigs,
            };
            let sites =
                format!("chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\n{site}\tG1\tc.1A>G\t1\n");
            let mut out = Vec::new();
            deep_intronic(sites.as_bytes(), b"", b"", &o, &mut out).unwrap();
            let s = String::from_utf8(out).unwrap();
            let f: Vec<String> = s
                .lines()
                .nth(1)
                .unwrap()
                .split('\t')
                .map(str::to_owned)
                .collect();
            format!("{}|{}", f[7], f[8])
        };
        let chr22 = || Some(vec![b"chr22".to_vec()]);
        assert_eq!(
            at("chr1\t100\tA\tG", chr22()),
            "no call|not assessed: the input has no chr1 (its header declares no such contig), so \
             the site was not in it"
        );
        assert_eq!(
            at("chr22\t100\tA\tG", chr22()),
            "no call|no record in the VCF or the gVCF covers the site"
        );
        // A header that names contigs without `chr` still declares chr22.
        assert_eq!(
            at("chr22\t100\tA\tG", Some(vec![b"22".to_vec()])),
            "no call|no record in the VCF or the gVCF covers the site"
        );
        assert_eq!(
            at("chr1\t100\tA\tG", None),
            "no call|no record in the VCF or the gVCF covers the site"
        );
    }

    /// A carried allele is held to the same floors as the hits: a weak or
    /// unmeasured call, or one with a copy not called, is low confidence,
    /// with its genotype and metrics kept.
    #[test]
    fn a_weak_carried_call_is_low_confidence() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t5\t30\n", "", true),
            "het (low confidence)|GQ 5, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t6\t4\n", "", true),
            "het (low confidence)|GQ 6, DP 4, below the call floor of GQ 30, below the depth floor of DP 10"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t1/1\t.\t.\n", "", true),
            "hom (low confidence)|no GQ or DP to check against the floors"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t./1\t40\t30\n", "", true),
            "one copy, other copy not called ref (./1) (low confidence)|GQ 40, DP 30, one copy not called (GT ./1): confirm the genotype"
        );
        // The GT as written stays in the call and the note, whichever copy
        // is missing and whatever the phase.
        for gt in ["1/.", "1|.", ".|1"] {
            let got = run(&format!("chr1\t100\t100\tA\tG\t{gt}\t40\t30\n"), "", true);
            assert!(
                got.contains(&format!("not called ref ({gt})"))
                    && got.contains(&format!("one copy not called (GT {gt})")),
                "{got}"
            );
        }
        // One metric is enough to judge, as for the hits.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t.\t30\n", "", true),
            "het|DP 30"
        );
    }

    /// Another allele carried at the site is held to the same floors: a
    /// weak or half-called genotype is low confidence, with the allele, its
    /// genotype, its metrics and each reason kept.
    #[test]
    fn a_weak_other_allele_is_low_confidence() {
        assert_eq!(
            run("chr1\t100\t100\tA\tT\t0/1\t5\t4\n", "", true),
            "other allele (low confidence)|A>T het, GQ 5, DP 4, below the call floor of GQ 30, below the depth floor of DP 10"
        );
        let got = run("chr1\t100\t100\tA\tT\t1/.\t5\t4\n", "", true);
        assert!(
            got.starts_with("other allele (low confidence)|A>T ")
                && got.contains("not called ref (1/.)")
                && got.contains(
                    "GQ 5, DP 4, below the call floor of GQ 30, below the depth floor of DP 10, one copy not called (GT 1/.): confirm the genotype"
                ),
            "{got}"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tT\t1/1\t.\t.\n", "", true),
            "other allele (low confidence)|A>T hom, no GQ or DP to check against the floors"
        );
    }

    /// A reference call with no GQ was never checked against the floor.
    #[test]
    fn a_reference_call_without_gq_is_low_confidence() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t.\t30\n", "", true),
            "ref (low confidence)|DP 30, no GQ to check against the call floor of GQ 30"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t.\t.\t.\t30\n", true),
            "ref (low confidence)|(gVCF block), no GQ to check against the call floor of GQ 30"
        );
    }

    /// A call floor below GQ 20 lowers the hits' floor only: a reference
    /// call still needs GQ 20 to read plain `ref`.
    #[test]
    fn a_reference_call_needs_gq_20_whatever_the_floor() {
        let at = |min_gq: u64, vcf: &str| {
            let o = Options {
                min_gq: min_gq.to_string(),
                min_gq_value: min_gq,
                min_dp: "10".into(),
                min_dp_value: 10,
                gvcf: true,
                contigs: None,
            };
            let sites =
                "chrom\tpos\tref\talt\tgene\thgvs\tclinvar_id\nchr1\t100\tA\tG\tG1\tc.1A>G\t1\n";
            let mut out = Vec::new();
            deep_intronic(sites.as_bytes(), vcf.as_bytes(), b"", &o, &mut out).unwrap();
            let s = String::from_utf8(out).unwrap();
            s.lines()
                .nth(1)
                .unwrap()
                .split('\t')
                .skip(7)
                .collect::<Vec<_>>()
                .join("|")
        };
        assert_eq!(
            at(10, "chr1\t100\t100\tA\tG\t0/0\t15\t30\n"),
            "ref (low confidence)|GQ 15, DP 30, below the call floor of GQ 20"
        );
        assert_eq!(
            at(10, "chr1\t100\t100\tA\tG\t0/0\t.\t30\n"),
            "ref (low confidence)|DP 30, no GQ to check against the call floor of GQ 20"
        );
        assert_eq!(
            at(10, "chr1\t100\t100\tA\tG\t0/0\t20\t30\n"),
            "ref|GQ 20, DP 30"
        );
        assert_eq!(
            at(25, "chr1\t100\t100\tA\tG\t0/0\t22\t30\n"),
            "ref (low confidence)|GQ 22, DP 30, below the call floor of GQ 25"
        );
        assert_eq!(
            at(25, "chr1\t100\t100\tA\tG\t0/0\t25\t30\n"),
            "ref|GQ 25, DP 30"
        );
    }

    /// FreeBayes writes GQ as a Float: a fractional GQ is measured. A
    /// reference call at 35.0 passes the floor of 30 and keeps its GQ in the
    /// detail; one at 12.5 is held below the floor, not as a call with no GQ.
    #[test]
    fn a_fractional_gq_is_judged_against_the_reference_floor() {
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t35.0\t30\n", "", true),
            "ref|GQ 35.0, DP 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/0\t12.5\t30\n", "", true),
            "ref (low confidence)|GQ 12.5, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t35.0\t.\tPASS\t30\n", true),
            "ref|GQ 35.0 (gVCF block)"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/0\t12.5\t.\tPASS\t30\n", true),
            "ref (low confidence)|GQ 12.5 (gVCF block), below the call floor of GQ 30"
        );
        // A carrier's call takes the same floor.
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t12.5\t30\n", "", true),
            "het (low confidence)|GQ 12.5, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t0/1\t35.0\t30\n", "", true),
            "het|GQ 35.0, DP 30"
        );
        // A site of three bases over two reference blocks takes the weaker
        // block, by the number its GQ writes.
        let site = "chr1\t100\tACG\tA";
        assert_eq!(
            run_at(
                site,
                "",
                "chr1\t90\t100\tA\t<*>\t0/0\t35.5\t.\tPASS\t30\nchr1\t101\t120\tC\t<*>\t0/0\t35.0\t.\tPASS\t30\n",
                true
            ),
            "ref|GQ 35.0 (gVCF block)"
        );
        assert_eq!(
            run_at(
                site,
                "",
                "chr1\t90\t100\tA\t<*>\t0/0\t35.0\t.\tPASS\t30\nchr1\t101\t120\tC\t<*>\t0/0\t12.5\t.\tPASS\t30\n",
                true
            ),
            "ref (low confidence)|GQ 12.5 (gVCF block), below the call floor of GQ 30"
        );
    }

    /// GLA c.640-801G>A, on chrX outside the pseudoautosomal regions.
    const GLA: &str = "chrX\t101399747\tC\tT";

    /// One copy of chrX or chrY outside the pseudoautosomal regions: an
    /// alt `1` is hemizygous.
    #[test]
    fn a_haploid_alt_call_is_hemizygous() {
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t1\t99\t30\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 30"
        );
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tG\t1\t99\t30\n",
                "",
                true
            ),
            "other allele|C>G hemizygous, GQ 99, DP 30"
        );
        assert_eq!(
            run_at(
                "chrY\t3000000\tC\tT",
                "chrY\t3000000\t3000000\tC\tT\t1\t99\t30\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 30"
        );
    }

    /// There a `0` is a reference call, under the same floors. Elsewhere
    /// (inside PAR1, on an autosome) a one-copy GT is no call, with why.
    #[test]
    fn a_haploid_reference_call_is_ref() {
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t0\t99\t30\n",
                "",
                true
            ),
            "ref|GQ 99, DP 30"
        );
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t0\t20\t30\n",
                "",
                true
            ),
            "ref (low confidence)|GQ 20, DP 30, below the call floor of GQ 30"
        );
        assert_eq!(
            run_at(
                GLA,
                "",
                "chrX\t101399700\t101399800\tC\t<NON_REF>\t0\t50\t.\tPASS\t30\n",
                true
            ),
            "ref|GQ 50 (gVCF block)"
        );
        // Inside PAR1, and on an autosome, the genome has two copies.
        assert_eq!(
            run_at(
                "chrX\t100000\tC\tT",
                "chrX\t100000\t100000\tC\tT\t0\t99\t30\n",
                "",
                true
            ),
            "no call|the VCF record at the site has one copy (GT 0) where the genome has two"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t1\t50\t.\n", true),
            "no call|the gVCF record over the site has one copy (GT 1) where the genome has two"
        );
    }

    /// A record for another allele that gives no call is still a record:
    /// the text names it, and never says that no record exists.
    #[test]
    fn a_record_for_another_allele_is_named() {
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t1\t99\t30\n", "", true),
            "no call|the VCF record A>C at the site has one copy (GT 1) where the genome has two"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t./.\t.\t.\n", "", true),
            "no call|the VCF record A>C at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t0/.\t30\t20\n", "", false),
            "no call|the VCF record A>C at the site is not a reference call (GT 0/.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tC\t0/0\t99\t30\n", "", true),
            "no call|the VCF record A>C at the site is a reference call for another allele (GT 0/0)"
        );
        // The site's own record, and a gVCF block, still come first.
        assert_eq!(
            run(
                "chr1\t100\t100\tA\tC\t1\t99\t30\nchr1\t100\t100\tA\tG\t./.\t.\t.\n",
                "",
                true
            ),
            "no call|the VCF record at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run(
                "chr1\t100\t100\tA\tC\t1\t99\t30\n",
                "chr1\t90\t120\tA\t<*>\t0/0\t50\t.\tPASS\t30\n",
                true
            ),
            "ref|GQ 50 (gVCF block)"
        );
    }

    /// A record without a genotype says so, and never that no record exists.
    #[test]
    fn no_call_says_what_was_there() {
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t./.\t.\t.\n", true),
            "no call|the gVCF record over the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t./.\t.\t.\n", "", false),
            "no call|the VCF record at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("chr1\t100\t100\tA\tG\t./.\t.\t.\n", "", true),
            "no call|the VCF record at the site has no genotype (GT ./.)"
        );
        assert_eq!(
            run("", "chr1\t100\t100\tA\tG,<*>\t0/1\t30\t20\tLowQual\n", true),
            "no call|the gVCF record over the site is not a reference call (GT 0/1, FILTER LowQual)"
        );
        assert_eq!(
            run("", "chr1\t90\t120\tA\t<*>\t0/.\t30\t.\n", true),
            "no call|the gVCF record over the site is not a reference call (GT 0/.)"
        );
    }

    #[test]
    fn multi_base_deletion_requires_full_span_gvcf_ref_coverage() {
        let del = "chr7\t1000\tACGTA\tA";
        // Anchor-only ref block followed by a no-call across the deleted bases.
        assert_eq!(
            run_at(
                del,
                "",
                "chr7\t990\t1000\tA\t<*>\t0/0\t50\t30\tPASS\n\
                 chr7\t1001\t1004\tC\t<*>\t./.\t0\t0\t.\n",
                true
            ),
            "no call|the gVCF record over the site has no genotype (GT ./.)"
        );
        // Anchor-only ref block with an uncovered gap over 1001-1004.
        let gap = run_at(
            del,
            "",
            "chr7\t990\t1000\tA\t<*>\t0/0\t50\t30\tPASS\n",
            true,
        );
        assert!(
            gap.starts_with("no call|"),
            "expected no call for partial gVCF coverage, got {gap:?}"
        );
        // Contiguous ref blocks spanning the full 1000-1004 deletion rule it out.
        assert_eq!(
            run_at(
                del,
                "",
                "chr7\t990\t1000\tA\t<*>\t0/0\t50\t30\tPASS\t30\n\
                 chr7\t1001\t1010\tC\t<*>\t0/0\t45\t28\tPASS\t28\n",
                true
            ),
            "ref|GQ 45 (gVCF block)"
        );
    }

    #[test]
    fn chrm_haploid_and_phased_haploid_calls_are_hemizygous_or_ref() {
        assert_eq!(
            run_at(
                "chrM\t1555\tA\tG",
                "chrM\t1555\t1555\tA\tG\t1\t99\t500\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 500"
        );
        assert_eq!(
            run_at(
                "chrM\t1555\tA\tG",
                "chrM\t1555\t1555\tA\tG\t0\t99\t500\n",
                "",
                true
            ),
            "ref|GQ 99, DP 500"
        );
        assert_eq!(
            run_at(
                "MT\t1555\tA\tG",
                "MT\t1555\t1555\tA\tG\t1\t99\t500\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 500"
        );
        assert_eq!(
            run_at(
                GLA,
                "chrX\t101399747\t101399747\tC\tT\t|1\t99\t30\n",
                "",
                true
            ),
            "hemizygous|GQ 99, DP 30"
        );
    }

    #[test]
    fn multi_base_deletion_with_overlapping_gvcf_alt_and_companion_ref_block_is_no_call() {
        let del = "chr7\t1000\tACGTA\tA";
        // Probe 3: earlier 0/1 deletion in gVCF plus companion 0/0 ref block covering the span.
        assert_eq!(
            run_at(
                del,
                "",
                "chr7\t998\t1004\tTTACGTA\tT\t0/1\t50\t30\tPASS\n\
                 chr7\t999\t1010\tT\t<*>\t0/0\t40\t28\tPASS\n",
                true
            ),
            "no call|the gVCF record over the site is not a reference call (GT 0/1)"
        );
    }

    /// A 1-bp site reads every gVCF record over it, not the first one: an
    /// upstream multi-base RefCall (a rejected deletion candidate) must not
    /// hide a filtered alt, a no-call or a weaker reference record at the site.
    #[test]
    fn one_base_site_reads_every_overlapping_gvcf_record() {
        let refcall = "chr1\t98\t103\tTTACGT\tT\t0/0\t50\t30\tRefCall\t30\n";
        assert_eq!(
            run(
                "",
                &format!("{refcall}chr1\t100\t100\tA\tG,<*>\t0/1\t30\t20\tLowQual\n"),
                true
            ),
            "no call|the gVCF record over the site is not a reference call (GT 0/1, FILTER LowQual)"
        );
        assert_eq!(
            run(
                "",
                &format!("{refcall}chr1\t100\t100\tA\t<*>\t./.\t.\t.\t.\n"),
                true
            ),
            "no call|the gVCF record over the site has no genotype (GT ./.)"
        );
        // Two reference records: the weaker one speaks.
        assert_eq!(
            run(
                "",
                &format!("{refcall}chr1\t100\t100\tA\t<*>\t0/0\t12\t30\t.\n"),
                true
            ),
            run("", "chr1\t100\t100\tA\t<*>\t0/0\t12\t30\t.\n", true)
        );
        // One record over the site reads as before.
        assert_eq!(
            run("", refcall, true),
            "ref (RefCall: alt reads seen, the model called reference)|GQ 50, DP 30, ALT T is not the queried allele"
        );
        // A selected RefCall keeps the depth warning from an overlapping shallow reference.
        assert_eq!(
            run(
                "",
                &format!("{refcall}chr1\t100\t100\tA\t<*>\t0/0\t45\t4\t.\n"),
                true
            ),
            "ref (RefCall: alt reads seen, the model called reference)|GQ 50, DP 30, ALT T is not the queried allele, below the depth floor of DP 10"
        );
        // Two overlapping RefCall records: the shallow one still supplies the depth warning.
        assert_eq!(
            run(
                "",
                &format!("{refcall}chr1\t100\t100\tA\tG,<*>\t0/0\t60\t4\tRefCall\n"),
                true
            ),
            "ref (RefCall: alt reads seen, the model called reference)|GQ 50, DP 30, ALT T is not the queried allele, below the depth floor of DP 10"
        );
    }
}
