//! Which haplotype a record's ALT allele sits on, as far as its genotype
//! can say.
//!
//! Two records can be one allele when their signatures are equal: phased
//! (`|`) with the same alleles in the same phase set (FORMAT/PS, or none on
//! both), or unphased with the same GT, `0/1` and `1/0` being one het call.
//! A phased missing allele counts as "no ALT here" (`1|.` matches `1|0`);
//! an unphased one gives no signature, and nor does a GT with no ALT.
//! A record with per-allele phase sets (FORMAT/PSL, VCF 4.4 and later) is
//! read as unphased: its `|` holds only within each allele's own set, and
//! two records can name different sets, so their ALTs may sit on different
//! copies ([`unphased_by_psl`]).
//! A complete hom alt part (`1/1`, `1|1`, every allele the same ALT, none
//! missing) carries its ALT on every copy, so it is one allele with a part
//! of the same ploidy on whatever copies that part names ([`Hap::joins`]).
//!
//! A combined record is only as sure as its weakest part: [`weakest`] gives
//! the GQ and the DP it carries, so `og clinvar hits` and the reports judge
//! it against the call floor as they judge a single call.

use og_vcf::Gt;

use crate::text::{cmp_digits, cmp_quality, is_digits, is_quality, nth, split};

/// A genotype that carries an ALT allele on a haplotype the GT can name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Hap {
    /// The phase set (`.` without FORMAT/PS) and the alleles joined by `|`,
    /// a missing one written `0`.
    Phased { ps: Vec<u8>, alleles: Vec<u8> },
    /// The GT, with a two-allele het written low allele first.
    Unphased(Vec<u8>),
}

/// The value of FORMAT key `key` in the sample column: the last one when
/// the key repeats (`first` false), or the first.
fn format_value<'a>(fmt: &[u8], smp: &'a [u8], key: &[u8], first: bool) -> Option<&'a [u8]> {
    let f = split(fmt, b':');
    let s = split(smp, b':');
    let mut found = None;
    for (i, k) in f.iter().enumerate() {
        if *k == key && i < s.len() {
            found = Some(s[i]);
            if first {
                break;
            }
        }
    }
    found
}

/// The GT of a record (the first GT key), or empty.
pub fn gt_of<'a>(fmt: &[u8], smp: &'a [u8]) -> &'a [u8] {
    format_value(fmt, smp, b"GT", true).unwrap_or(b"")
}

/// A call's FORMAT value `key` (GQ or DP) as `og clinvar hits` reads it:
/// the last such key's value when it is a whole number, or for GQ a number
/// with a fraction ([`is_quality`]), else none.
pub fn metric<'a>(fmt: &[u8], smp: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    format_value(fmt, smp, key, false).filter(|v| {
        if key == b"GQ" {
            is_quality(v)
        } else {
            is_digits(v)
        }
    })
}

/// How the VCF header defines one metric (GQ or DP).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Declared {
    /// A `##FORMAT` line defines it as a whole number (`Type=Integer`).
    Integer,
    /// A `##FORMAT` line defines GQ as a decimal (`Type=Float`, as FreeBayes
    /// writes it), which [`metric`] reads. A caller may define it and write
    /// it on no call (FreeBayes without `-=`), so it is measured only where
    /// a part has it.
    Float,
    /// A `##FORMAT` line defines it with another type, such as a
    /// `Type=Float` DP: a call without a value for it is not judged on it.
    Other,
    /// No `##FORMAT` line defines it.
    Absent,
}

impl Declared {
    /// The definition a `##` header line gives `key`, if it is the
    /// `##FORMAT` line of that key: its `Type` field, read outside quotes,
    /// so a `Description` that mentions `Type=Integer` is not taken for it.
    pub fn of_line(line: &[u8], key: &[u8]) -> Option<Declared> {
        let head = [&b"##FORMAT=<ID="[..], key, b","].concat();
        let rest = line.strip_prefix(&head[..])?;
        let (mut quoted, mut start) = (false, 0);
        for (i, &c) in rest.iter().enumerate() {
            match c {
                b'"' => quoted = !quoted,
                b',' | b'>' if !quoted => {
                    let field = &rest[start..i];
                    if field == b"Type=Integer" {
                        return Some(Declared::Integer);
                    }
                    if key == b"GQ" && field == b"Type=Float" {
                        return Some(Declared::Float);
                    }
                    start = i + 1;
                }
                _ => {}
            }
        }
        Some(Declared::Other)
    }
}

/// The value of one metric (GQ or DP) on the combined record of parts with
/// values `a` and `b` ([`metric`]): the lower of the two, a GQ of `12.5`
/// below one of `35`. A part with no value counts as `0` when the header
/// defines the metric as a whole number (`Type=Integer`), or defines GQ as
/// a decimal (`Type=Float`) or no type for the metric while the other part
/// has it: nothing measured supports that part. When the header defines the
/// metric with another type, a part without a value gives the combined
/// record no value, as `og clinvar hits` judges no such single call on it.
/// A metric neither part has, and no `Type=Integer` line defines, stays off.
pub fn weakest(a: Option<&[u8]>, b: Option<&[u8]>, declared: Declared) -> Option<Vec<u8>> {
    match (a, b, declared) {
        (Some(x), Some(y), _) => Some(if cmp_quality(x, y).is_le() { x } else { y }.to_vec()),
        (None, None, Declared::Integer) => Some(b"0".to_vec()),
        (None, None, _) | (_, _, Declared::Other) => None,
        _ => Some(b"0".to_vec()),
    }
}

/// Whether the record gives per-allele phase sets (a FORMAT/PSL value
/// other than missing). The join does not read them, so such a record's
/// `|` does not say which copy its ALT shares with another record's.
pub fn unphased_by_psl(fmt: &[u8], smp: &[u8]) -> bool {
    format_value(fmt, smp, b"PSL", false)
        .is_some_and(|v| split(v, b',').iter().any(|s| !s.is_empty() && *s != b"."))
}

/// The GT a hit's combined-allele note reads its phase from: the GT, with
/// `|` written `/` when the record gives per-allele phase sets
/// ([`unphased_by_psl`]), so the note says the parts may sit on different
/// haplotypes, as it does for an unphased call.
pub fn note_gt(fmt: &[u8], smp: &[u8]) -> Vec<u8> {
    let gt = gt_of(fmt, smp);
    if unphased_by_psl(fmt, smp) {
        gt.iter()
            .map(|&c| if c == b'|' { b'/' } else { c })
            .collect()
    } else {
        gt.to_vec()
    }
}

impl Hap {
    /// The signature of a record's FORMAT and sample columns.
    pub fn of(fmt: &[u8], smp: &[u8]) -> Option<Hap> {
        let gt = format_value(fmt, smp, b"GT", false).unwrap_or(b"");
        let ps = format_value(fmt, smp, b"PS", false).unwrap_or(b".");
        if !gt.iter().any(|c| (b'1'..=b'9').contains(c)) {
            return None;
        }
        if gt.contains(&b'|') {
            if gt.contains(&b'/') {
                return None;
            }
            if unphased_by_psl(fmt, smp) {
                let gt: Vec<u8> = gt
                    .iter()
                    .map(|&c| if c == b'|' { b'/' } else { c })
                    .collect();
                return Hap::of(b"GT", &gt);
            }
            let mut alleles = Vec::with_capacity(gt.len());
            for (i, a) in split(gt, b'|').into_iter().enumerate() {
                if !(is_digits(a) || a == b".") {
                    return None;
                }
                if i > 0 {
                    alleles.push(b'|');
                }
                alleles.extend_from_slice(if a == b"." { b"0" } else { a });
            }
            return Some(Hap::Phased {
                ps: ps.to_vec(),
                alleles,
            });
        }
        if gt.iter().any(|&c| !(c.is_ascii_digit() || c == b'/')) || Gt::parse(gt).is_none() {
            return None;
        }
        // VCF 4.4 can write the unphased sign before the first allele too.
        let gt = gt.strip_prefix(b"/").unwrap_or(gt);
        let a = split(gt, b'/');
        if a.len() == 2 && cmp_digits(a[0], a[1]).is_gt() {
            return Some(Hap::Unphased([a[1], b"/", a[0]].concat()));
        }
        Some(Hap::Unphased(gt.to_vec()))
    }

    /// The alleles of the signature and the separator between them.
    fn alleles(&self) -> (&[u8], u8) {
        match self {
            Hap::Phased { alleles, .. } => (alleles, b'|'),
            Hap::Unphased(gt) => (gt, b'/'),
        }
    }

    /// The number of copies the GT names.
    fn ploidy(&self) -> usize {
        let (a, sep) = self.alleles();
        split(a, sep).len()
    }

    /// The hom alt of the signature, every copy the same ALT and none
    /// missing (a phased missing allele is written `0`), as `1/1`; else none.
    fn hom_alt(&self) -> Option<Vec<u8>> {
        let (a, sep) = self.alleles();
        let a = split(a, sep);
        let hom = a.len() >= 2
            && is_digits(a[0])
            && a[0].iter().any(|&c| c != b'0')
            && a.iter().all(|x| *x == a[0]);
        hom.then(|| a.join(&b'/'))
    }

    /// The signature of the combined allele of two parts with these
    /// signatures, or none when they cannot be one allele: equal signatures
    /// give their own; a hom alt part and a part of the same ploidy give the
    /// other part's, phase set included, since the hom ALT sits on every copy
    /// (two hom alts give the hom, unphased, as no phase set is needed).
    pub fn joins(&self, other: &Hap) -> Option<Hap> {
        if self == other {
            return Some(self.clone());
        }
        if self.ploidy() != other.ploidy() {
            return None;
        }
        match (self.hom_alt(), other.hom_alt()) {
            (Some(h), Some(_)) => Some(Hap::Unphased(h)),
            (Some(_), None) => Some(other.clone()),
            (None, Some(_)) => Some(self.clone()),
            (None, None) => None,
        }
    }

    /// Whether one of two parts that can be one allele ([`Hap::joins`]) is a
    /// complete hom alt. Its ALT is on every copy, so the two ALTs share one
    /// whatever the phase of the other part.
    pub fn shares_a_copy(&self, other: &Hap) -> bool {
        self.ploidy() == other.ploidy() && (self.hom_alt().is_some() || other.hom_alt().is_some())
    }

    /// The GT of the record joining parts with GTs `g1` and `g2`: the
    /// signature's alleles, with `.` on a haplotype where either part is
    /// missing (not called there, or the other ALT of a split record).
    pub fn joined_gt(&self, g1: &[u8], g2: &[u8]) -> Vec<u8> {
        match self {
            Hap::Unphased(gt) => gt.clone(),
            Hap::Phased { alleles, .. } => {
                let (a, b) = (split(g1, b'|'), split(g2, b'|'));
                let mut out = Vec::with_capacity(alleles.len());
                for (i, m) in split(alleles, b'|').into_iter().enumerate() {
                    if i > 0 {
                        out.push(b'|');
                    }
                    let missing = nth(&a, i + 1) == b"." || nth(&b, i + 1) == b".";
                    out.extend_from_slice(if m == b"0" && missing { b"." } else { m });
                }
                out
            }
        }
    }

    /// The FORMAT and sample columns of a joined record with GT `gt`:
    /// `GT`, then `PS` for a phased pair in a named phase set, then `GQ`
    /// and `DP` when the record has them (from [`weakest`]).
    pub fn format_columns(
        &self,
        gt: &[u8],
        gq: Option<&[u8]>,
        dp: Option<&[u8]>,
    ) -> (Vec<u8>, Vec<u8>) {
        let (mut fmt, mut smp) = (b"GT".to_vec(), gt.to_vec());
        let ps = match self {
            Hap::Phased { ps, .. } if ps.as_slice() != b"." => Some(ps.as_slice()),
            _ => None,
        };
        for (key, value) in [(&b"PS"[..], ps), (b"GQ", gq), (b"DP", dp)] {
            if let Some(v) = value {
                fmt.extend([&b":"[..], key].concat());
                smp.extend([&b":"[..], v].concat());
            }
        }
        (fmt, smp)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sig(fmt: &str, smp: &str) -> Option<Hap> {
        Hap::of(fmt.as_bytes(), smp.as_bytes())
    }

    #[test]
    fn het_calls_written_either_way_are_one_signature() {
        assert_eq!(sig("GT", "1/0"), sig("GT", "0/1"));
        assert_eq!(sig("GT", "1/0"), Some(Hap::Unphased(b"0/1".to_vec())));
        assert_ne!(sig("GT", "0/1"), sig("GT", "1/1"));
        assert_eq!(sig("GT", "1"), Some(Hap::Unphased(b"1".to_vec())));
        // VCF 4.4 can write the sign before the first allele too.
        assert_eq!(sig("GT", "/0/1"), sig("GT", "0/1"));
        assert_eq!(sig("GT", "/1/1"), sig("GT", "1/1"));
        assert_ne!(sig("GT", "0/0/1"), sig("GT", "0/1"));
    }

    #[test]
    fn what_gives_no_signature() {
        for (f, s) in [
            ("GT", "0/0"),
            ("GT", "./1"),
            ("GT", "0|1/1"),
            ("GT", "x|1"),
            ("GT", "0//1"),
            ("GT", "0/1/"),
            ("GT", "/"),
            ("DP", "1"),
            ("GT", ""),
        ] {
            assert_eq!(sig(f, s), None, "{f} {s}");
        }
    }

    #[test]
    fn per_allele_phase_sets_read_as_unphased() {
        // Two 0|1 calls whose ALTs sit in different per-allele sets: no
        // shared phased signature, the unphased het each GT allows.
        let het = Some(Hap::Unphased(b"0/1".to_vec()));
        assert_eq!(sig("GT:PSL", "0|1:.,7"), het);
        assert_eq!(sig("GT:PSL", "0|1:.,8"), het);
        assert_eq!(sig("GT:PS:PSL", "1|0:7:7,."), het);
        assert_eq!(
            sig("GT:PSL", "1|1:7,7"),
            Some(Hap::Unphased(b"1/1".to_vec()))
        );
        // A missing allele unphased gives no signature, as `./1` does.
        assert_eq!(sig("GT:PSL", ".|1:.,7"), None);
        // A PSL of missing values only gives no sets: the GT is read as is.
        assert_eq!(sig("GT:PSL", "0|1:.,."), sig("GT", "0|1"));
        assert_eq!(note_gt(b"GT:PSL", b"0|1:.,7"), b"0/1");
        assert_eq!(note_gt(b"GT:PS", b"0|1:7"), b"0|1");
        assert_eq!(note_gt(b"GT:PSL", b"0|1:.,."), b"0|1");
    }

    #[test]
    fn phase_sets_and_missing_alleles() {
        assert_eq!(sig("GT:PS", "1|.:7"), sig("GT:PS", "1|0:7"));
        assert_ne!(sig("GT:PS", "1|0:7"), sig("GT:PS", "1|0:8"));
        assert_ne!(sig("GT:PS", "1|0:7"), sig("GT:PS", "0|1:7"));
        let h = sig("GT:PS", "1|.:7").unwrap();
        assert_eq!(h.joined_gt(b"1|.", b"1|0"), b"1|.");
        assert_eq!(h.joined_gt(b"1|0", b"1|0"), b"1|0");
        assert_eq!(
            h.format_columns(b"1|.", None, None),
            (b"GT:PS".to_vec(), b"1|.:7".to_vec())
        );
        let p = sig("GT", "0|1").unwrap();
        assert_eq!(
            p.format_columns(b"0|1", None, None),
            (b"GT".to_vec(), b"0|1".to_vec())
        );
        assert_eq!(
            h.format_columns(b"1|0", Some(b"3"), Some(b"2")),
            (b"GT:PS:GQ:DP".to_vec(), b"1|0:7:3:2".to_vec())
        );
        assert_eq!(
            p.format_columns(b"0|1", None, Some(b"0")),
            (b"GT:DP".to_vec(), b"0|1:0".to_vec())
        );
    }

    #[test]
    fn a_hom_alt_part_joins_any_part_of_its_ploidy() {
        let j = |a: (&str, &str), b: (&str, &str)| {
            sig(a.0, a.1).unwrap().joins(&sig(b.0, b.1).unwrap())
        };
        let het = Some(Hap::Unphased(b"0/1".to_vec()));
        assert_eq!(j(("GT", "1/1"), ("GT", "0/1")), het);
        assert_eq!(j(("GT", "1/0"), ("GT", "1/1")), het);
        assert_eq!(j(("GT", "0/1"), ("GT", "0/1")), het);
        assert_eq!(j(("GT", "1|1"), ("GT:PS", "0|1:7")), sig("GT:PS", "0|1:7"));
        assert_eq!(
            j(("GT:PS", "1|0:7"), ("GT:PS", "1|1:8")),
            sig("GT:PS", "1|0:7")
        );
        assert_eq!(j(("GT", "1/1"), ("GT:PS", ".|1:7")), sig("GT:PS", "0|1:7"));
        assert_eq!(
            j(("GT:PS", "1|1:7"), ("GT", "1/1")),
            Some(Hap::Unphased(b"1/1".to_vec()))
        );
        // Not one allele: opposite copies, another ploidy, two hets of
        // which one is phased, a phased half call is no hom.
        assert_eq!(j(("GT:PS", "0|1:7"), ("GT:PS", "1|0:7")), None);
        assert_eq!(j(("GT", "1/1"), ("GT", "1")), None);
        assert_eq!(j(("GT", "0/1"), ("GT:PS", "0|1:7")), None);
        assert_eq!(j(("GT:PS", "1|.:7"), ("GT:PS", "0|1:7")), None);
    }

    #[test]
    fn a_combined_record_takes_the_weaker_part() {
        use Declared::{Absent, Float, Integer, Other};
        let w = |a: Option<&[u8]>, b: Option<&[u8]>, d| weakest(a, b, d);
        assert_eq!(w(Some(b"40"), Some(b"9"), Integer), Some(b"9".to_vec()));
        assert_eq!(w(Some(b"9"), Some(b"40"), Absent), Some(b"9".to_vec()));
        assert_eq!(w(Some(b"9"), Some(b"40"), Other), Some(b"9".to_vec()));
        assert_eq!(w(Some(b"010"), Some(b"9"), Integer), Some(b"9".to_vec()));
        assert_eq!(
            w(Some(b"35.0"), Some(b"12.5"), Other),
            Some(b"12.5".to_vec())
        );
        assert_eq!(w(Some(b"9"), Some(b"12.5"), Other), Some(b"9".to_vec()));
        assert_eq!(w(Some(b"40"), None, Integer), Some(b"0".to_vec()));
        assert_eq!(w(Some(b"40"), None, Absent), Some(b"0".to_vec()));
        assert_eq!(w(None, Some(b"40"), Absent), Some(b"0".to_vec()));
        assert_eq!(w(Some(b"40"), None, Other), None);
        assert_eq!(w(None, None, Integer), Some(b"0".to_vec()));
        assert_eq!(w(None, None, Absent), None);
        // A Float GQ: a part without one beside a weak 12.5 counts as 0, so
        // the combined record stays weak; with none on either part (a
        // caller that defines it and writes none), it stays off.
        assert_eq!(w(Some(b"12.5"), None, Float), Some(b"0".to_vec()));
        assert_eq!(w(None, Some(b"35.0"), Float), Some(b"0".to_vec()));
        assert_eq!(
            w(Some(b"35.0"), Some(b"12.5"), Float),
            Some(b"12.5".to_vec())
        );
        assert_eq!(w(None, None, Float), None);
        assert_eq!(w(None, None, Other), None);
    }

    #[test]
    fn a_metric_is_whole_numbers_only_when_typed_integer() {
        let d = |l: &str, k: &str| Declared::of_line(l.as_bytes(), k.as_bytes());
        let int = "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">";
        let float = "##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"q\">";
        assert_eq!(d(int, "GQ"), Some(Declared::Integer));
        // GQ is read as a decimal too, so a Float GQ is measured where a
        // part has it; a Float DP is not, as DP is read as a whole number.
        assert_eq!(d(float, "GQ"), Some(Declared::Float));
        assert_eq!(
            d("##FORMAT=<ID=DP,Number=1,Type=Float>", "DP"),
            Some(Declared::Other)
        );
        assert_eq!(d(int, "DP"), None);
        assert_eq!(d("##INFO=<ID=GQ,Number=1,Type=Integer>", "GQ"), None);
        assert_eq!(d("##FORMAT=<ID=GQX,Number=1,Type=Integer>", "GQ"), None);
        let said = "##FORMAT=<ID=GQ,Number=1,Type=String,Description=\"was Type=Integer,\">";
        assert_eq!(d(said, "GQ"), Some(Declared::Other));
        let last = "##FORMAT=<ID=DP,Description=\"Depth\",Type=Integer>";
        assert_eq!(d(last, "DP"), Some(Declared::Integer));
        assert_eq!(
            d("##FORMAT=<ID=DP,Type=IntegerX>", "DP"),
            Some(Declared::Other)
        );
    }

    #[test]
    fn metrics_are_whole_numbers_or_nothing() {
        let m = |f: &str, s: &str, k: &str| {
            metric(f.as_bytes(), s.as_bytes(), k.as_bytes()).map(<[u8]>::to_vec)
        };
        assert_eq!(m("GT:GQ:DP", "0/1:3:2", "GQ"), Some(b"3".to_vec()));
        assert_eq!(m("GT:GQ:DP", "0/1:3:2", "DP"), Some(b"2".to_vec()));
        assert_eq!(m("GT:GQ", "0/1:.", "GQ"), None);
        assert_eq!(m("GT:GQ", "0/1:4.5", "GQ"), Some(b"4.5".to_vec()));
        assert_eq!(m("GT:DP", "0/1:4.5", "DP"), None);
        // VCF Float syntax, as bcftools re-encodes it: an exponent, a bare
        // fraction or a bare point is a value.
        for good in ["2.5e-05", "1e3", "4.", ".5", "+7"] {
            assert_eq!(
                m("GT:GQ", &format!("0/1:{good}"), "GQ"),
                Some(good.as_bytes().to_vec()),
                "{good}"
            );
        }
        for bad in [
            "-1", "-2.5e-05", "nan", "NaN", "inf", "Inf", "1e400", " 5", ".",
        ] {
            assert_eq!(m("GT:GQ", &format!("0/1:{bad}"), "GQ"), None, "{bad}");
        }
        assert_eq!(m("GT:GQ", "0/1", "GQ"), None);
        assert_eq!(m("GT", "0/1", "DP"), None);
    }
}
