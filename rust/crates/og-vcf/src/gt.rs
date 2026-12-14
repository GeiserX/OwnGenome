use smallvec::SmallVec;

/// The share of alternate reads (AD) a called genotype should show.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Balance {
    /// One reference and one alternate allele: about half.
    Het,
    /// Every allele is alternate (`1/1`, `1/2`, or a haploid `1` on chrX or
    /// chrY of a male from a caller run with ploidy 1): nearly all.
    AllAlt,
}

/// A genotype (FORMAT/GT).
///
/// `alleles` holds each allele index, `None` for `.`. `phased` is true when
/// every separator is `|`: `0|1` and VCF 4.4's haploid `|1` are phased; `0/1`,
/// `0|1/2` and a haploid `1` are not.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Gt {
    pub alleles: SmallVec<[Option<u32>; 2]>,
    pub phased: bool,
}

impl Gt {
    /// Reads a GT value; `None` when it is not one (an empty value, a
    /// separator with no allele after it, an allele that is not a number).
    pub fn parse(s: &[u8]) -> Option<Gt> {
        let mut alleles = SmallVec::new();
        let mut seps = 0usize;
        let mut phased_seps = 0usize;
        // VCF 4.4 allows a phase sign before the first allele.
        let mut rest = s;
        if let Some((&c, after)) = rest.split_first()
            && (c == b'|' || c == b'/')
        {
            seps += 1;
            phased_seps += usize::from(c == b'|');
            rest = after;
        }
        loop {
            let end = rest
                .iter()
                .position(|&c| c == b'/' || c == b'|')
                .unwrap_or(rest.len());
            alleles.push(allele(&rest[..end])?);
            let Some(&sep) = rest.get(end) else {
                break;
            };
            seps += 1;
            phased_seps += usize::from(sep == b'|');
            rest = &rest[end + 1..];
        }
        Some(Gt {
            alleles,
            phased: seps > 0 && phased_seps == seps,
        })
    }

    /// Both allele indexes of a complete diploid call, in genotype order.
    pub fn called_diploid(&self) -> Option<[u32; 2]> {
        match self.alleles.as_slice() {
            [Some(a), Some(b)] => Some([*a, *b]),
            _ => None,
        }
    }

    /// The alt-read share this call should show; `None` when it has no
    /// alternate allele, is partial, or is neither diploid nor haploid.
    /// The one rule behind `PGP_CALL` and the report's call check.
    pub fn balance(&self) -> Option<Balance> {
        match self.alleles.as_slice() {
            [Some(a), Some(b)] if (*a == 0) != (*b == 0) => Some(Balance::Het),
            [Some(a), Some(b)] if *a != 0 && *b != 0 => Some(Balance::AllAlt),
            [Some(a)] if *a != 0 => Some(Balance::AllAlt),
            _ => None,
        }
    }

    /// Alternate copies in a complete diploid genotype at a biallelic site.
    pub fn biallelic_diploid_alt_copies(&self) -> Option<u8> {
        let [a, b] = self.called_diploid()?;
        (a <= 1 && b <= 1).then(|| (a + b) as u8)
    }

    /// An observed allele and an unread copy in the same genotype.
    pub fn is_partial(&self) -> bool {
        self.alleles.iter().any(Option::is_none) && self.alleles.iter().any(Option::is_some)
    }
}

fn allele(s: &[u8]) -> Option<Option<u32>> {
    if s == b"." {
        return Some(None);
    }
    if s.is_empty() || !s.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(s).ok()?.parse().ok().map(Some)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gt(s: &str) -> Option<(Vec<Option<u32>>, bool)> {
        Gt::parse(s.as_bytes()).map(|g| (g.alleles.to_vec(), g.phased))
    }

    #[test]
    fn dose_is_independent_of_phase_and_requires_both_alleles() {
        for (text, expected) in [
            ("0/0", Some(0)),
            ("|0/1", Some(1)),
            ("/0|1", Some(1)),
            ("/1|1", Some(2)),
            ("1|1", Some(2)),
            ("1/.", None),
            ("1/2", None),
            ("|1", None),
        ] {
            let gt = Gt::parse(text.as_bytes()).unwrap();
            assert_eq!(gt.biallelic_diploid_alt_copies(), expected, "{text}");
        }
        assert!(Gt::parse(b"1/.").unwrap().is_partial());
        assert!(!Gt::parse(b"./.").unwrap().is_partial());
        assert!(!Gt::parse(b"/0|1").unwrap().phased);
    }

    #[test]
    fn balance_rule_covers_haploid_alt_calls() {
        for (text, expected) in [
            ("0/1", Some(Balance::Het)),
            ("/1|0", Some(Balance::Het)),
            ("1/1", Some(Balance::AllAlt)),
            ("1/2", Some(Balance::AllAlt)),
            ("1", Some(Balance::AllAlt)),
            ("|2", Some(Balance::AllAlt)),
            ("0/0", None),
            ("0", None),
            ("1/.", None),
            (".", None),
            ("0/1/1", None),
        ] {
            assert_eq!(
                Gt::parse(text.as_bytes()).unwrap().balance(),
                expected,
                "{text}"
            );
        }
    }

    #[test]
    fn genotypes() {
        assert_eq!(gt("0/1"), Some((vec![Some(0), Some(1)], false)));
        assert_eq!(gt("0|1"), Some((vec![Some(0), Some(1)], true)));
        assert_eq!(gt("1|0/2"), Some((vec![Some(1), Some(0), Some(2)], false)));
        assert_eq!(gt("./."), Some((vec![None, None], false)));
        assert_eq!(gt(".|."), Some((vec![None, None], true)));
        assert_eq!(gt("1/."), Some((vec![Some(1), None], false)));
        assert_eq!(gt("1"), Some((vec![Some(1)], false)));
        assert_eq!(gt("."), Some((vec![None], false)));
        assert_eq!(gt("|1"), Some((vec![Some(1)], true)));
        assert_eq!(gt("/0|1"), Some((vec![Some(0), Some(1)], false)));
        assert_eq!(gt("12|300"), Some((vec![Some(12), Some(300)], true)));
        for bad in [
            "",
            "/",
            "0/",
            "0//1",
            "a/1",
            "-1/0",
            "0/+1",
            "4294967296/0",
            "0 /1",
        ] {
            assert_eq!(gt(bad), None, "{bad:?}");
        }
    }
}
