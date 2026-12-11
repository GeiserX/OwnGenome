//! The genotype rule: somalier's verdict on two sketches.
//!
//! `somalier relate` (0.3.7, `versions.env`) writes a pairs table whose
//! header starts `#sample_a sample_b relatedness ...` and ends with `n`,
//! the sites both samples genotyped. Relatedness is about 1 for one person
//! and about 0.5 for first-degree relatives (Pedersen et al. 2020,
//! Genome Medicine 12:62). Same person: relatedness of at least
//! [`SAME_PERSON`] over at least [`MIN_IDENTITY_SITES`] sites, the cutoffs
//! the sample QC section uses, and at least [`MIN_IDENTITY_HETS`] hets on
//! each side (`hets_a`, `hets_b`), which `--unknown` cannot make up. Fewer
//! cannot tell. Two people also need the sides to share at most
//! [`MAX_SHARED_HETS_DIFFERENT`] of the sparser side's hets (`shared_hets`):
//! more is one person's files that cover different sites, which
//! `--unknown` scores low.

use crate::{
    IdentityError, MAX_SHARED_HETS_DIFFERENT, MIN_IDENTITY_HETS, MIN_IDENTITY_SITES, SAME_PERSON,
    Unsure,
};

/// What an input's sketch can say about a site where the person carries
/// no alternate allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// BAM, CRAM or gVCF: hom-ref is known.
    Dense,
    /// A whole-genome variants-only VCF: an absent site is hom-ref, but
    /// somalier reads it as unknown unless `relate --unknown`.
    WgsVcf,
    /// An exome variants-only VCF: an absent site may be uncovered.
    ExomeVcf,
    /// chip-to-vcf's output: most sites are not on the array.
    Chip,
}

impl Kind {
    pub fn as_str(self) -> &'static str {
        match self {
            Kind::Dense => "dense",
            Kind::WgsVcf => "wgs-vcf",
            Kind::ExomeVcf => "exome-vcf",
            Kind::Chip => "chip",
        }
    }

    pub fn parse(s: &str) -> Option<Kind> {
        match s {
            "dense" => Some(Kind::Dense),
            "wgs-vcf" => Some(Kind::WgsVcf),
            "exome-vcf" => Some(Kind::ExomeVcf),
            "chip" => Some(Kind::Chip),
            _ => None,
        }
    }

    /// Too sparse for any comparison: an absent site is not hom-ref.
    pub fn sparse(self) -> bool {
        matches!(self, Kind::ExomeVcf | Kind::Chip)
    }
}

/// How `somalier relate` compares two sketches.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// Both dense: relate as it is.
    Plain,
    /// A whole-genome variants-only VCF on either side: `relate --unknown`,
    /// as somalier's README asks for single-sample VCFs. Without it `ibs0`
    /// is 0 between two such VCFs and relatedness inflates.
    Unknown,
    /// An exome or chip VCF on either side: no comparison can settle it.
    Cannot,
}

impl Method {
    pub fn of(a: Kind, b: Kind) -> Method {
        if a.sparse() || b.sparse() {
            Method::Cannot
        } else if a == Kind::Dense && b == Kind::Dense {
            Method::Plain
        } else {
            Method::Unknown
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Method::Plain => "plain",
            Method::Unknown => "unknown",
            Method::Cannot => "none",
        }
    }
}

/// What two sketches say.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Verdict {
    Same {
        relatedness: f64,
        sites: i128,
    },
    Different {
        relatedness: f64,
        sites: i128,
    },
    /// `why`: too few sites or hets, or the coverage differs.
    Inconclusive {
        sites: i128,
        why: Unsure,
    },
}

impl Verdict {
    /// `hets`: the fewer of the two sides' het counts; `shared`: the hets
    /// both sides hold.
    pub fn from_values(relatedness: f64, sites: i128, hets: i128, shared: i128) -> Verdict {
        if sites < MIN_IDENTITY_SITES || !relatedness.is_finite() {
            Verdict::Inconclusive {
                sites,
                why: Unsure::Sites(sites),
            }
        } else if hets < MIN_IDENTITY_HETS {
            Verdict::Inconclusive {
                sites,
                why: Unsure::Hets(hets),
            }
        } else if relatedness >= SAME_PERSON {
            Verdict::Same { relatedness, sites }
        } else if shared as f64 > MAX_SHARED_HETS_DIFFERENT * hets as f64 {
            Verdict::Inconclusive {
                sites,
                why: Unsure::Coverage {
                    shared: i64::try_from(shared).unwrap_or(i64::MAX),
                    hets: i64::try_from(hets).unwrap_or(i64::MAX),
                },
            }
        } else {
            Verdict::Different { relatedness, sites }
        }
    }

    pub fn word(&self) -> &'static str {
        match self {
            Verdict::Same { .. } => "same",
            Verdict::Different { .. } => "different",
            Verdict::Inconclusive { .. } => "inconclusive",
        }
    }

    pub fn sites(&self) -> i128 {
        match *self {
            Verdict::Same { sites, .. }
            | Verdict::Different { sites, .. }
            | Verdict::Inconclusive { sites, .. } => sites,
        }
    }

    /// Why an inconclusive verdict could not decide; none for the others.
    pub fn unsure(&self) -> Option<Unsure> {
        match *self {
            Verdict::Inconclusive { why, .. } => Some(why),
            _ => None,
        }
    }
}

/// The verdict of the one pair in a `somalier relate` pairs table.
pub fn from_pairs(text: &str) -> Result<Verdict, IdentityError> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header = lines
        .next()
        .ok_or_else(|| IdentityError::Io("the somalier pairs table is empty".into()))?;
    let cols: Vec<&str> = header.trim_start_matches('#').split('\t').collect();
    let at = |name: &str| {
        cols.iter().position(|c| *c == name).ok_or_else(|| {
            IdentityError::Io(format!("the somalier pairs table has no '{name}' column"))
        })
    };
    let (rel_at, n_at) = (at("relatedness")?, at("n")?);
    let (ha_at, hb_at, sh_at) = (at("hets_a")?, at("hets_b")?, at("shared_hets")?);
    let rows: Vec<&str> = lines.collect();
    if rows.len() != 1 {
        return Err(IdentityError::Io(format!(
            "the somalier pairs table has {} pairs; one was expected",
            rows.len()
        )));
    }
    let cells: Vec<&str> = rows[0].split('\t').collect();
    let cell = |i: usize| {
        cells
            .get(i)
            .copied()
            .ok_or_else(|| IdentityError::Io("a short row in the somalier pairs table".into()))
    };
    let relatedness: f64 = cell(rel_at)?.trim().parse().map_err(|_| {
        IdentityError::Io("an unreadable relatedness in the somalier pairs table".into())
    })?;
    let sites: i128 = cell(n_at)?.trim().parse().map_err(|_| {
        IdentityError::Io("an unreadable site count in the somalier pairs table".into())
    })?;
    let hets = |i: usize| -> Result<i128, IdentityError> {
        cell(i)?.trim().parse().map_err(|_| {
            IdentityError::Io("an unreadable het count in the somalier pairs table".into())
        })
    };
    Ok(Verdict::from_values(
        relatedness,
        sites,
        hets(ha_at)?.min(hets(hb_at)?),
        hets(sh_at)?,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pairs table as somalier 0.3.7 writes it (relate.nim:177).
    /// Shared hets follow the relatedness, as for fully covered files.
    fn pairs(rel: &str, n: &str) -> String {
        let shared = rel
            .parse::<f64>()
            .map_or(0, |r| (2000.0 * r.clamp(0.0, 1.0)) as i64);
        table(rel, n, 2000, 2010, shared)
    }

    fn table(rel: &str, n: &str, hets_a: i64, hets_b: i64, shared: i64) -> String {
        format!(
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n\
             a\tb\t{rel}\t0\t5000\t0.99\t{hets_a}\t{hets_b}\t{}\t{shared}\t900\t905\t899\t{n}\t0\t200\t-1\n",
            hets_a + hets_b
        )
    }

    #[test]
    fn a_mismatch_needs_files_that_cover_the_same_sites() {
        // One person, one file covering half the other's sites (relate
        // --unknown reads the rest as hom-ref): 500 shared hets of 500 and
        // 1,000, relatedness about 0.67. Not two people: cannot tell.
        let v = from_pairs(&table("0.667", "17766", 500, 1000, 500)).unwrap();
        assert_eq!(
            v.unsure(),
            Some(Unsure::Coverage {
                shared: 500,
                hets: 500
            })
        );
        // One person, partly overlapping files: each holds hets the other
        // does not cover, and 90% of the sparser side's are shared.
        let v = from_pairs(&table("0.75", "17766", 1600, 1700, 1440)).unwrap();
        assert!(matches!(v.unsure(), Some(Unsure::Coverage { .. })), "{v:?}");
        // Two unrelated people on the same partly overlapping files: the
        // hets they both cover disagree, so few are shared.
        assert!(matches!(
            from_pairs(&table("0.04", "17766", 1600, 1700, 520)).unwrap(),
            Verdict::Different { .. }
        ));
        // Siblings share about two thirds: still two people.
        assert!(matches!(
            from_pairs(&table("0.52", "6412", 2400, 2380, 1500)).unwrap(),
            Verdict::Different { .. }
        ));
        // The line: 80% of the sparser side's hets.
        assert!(matches!(
            Verdict::from_values(0.5, 6000, 1000, 800),
            Verdict::Different { .. }
        ));
        assert!(matches!(
            Verdict::from_values(0.5, 6000, 1000, 801),
            Verdict::Inconclusive { .. }
        ));
        assert_eq!(MAX_SHARED_HETS_DIFFERENT, 0.8);
    }

    #[test]
    fn one_person_relatives_and_strangers() {
        assert!(matches!(
            from_pairs(&pairs("0.98", "6412")).unwrap(),
            Verdict::Same { .. }
        ));
        // First-degree relatives are different persons.
        assert!(matches!(
            from_pairs(&pairs("0.49", "6412")).unwrap(),
            Verdict::Different { .. }
        ));
        assert!(matches!(
            from_pairs(&pairs("0.02", "6412")).unwrap(),
            Verdict::Different { .. }
        ));
    }

    #[test]
    fn under_a_thousand_sites_cannot_tell() {
        assert_eq!(
            from_pairs(&pairs("1.0", "412")).unwrap(),
            Verdict::Inconclusive {
                sites: 412,
                why: Unsure::Sites(412)
            }
        );
        assert!(matches!(
            from_pairs(&pairs("0.95", "1000")).unwrap(),
            Verdict::Same { .. }
        ));
        assert!(matches!(
            from_pairs(&pairs("nan", "5000")).unwrap(),
            Verdict::Inconclusive { .. }
        ));
    }

    #[test]
    fn under_unknown_the_het_floor_decides_what_n_cannot() {
        // relate --unknown on an empty VCF: every site imputed, n is the
        // full site count, and the empty side has no het.
        let t = |hets_b: &str| {
            format!(
                "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n\
                 a\tb\t0.05\t3000\t9000\t0.5\t6100\t{hets_b}\t6100\t0\t3000\t0\t0\t17766\t0\t0\t-1\n"
            )
        };
        let v = from_pairs(&t("0")).unwrap();
        assert_eq!(
            v,
            Verdict::Inconclusive {
                sites: 17766,
                why: Unsure::Hets(0)
            }
        );
        assert_eq!(v.unsure(), Some(Unsure::Hets(0)));
        assert_eq!(MIN_IDENTITY_HETS, 500);
        assert_eq!(
            from_pairs(&t("499")).unwrap().unsure(),
            Some(Unsure::Hets(499))
        );
        assert!(matches!(
            from_pairs(&t("500")).unwrap(),
            Verdict::Different { .. }
        ));
        assert_eq!(
            from_pairs(&pairs("1.0", "412")).unwrap().unsure(),
            Some(Unsure::Sites(412))
        );
    }

    #[test]
    fn the_method_follows_what_each_side_knows_of_hom_ref() {
        use Kind::*;
        assert_eq!(Method::of(Dense, Dense), Method::Plain);
        assert_eq!(Method::of(Dense, WgsVcf), Method::Unknown);
        assert_eq!(Method::of(WgsVcf, WgsVcf), Method::Unknown);
        for sparse in [ExomeVcf, Chip] {
            for other in [Dense, WgsVcf, ExomeVcf, Chip] {
                assert_eq!(Method::of(sparse, other), Method::Cannot);
                assert_eq!(Method::of(other, sparse), Method::Cannot);
            }
        }
        for k in [Dense, WgsVcf, ExomeVcf, Chip] {
            assert_eq!(Kind::parse(k.as_str()), Some(k));
        }
    }

    #[test]
    fn the_cutoffs_are_the_sample_qc_ones() {
        assert_eq!(SAME_PERSON, 0.9);
        assert_eq!(MIN_IDENTITY_SITES, 1000);
        assert!(matches!(
            Verdict::from_values(0.9, 1000, 500, 450),
            Verdict::Same { .. }
        ));
        assert!(matches!(
            Verdict::from_values(0.8999, 1000, 500, 250),
            Verdict::Different { .. }
        ));
    }

    #[test]
    fn a_table_without_one_pair_is_an_error() {
        let head = pairs("1", "2000");
        let only_header = head.lines().next().unwrap();
        assert!(from_pairs(only_header).is_err());
        assert!(from_pairs("").is_err());
        assert!(from_pairs("#sample_a\tsample_b\nx\ty\n").is_err());
    }
}
