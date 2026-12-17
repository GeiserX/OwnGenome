//! The status of a pair of inputs: the one place a comparison becomes
//! same, different, not checked or unsure. [`pair_status`] is its only
//! producer: `bind` (an input against its own anchor or another sample's),
//! the cohort (two rows, with a shared label or none) and `og identity
//! compare` all take a pair's status from it, and the status files are
//! written from what they take. It applies the thin rule before any
//! verdict, so a pair with a variants-only VCF on too few called sites is
//! not checked on every path, whatever its labels and whatever the
//! override says. A pair kept as not checked carries its [`Caveat`], and
//! every consumer prints the caveat's message: why the pair was not
//! checked and how to get a full check.
//!
//! The compiler holds the rule. A [`PairStatus`] has a private field, so
//! no code outside this module can build one: every consumer takes the
//! value [`pair_status`] returned and reads it with
//! [`PairStatus::outcome`]. Reading a pairs table into a verdict and the
//! thin rule are private to this module too. Code that builds a status
//! does not compile:
//!
//! ```compile_fail,E0451
//! use og_identity::pair::{Outcome, PairStatus};
//! let forged = PairStatus { outcome: Outcome::Chips };
//! ```
//!
//! The same code with the status `pair_status` returns does:
//!
//! ```
//! use og_identity::genotype::{Kind, Pairing};
//! use og_identity::pair::{Evidence, Outcome, pair_status};
//! let status = pair_status(Evidence {
//!     own: false,
//!     kinds: (Kind::Chip, Kind::Chip),
//!     pairing: Pairing::Relate,
//!     table: None,
//! })
//! .unwrap();
//! assert_eq!(status.outcome(), Outcome::Chips);
//! ```

use crate::genotype::{self, Kind, Pairing};
use crate::{
    IdentityError, MIN_IDENTITY_HETS, MIN_IDENTITY_SITES, MIN_JOINT_DISCORDANCE, Refusal,
    SAME_PERSON, Unsure, thousands,
};

/// What a pair's status rests on.
#[derive(Debug, Clone, Copy)]
pub struct Evidence<'a> {
    /// The pair is an input and its own sample's anchor.
    pub own: bool,
    /// The kinds of the two sides.
    pub kinds: (Kind, Kind),
    /// Whether the pair can be related ([`genotype::pairing`]).
    pub pairing: Pairing,
    /// The `somalier relate` pairs table of the pair, when the pairing is
    /// [`Pairing::Relate`]. The caller has checked it names the pair's two
    /// sketches.
    pub table: Option<&'a str>,
}

/// Why a pair was kept as not checked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Caveat {
    /// The run has no somalier sites file: nothing was compared.
    NoSites,
    /// A variants-only VCF on one side, and the two inputs share only this
    /// many called sites, under [`MIN_IDENTITY_SITES`].
    Thin(i128),
}

impl Caveat {
    /// Why the pair was not checked, and how to get a full check. Every
    /// consumer prints it.
    pub fn message(self) -> String {
        match self {
            Caveat::NoSites => "the run has no somalier sites file, so the genotypes were not compared. To turn the check on, install the sites file (./scripts/setup.sh --sample-qc-data) and pass it with --somalier_sites (SOMALIER_SITES for the scripts).".to_owned(),
            Caveat::Thin(n) => format!(
                "a VCF lists only its variant calls, so og compares it only at the sites both inputs called, and they share {} of the {} a check needs. Give the gVCF, BAM or CRAM for a full check.",
                thousands(n),
                thousands(MIN_IDENTITY_SITES)
            ),
        }
    }
}

/// The status of a pair. Only [`pair_status`] builds one: its field is
/// private to this module.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairStatus {
    outcome: Outcome,
}

impl PairStatus {
    /// What the pair's status says.
    pub fn outcome(self) -> Outcome {
        self.outcome
    }
}

/// What a pair's status says, read from a [`PairStatus`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Outcome {
    /// Two samples' chips: no genotype check can compare them
    /// ([`genotype::chips_share`]).
    Chips,
    /// Not checked: no sites file, or too few called sites with a
    /// variants-only VCF. Never verified and never refused for it.
    NotChecked(Caveat),
    /// The comparison could not decide (`sites`: the sites both inputs
    /// called), or could not run (`sites` is `None`).
    Unsure { why: Unsure, sites: Option<i128> },
    /// One person.
    Same { relatedness: f64, sites: i128 },
    /// Two people.
    Different { relatedness: f64, sites: i128 },
}

/// The status of the pair `e` describes. The thin rule comes first: a pair
/// it applies to is not checked, whatever its verdict would say.
pub fn pair_status(e: Evidence) -> Result<PairStatus, IdentityError> {
    let outcome = |outcome| Ok(PairStatus { outcome });
    let (a, b) = e.kinds;
    if genotype::chips_share(e.own, a, b) {
        return outcome(Outcome::Chips);
    }
    let table = match e.pairing {
        Pairing::NoSites => return outcome(Outcome::NotChecked(Caveat::NoSites)),
        Pairing::Cannot(why) => return outcome(Outcome::Unsure { why, sites: None }),
        Pairing::Relate => e.table.ok_or_else(|| {
            IdentityError::Failed(Refusal::new(
                "no somalier pairs table was given for a pair the run compares",
            ))
        })?,
    };
    let v = from_pairs(table)?;
    if let Some(n) = thin(&v, a, b) {
        return outcome(Outcome::NotChecked(Caveat::Thin(n)));
    }
    outcome(match v {
        Verdict::Same { relatedness, sites } => Outcome::Same { relatedness, sites },
        Verdict::Different { relatedness, sites } => Outcome::Different { relatedness, sites },
        Verdict::Inconclusive { why, sites } => Outcome::Unsure {
            why,
            sites: Some(sites),
        },
    })
}

// --- the genotype rule: somalier's verdict on two sketches (genotype.rs
// tells the rule). Private: only pair_status reads a verdict.

/// What two sketches say.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Verdict {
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

/// What the sites both inputs called say: `n` and `n - ibs2` of the pair's
/// table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Joint {
    sites: i128,
    /// Sites whose two genotypes differ.
    differ: i128,
}

impl Joint {
    /// At least [`MIN_JOINT_DISCORDANCE`] of the sites differ.
    fn mismatch(self) -> bool {
        self.differ as f64 >= MIN_JOINT_DISCORDANCE * self.sites as f64
    }

    fn unsure(self) -> Unsure {
        Unsure::Joint {
            sites: i64::try_from(self.sites).unwrap_or(i64::MAX),
            differ: i64::try_from(self.differ).unwrap_or(i64::MAX),
        }
    }
}

impl Verdict {
    /// `relatedness` from the pair's table, `hets` the fewer of its two
    /// sides' het counts, `joint` the sites both inputs called and how many
    /// of them differ ([`from_pairs`] reads them from one table: `relate`
    /// runs without `--unknown`, so its `n` is the joint count, and the
    /// verdict's sites are those).
    fn from_values(relatedness: f64, hets: i128, joint: Joint) -> Verdict {
        let sites = joint.sites;
        let unsure = |why| Verdict::Inconclusive { sites, why };
        if sites < MIN_IDENTITY_SITES || !relatedness.is_finite() {
            unsure(Unsure::Sites(sites))
        } else if hets < MIN_IDENTITY_HETS {
            unsure(Unsure::Hets(hets))
        } else if relatedness >= SAME_PERSON && !joint.mismatch() {
            Verdict::Same { relatedness, sites }
        } else if relatedness < SAME_PERSON && joint.mismatch() {
            Verdict::Different { relatedness, sites }
        } else {
            // A low score with no mismatch at the sites both called (one
            // person's files with dropout), or a high one with a mismatch.
            unsure(joint.unsure())
        }
    }

    /// Why an inconclusive verdict could not decide; none for the others.
    #[cfg(test)]
    fn unsure(&self) -> Option<Unsure> {
        match *self {
            Verdict::Inconclusive { why, .. } => Some(why),
            _ => None,
        }
    }
}

/// The figures of the one pair in a `somalier relate` pairs table.
struct Row {
    relatedness: f64,
    n: i128,
    ibs2: i128,
    hets: i128,
}

fn read_row(text: &str) -> Result<Row, IdentityError> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header = lines
        .next()
        .ok_or_else(|| IdentityError::Failed(Refusal::new("the somalier pairs table is empty")))?;
    let cols: Vec<&str> = header.trim_start_matches('#').split('\t').collect();
    let at = |name: &str| {
        cols.iter().position(|c| *c == name).ok_or_else(|| {
            IdentityError::Failed(Refusal::new("the somalier pairs table lacks a column og reads (relatedness, n, ibs2, hets_a, hets_b)"))
        })
    };
    let (rel_at, n_at, ibs2_at) = (at("relatedness")?, at("n")?, at("ibs2")?);
    let (ha_at, hb_at) = (at("hets_a")?, at("hets_b")?);
    let rows: Vec<&str> = lines.collect();
    if rows.len() != 1 {
        return Err(IdentityError::Failed(Refusal::new(
            "the somalier pairs table does not hold exactly one pair",
        )));
    }
    let cells: Vec<&str> = rows[0].split('\t').collect();
    let cell = |i: usize| {
        cells.get(i).copied().ok_or_else(|| {
            IdentityError::Failed(Refusal::new("a short row in the somalier pairs table"))
        })
    };
    let count = |i: usize| -> Result<i128, IdentityError> {
        cell(i)?.trim().parse().map_err(|_| {
            IdentityError::Failed(Refusal::new(
                "an unreadable count in the somalier pairs table",
            ))
        })
    };
    Ok(Row {
        relatedness: cell(rel_at)?.trim().parse().map_err(|_| {
            IdentityError::Failed(Refusal::new(
                "an unreadable relatedness in the somalier pairs table",
            ))
        })?,
        n: count(n_at)?,
        ibs2: count(ibs2_at)?,
        hets: count(ha_at)?.min(count(hb_at)?),
    })
}

/// The verdict of the one pair in a `somalier relate` pairs table, made
/// without `--unknown`: `n` counts the sites both inputs called.
fn from_pairs(text: &str) -> Result<Verdict, IdentityError> {
    let row = read_row(text)?;
    Ok(Verdict::from_values(
        row.relatedness,
        row.hets,
        Joint {
            sites: row.n,
            differ: row.n - row.ibs2,
        },
    ))
}

/// A pair of kinds `a` and `b` with a variants-only VCF among them whose
/// verdict found fewer called sites than [`MIN_IDENTITY_SITES`]: the count.
/// Such a pair is not checked, never verified on thin evidence and never
/// refused for it. The minimum is og's: somalier 0.3.7 sets none (its
/// README and `relate.nim` give only the per-site `--min-depth` 7 and
/// `--min-ab` 0.3).
fn thin(v: &Verdict, a: Kind, b: Kind) -> Option<i128> {
    match v {
        Verdict::Inconclusive {
            why: Unsure::Sites(n),
            ..
        } if (a == Kind::Vcf || b == Kind::Vcf) && *n < MIN_IDENTITY_SITES => Some(*n),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEAD: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n";

    /// A pairs table of one pair whose `n` called sites all agree.
    fn table(rel: f64, n: i64) -> String {
        format!("{HEAD}a\tb\t{rel}\t0\t{n}\t1\t2000\t2000\t1\t1\t1\t1\t1\t{n}\t0\t0\t-1\n")
    }

    fn of(kinds: (Kind, Kind), t: &str) -> Outcome {
        pair_status(Evidence {
            own: false,
            kinds,
            pairing: Pairing::Relate,
            table: Some(t),
        })
        .unwrap()
        .outcome()
    }

    #[test]
    fn the_thin_rule_comes_before_any_verdict() {
        use Kind::{Dense, Vcf};
        // A variants-only VCF on either side at 999 called sites: not
        // checked, with the count in its caveat.
        for kinds in [(Vcf, Vcf), (Vcf, Dense), (Dense, Vcf)] {
            assert_eq!(
                of(kinds, &table(1.0, 999)),
                Outcome::NotChecked(Caveat::Thin(999))
            );
            assert!(matches!(
                of(kinds, &table(1.0, 1000)),
                Outcome::Same { sites: 1000, .. }
            ));
        }
        // Two dense inputs at 999: unsure, never not checked.
        assert_eq!(
            of((Dense, Dense), &table(1.0, 999)),
            Outcome::Unsure {
                why: Unsure::Sites(999),
                sites: Some(999)
            }
        );
        let m = Caveat::Thin(412).message();
        assert!(m.contains("they share 412 of the 1,000") && m.contains("for a full check"));
        assert!(Caveat::NoSites.message().contains("--somalier_sites"));
    }

    #[test]
    fn chips_no_sites_and_unsure_pairings_need_no_table() {
        let e = |own, kinds, pairing| {
            pair_status(Evidence {
                own,
                kinds,
                pairing,
                table: None,
            })
            .unwrap()
            .outcome()
        };
        assert_eq!(
            e(false, (Kind::Chip, Kind::Chip), Pairing::Relate),
            Outcome::Chips
        );
        assert_eq!(
            e(true, (Kind::Vcf, Kind::Dense), Pairing::NoSites),
            Outcome::NotChecked(Caveat::NoSites)
        );
        assert_eq!(
            e(
                true,
                (Kind::Vcf, Kind::Dense),
                Pairing::Cannot(Unsure::NoAnchor)
            ),
            Outcome::Unsure {
                why: Unsure::NoAnchor,
                sites: None
            }
        );
        assert!(
            pair_status(Evidence {
                own: true,
                kinds: (Kind::Vcf, Kind::Dense),
                pairing: Pairing::Relate,
                table: None,
            })
            .is_err()
        );
    }
}

/// The verdict a pairs table gives, before the thin rule.
#[cfg(test)]
mod verdict_tests {
    use super::*;
    use crate::genotype::Kind;

    /// A pairs table as somalier 0.3.7 writes it (relate.nim:177), of
    /// files that cover the same sites: the share of sites with equal
    /// genotypes follows the relatedness.
    fn pairs(rel: &str, n: &str) -> String {
        let r = rel.parse::<f64>().map_or(0.0, |r| r.clamp(0.0, 1.0));
        let n_sites = n.parse::<f64>().unwrap_or(0.0);
        let ibs2 = (n_sites * (0.5 + 0.5 * r)).round() as i64;
        table(rel, n, 2000, 2010, ibs2)
    }

    fn table(rel: &str, n: &str, hets_a: i64, hets_b: i64, ibs2: i64) -> String {
        format!(
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n\
             a\tb\t{rel}\t0\t{ibs2}\t0.99\t{hets_a}\t{hets_b}\t{}\t{}\t900\t905\t899\t{n}\t0\t200\t-1\n",
            hets_a + hets_b,
            hets_a.min(hets_b)
        )
    }

    #[test]
    fn a_mismatch_needs_sites_both_inputs_called() {
        // One person: the sites both inputs called agree.
        let one = table("0.99", "1400", 700, 700, 1386);
        assert!(matches!(from_pairs(&one).unwrap(), Verdict::Same { .. }));
        // Two unrelated people: the sites both called disagree.
        let distinct = table("0.1", "5000", 1600, 1700, 2900);
        assert!(matches!(
            from_pairs(&distinct).unwrap(),
            Verdict::Different { .. }
        ));
        // Siblings differ at about 30% of them: still two people.
        let sib = table("0.5", "6000", 2400, 2380, 4200);
        assert!(matches!(
            from_pairs(&sib).unwrap(),
            Verdict::Different { .. }
        ));
        // Too few sites both called: cannot tell, whatever they say.
        let few = table("0.1", "900", 1600, 1700, 400);
        assert_eq!(from_pairs(&few).unwrap().unsure(), Some(Unsure::Sites(900)));
        // A score of one person over sites that differ: cannot tell.
        let high = table("0.95", "5000", 2000, 2000, 2900);
        assert!(matches!(
            from_pairs(&high).unwrap().unsure(),
            Some(Unsure::Joint { .. })
        ));
        // The line: 10% of at least 1,000 sites both called.
        let j = |sites, differ| Joint { sites, differ };
        assert!(matches!(
            Verdict::from_values(0.5, 1000, j(1000, 100)),
            Verdict::Different { .. }
        ));
        assert!(matches!(
            Verdict::from_values(0.5, 1000, j(1000, 99)),
            Verdict::Inconclusive { .. }
        ));
        assert_eq!(
            Verdict::from_values(0.5, 1000, j(999, 500)).unsure(),
            Some(Unsure::Sites(999))
        );
        // A score that is not a number never decides, at any count.
        assert_eq!(
            Verdict::from_values(f64::NAN, 1000, j(5000, 0)).unsure(),
            Some(Unsure::Sites(5000))
        );
        assert!(matches!(
            Verdict::from_values(0.95, 1000, j(1000, 99)),
            Verdict::Same { .. }
        ));
        assert_eq!(MIN_JOINT_DISCORDANCE, 0.1);
    }

    #[test]
    fn the_fixtures_are_one_person_a_parent_and_a_stranger() {
        // One person differs at 1.5%
        // of the sites, a parent at 53%, an unrelated person at 71%.
        let read = |f: &str| {
            std::fs::read_to_string(
                std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                    .join("tests/data")
                    .join(f),
            )
            .unwrap()
        };
        assert!(matches!(
            from_pairs(&read("same.pairs.tsv")).unwrap(),
            Verdict::Same { .. }
        ));
        for f in ["parent.pairs.tsv", "unrelated.pairs.tsv"] {
            assert!(
                matches!(from_pairs(&read(f)).unwrap(), Verdict::Different { .. }),
                "{f}"
            );
        }
    }

    fn from_pairs_one(t: &str) -> Result<Verdict, IdentityError> {
        from_pairs(t)
    }

    #[test]
    fn one_person_relatives_and_strangers() {
        assert!(matches!(
            from_pairs_one(&pairs("0.98", "6412")).unwrap(),
            Verdict::Same { .. }
        ));
        // First-degree relatives are different persons.
        assert!(matches!(
            from_pairs_one(&pairs("0.49", "6412")).unwrap(),
            Verdict::Different { .. }
        ));
        assert!(matches!(
            from_pairs_one(&pairs("0.02", "6412")).unwrap(),
            Verdict::Different { .. }
        ));
    }

    #[test]
    fn under_a_thousand_sites_cannot_tell() {
        assert_eq!(
            from_pairs_one(&pairs("1.0", "412")).unwrap(),
            Verdict::Inconclusive {
                sites: 412,
                why: Unsure::Sites(412)
            }
        );
        assert!(matches!(
            from_pairs_one(&pairs("0.95", "1000")).unwrap(),
            Verdict::Same { .. }
        ));
        assert!(matches!(
            from_pairs_one(&pairs("nan", "5000")).unwrap(),
            Verdict::Inconclusive { .. }
        ));
    }

    #[test]
    fn the_het_floor_decides_what_n_cannot() {
        // Enough sites both called, but one side holds no het there.
        let t = |hets_b: &str| {
            format!(
                "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n\
                 a\tb\t0.05\t3000\t9000\t0.5\t6100\t{hets_b}\t6100\t0\t3000\t0\t0\t17766\t0\t0\t-1\n"
            )
        };
        let v = from_pairs_one(&t("0")).unwrap();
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
            from_pairs_one(&t("499")).unwrap().unsure(),
            Some(Unsure::Hets(499))
        );
        assert!(matches!(
            from_pairs_one(&t("500")).unwrap(),
            Verdict::Different { .. }
        ));
        assert_eq!(
            from_pairs_one(&pairs("1.0", "412")).unwrap().unsure(),
            Some(Unsure::Sites(412))
        );
    }

    /// The minimum of called sites, at its edge: one fewer leaves a pair
    /// with a variants-only VCF not checked, the minimum checks it. A dense
    /// pair is never thin: it is inconclusive, as before.
    #[test]
    fn a_vcf_pair_under_the_minimum_of_called_sites_is_thin() {
        use Kind::*;
        let at =
            |n: i64| from_pairs(&table("0.99", &n.to_string(), 600, 600, n - n / 100)).unwrap();
        let under = at(999);
        let edge = at(1000);
        assert_eq!(MIN_IDENTITY_SITES, 1000);
        for (a, b) in [(Vcf, Dense), (Dense, Vcf), (Vcf, Vcf)] {
            assert_eq!(thin(&under, a, b), Some(999), "{a:?} {b:?}");
            assert_eq!(thin(&edge, a, b), None, "{a:?} {b:?}");
        }
        assert!(matches!(edge, Verdict::Same { .. }), "{edge:?}");
        assert_eq!(thin(&under, Dense, Dense), None);
        assert_eq!(under.unsure(), Some(Unsure::Sites(999)));
        // Too few hets is not thin: the sites were there.
        let hets = from_pairs(&table("0.99", "2000", 100, 100, 1990)).unwrap();
        assert_eq!(thin(&hets, Vcf, Dense), None);
    }

    #[test]
    fn the_cutoffs_are_the_sample_qc_ones() {
        assert_eq!(SAME_PERSON, 0.9);
        assert_eq!(MIN_IDENTITY_SITES, 1000);
        let joint = Joint {
            sites: 1000,
            differ: 300,
        };
        let agree = Joint {
            sites: 1000,
            differ: 10,
        };
        assert!(matches!(
            Verdict::from_values(0.9, 500, agree),
            Verdict::Same { .. }
        ));
        assert!(matches!(
            Verdict::from_values(0.8999, 500, joint),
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
