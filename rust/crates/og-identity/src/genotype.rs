//! The genotype rule: somalier's verdict on two sketches.
//!
//! `somalier relate` (0.3.7, `versions.env`) writes a pairs table whose
//! header starts `#sample_a sample_b relatedness ...` and ends with `n`,
//! the sites both samples genotyped. Relatedness is about 1 for one person
//! and about 0.5 for first-degree relatives (Pedersen et al. 2020,
//! Genome Medicine 12:62). Same person: relatedness of at least
//! [`SAME_PERSON`] over at least [`MIN_IDENTITY_SITES`] sites, the cutoffs
//! the sample QC section uses, and at least [`MIN_IDENTITY_HETS`] hets on
//! each side (`hets_a`, `hets_b`). Fewer cannot tell.
//!
//! What a sketch knows comes from the input's bytes ([`Kind`]): a BAM, a
//! CRAM or a gVCF says which sites it covered; a VCF with no reference
//! blocks lists only its variant calls. `relate` runs without `--unknown`,
//! so a site an input did not call is unknown, never hom-ref: `n` counts
//! only the sites both inputs called, and `ibs2` the ones with equal
//! genotypes. Two people need at least [`MIN_JOINT_DISCORDANCE`] of at
//! least [`MIN_IDENTITY_SITES`] such sites to differ, and one person fewer.
//! A pair with a variants-only VCF and fewer such sites is not checked
//! ([`thin`]): a gVCF, a BAM or a CRAM gives a full check.

use crate::{
    IdentityError, MIN_IDENTITY_HETS, MIN_IDENTITY_SITES, MIN_JOINT_DISCORDANCE, SAME_PERSON,
    Unsure, Whose,
};

/// What an input's sketch knows of the sites it did not call, read from
/// its bytes ([`crate::header::detect`]), never from what a run claims.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// BAM, CRAM or gVCF: the bytes say which sites were covered (the
    /// reads' depth, or the gVCF's reference blocks), so hom-ref is known.
    Dense,
    /// A VCF with no reference blocks: it lists its variant calls only, so
    /// whether a site it leaves out was covered is unknown. It is compared
    /// only at the sites both inputs called.
    Vcf,
    /// chip-to-vcf's output (its `##source` line): most sites are not on
    /// the array, and no comparison can settle it.
    Chip,
}

impl Kind {
    pub fn as_str(self) -> &'static str {
        match self {
            Kind::Dense => "dense",
            Kind::Vcf => "vcf",
            Kind::Chip => "chip",
        }
    }

    /// A record's kind. Records written before coverage came from the bytes
    /// say `wgs-vcf` or `exome-vcf`: both are a [`Kind::Vcf`], and the key
    /// a decision of theirs was kept under no longer matches.
    pub fn parse(s: &str) -> Option<Kind> {
        match s {
            "dense" => Some(Kind::Dense),
            "vcf" | "wgs-vcf" | "exome-vcf" => Some(Kind::Vcf),
            "chip" => Some(Kind::Chip),
            _ => None,
        }
    }

    /// Too sparse for any comparison: a chip.
    pub fn sparse(self) -> bool {
        self == Kind::Chip
    }
}

/// How `somalier relate` compares two sketches.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// Relate as it is, without `--unknown`: only the sites both inputs
    /// called count.
    Plain,
    /// A chip on either side: no comparison can settle it.
    Cannot,
}

/// Whether two inputs can be related in this run. Bind and the cohort
/// both decide a pairing through [`pairing`], once per pair, so they cannot
/// disagree on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Pairing {
    /// Relate them, and the genotypes decide.
    Relate,
    /// The run has no sites file: nothing is related, and the pairing is
    /// accepted as not checked.
    NoSites,
    /// The run has the sites file, but no comparison can settle the
    /// pairing: only the operator's override accepts it.
    Cannot(Unsure),
}

/// One side of a pairing: an anchor as its sample's record keeps it, or the
/// input being bound (sketched now, on the run's panel).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Side<'a> {
    /// What its sketch knows of hom-ref sites.
    pub kind: Kind,
    /// It is on record (a sample known only by its folder has no anchor).
    pub anchored: bool,
    /// It has a sketch.
    pub sketched: bool,
    /// The layout of the panel its sketch was made on
    /// ([`crate::record::panel_digest`]).
    pub panel: Option<&'a str>,
}

impl Side<'_> {
    /// A sample with no anchor on record.
    pub const NONE: Side<'static> = Side {
        kind: Kind::Dense,
        anchored: false,
        sketched: false,
        panel: None,
    };
}

/// The one rule for a pairing of `this` (the side a refusal names) with
/// `other`, in a run whose panel layout is `active`. Without a sites file
/// nothing is compared. With one, a pairing is related only when both sides
/// can be: a dense or whole-genome method, both on record, both sketched,
/// both on this run's panel. Anything else is inconclusive, never released
/// unchecked: an anchor bound without the sites file is sketched again when
/// its file is bound again in this run, and otherwise needs the override.
/// The cause names the side it lies with ([`Whose`]).
pub fn pairing(active: Option<&str>, this: Side, other: Side) -> Pairing {
    let Some(active) = active else {
        return Pairing::NoSites;
    };
    if Method::of(this.kind, other.kind) == Method::Cannot {
        return Pairing::Cannot(Unsure::Sparse);
    }
    if !this.anchored || !other.anchored {
        return Pairing::Cannot(Unsure::NoAnchor);
    }
    if let Some(w) = Whose::of(!this.sketched, !other.sketched) {
        return Pairing::Cannot(Unsure::Unsketched(w));
    }
    if let Some(w) = Whose::of(this.panel != Some(active), other.panel != Some(active)) {
        return Pairing::Cannot(Unsure::Panel(w));
    }
    Pairing::Relate
}

/// The method `relate` runs a pairing with, as `og identity plan` and
/// `cohort plan` print it: `none` for sketches on two panels.
pub fn method_shown(p: Pairing, a: Kind, b: Kind) -> Method {
    match p {
        Pairing::Cannot(Unsure::Panel(_)) => Method::Cannot,
        _ => Method::of(a, b),
    }
}

/// The two-chip exception, in one place: two samples' chips share a label
/// with no comparison, since no genotype check can compare two chips. It
/// never covers a sample's own inputs (`own`): those must be compared.
pub fn chips_share(own: bool, a: Kind, b: Kind) -> bool {
    !own && a == Kind::Chip && b == Kind::Chip
}

impl Method {
    pub fn of(a: Kind, b: Kind) -> Method {
        if a.sparse() || b.sparse() {
            Method::Cannot
        } else {
            Method::Plain
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Method::Plain => "plain",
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

/// What the sites both inputs called say: `n` and `n - ibs2` of the pair's
/// table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Joint {
    pub sites: i128,
    /// Sites whose two genotypes differ.
    pub differ: i128,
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
    pub fn from_values(relatedness: f64, hets: i128, joint: Joint) -> Verdict {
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
        .ok_or_else(|| IdentityError::Io("the somalier pairs table is empty".into()))?;
    let cols: Vec<&str> = header.trim_start_matches('#').split('\t').collect();
    let at = |name: &str| {
        cols.iter().position(|c| *c == name).ok_or_else(|| {
            IdentityError::Io(format!("the somalier pairs table has no '{name}' column"))
        })
    };
    let (rel_at, n_at, ibs2_at) = (at("relatedness")?, at("n")?, at("ibs2")?);
    let (ha_at, hb_at) = (at("hets_a")?, at("hets_b")?);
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
    let count = |i: usize, what: &str| -> Result<i128, IdentityError> {
        cell(i)?.trim().parse().map_err(|_| {
            IdentityError::Io(format!("an unreadable {what} in the somalier pairs table"))
        })
    };
    Ok(Row {
        relatedness: cell(rel_at)?.trim().parse().map_err(|_| {
            IdentityError::Io("an unreadable relatedness in the somalier pairs table".into())
        })?,
        n: count(n_at, "site count")?,
        ibs2: count(ibs2_at, "ibs2 count")?,
        hets: count(ha_at, "het count")?.min(count(hb_at, "het count")?),
    })
}

/// The two sketch names (`sample_a`, `sample_b`) of the one pair in a
/// `somalier relate` pairs table: the names the sketches store.
pub fn pair_names(text: &str) -> Result<(String, String), IdentityError> {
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
    let (a_at, b_at) = (at("sample_a")?, at("sample_b")?);
    let rows: Vec<&str> = lines.collect();
    if rows.len() != 1 {
        return Err(IdentityError::Io(format!(
            "the somalier pairs table has {} pairs; one was expected",
            rows.len()
        )));
    }
    let cells: Vec<&str> = rows[0].split('\t').collect();
    match (cells.get(a_at), cells.get(b_at)) {
        (Some(a), Some(b)) => Ok(((*a).to_owned(), (*b).to_owned())),
        _ => Err(IdentityError::Io(
            "a short row in the somalier pairs table".into(),
        )),
    }
}

/// The table names exactly the sketches `a` and `b`, in either order.
pub fn names_pair(text: &str, a: &str, b: &str) -> Result<bool, IdentityError> {
    let (x, y) = pair_names(text)?;
    Ok((x == a && y == b) || (x == b && y == a))
}

/// The verdict of the one pair in a `somalier relate` pairs table, made
/// without `--unknown`: `n` counts the sites both inputs called.
pub fn from_pairs(text: &str) -> Result<Verdict, IdentityError> {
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
pub fn thin(v: &Verdict, a: Kind, b: Kind) -> Option<i128> {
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

    /// The pairing rule, written out once more as the order of its causes:
    /// no sites file, then a sparse side, then a side not on record, then a
    /// side with no sketch, then a side on another panel. Each cause names
    /// the sides it lies with. bind and cohort both ask [`pairing`], so this
    /// is the rule for both.
    #[test]
    fn a_pairing_is_related_only_when_both_sides_can_be() {
        let kinds = [Kind::Dense, Kind::Vcf, Kind::Chip];
        let panels = [None, Some("p"), Some("q")];
        let mut cases = 0;
        let sides = || {
            kinds.iter().flat_map(move |&kind| {
                [false, true].into_iter().flat_map(move |anchored| {
                    [false, true].into_iter().flat_map(move |sketched| {
                        panels.into_iter().map(move |panel| Side {
                            kind,
                            anchored,
                            sketched,
                            panel,
                        })
                    })
                })
            })
        };
        for active in [None, Some("p")] {
            for a in sides() {
                for b in sides() {
                    cases += 1;
                    let whose = |x: bool, y: bool| match (x, y) {
                        (true, true) => Some(Whose::Both),
                        (true, false) => Some(Whose::This),
                        (false, true) => Some(Whose::Other),
                        (false, false) => None,
                    };
                    let off = |s: Side| s.panel != active;
                    let want = if active.is_none() {
                        Pairing::NoSites
                    } else if a.kind.sparse() || b.kind.sparse() {
                        Pairing::Cannot(Unsure::Sparse)
                    } else if !a.anchored || !b.anchored {
                        Pairing::Cannot(Unsure::NoAnchor)
                    } else if let Some(w) = whose(!a.sketched, !b.sketched) {
                        Pairing::Cannot(Unsure::Unsketched(w))
                    } else if let Some(w) = whose(off(a), off(b)) {
                        Pairing::Cannot(Unsure::Panel(w))
                    } else {
                        Pairing::Relate
                    };
                    assert_eq!(pairing(active, a, b), want, "{active:?} {a:?} {b:?}");
                }
            }
        }
        assert_eq!(cases, 2 * 36 * 36);
        // The two-chip exception: two samples' chips only, never a sample's
        // own inputs, and never a chip with anything else.
        for a in kinds {
            for b in kinds {
                for own in [false, true] {
                    let want = !own && a == Kind::Chip && b == Kind::Chip;
                    assert_eq!(chips_share(own, a, b), want, "{a:?} {b:?} own {own}");
                }
            }
        }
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

    #[test]
    fn the_method_follows_what_each_side_knows_of_hom_ref() {
        use Kind::*;
        for a in [Dense, Vcf] {
            for b in [Dense, Vcf] {
                assert_eq!(Method::of(a, b), Method::Plain);
            }
        }
        for other in [Dense, Vcf, Chip] {
            assert_eq!(Method::of(Chip, other), Method::Cannot);
            assert_eq!(Method::of(other, Chip), Method::Cannot);
        }
        for k in [Dense, Vcf, Chip] {
            assert_eq!(Kind::parse(k.as_str()), Some(k));
        }
        // Records from before coverage came from the bytes.
        assert_eq!(Kind::parse("wgs-vcf"), Some(Vcf));
        assert_eq!(Kind::parse("exome-vcf"), Some(Vcf));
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
