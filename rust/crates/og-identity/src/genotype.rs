//! The genotype rule: somalier's verdict on two sketches.
//!
//! `somalier relate` (0.3.7, `versions.env`) writes a pairs table whose
//! header starts `#sample_a sample_b relatedness ...` and ends with `n`,
//! the sites both samples genotyped. Relatedness is about 1 for one person
//! and about 0.5 for first-degree relatives (Pedersen et al. 2020,
//! Genome Medicine 12:62). Same person: relatedness of at least
//! [`SAME_PERSON`](crate::SAME_PERSON) over at least [`MIN_IDENTITY_SITES`](crate::MIN_IDENTITY_SITES) sites, the cutoffs
//! the sample QC section uses, and at least [`MIN_IDENTITY_HETS`](crate::MIN_IDENTITY_HETS) hets on
//! each side (`hets_a`, `hets_b`). Fewer cannot tell.
//!
//! What a sketch knows comes from the input's bytes ([`Kind`]): a BAM, a
//! CRAM or a gVCF says which sites it covered; a VCF with no reference
//! blocks lists only its variant calls. `relate` runs without `--unknown`,
//! so a site an input did not call is unknown, never hom-ref: `n` counts
//! only the sites both inputs called, and `ibs2` the ones with equal
//! genotypes. Two people need at least [`MIN_JOINT_DISCORDANCE`](crate::MIN_JOINT_DISCORDANCE) of at
//! least [`MIN_IDENTITY_SITES`](crate::MIN_IDENTITY_SITES) such sites to differ, and one person fewer.
//! A pair with a variants-only VCF and fewer such sites is not checked
//! ([`crate::pair::pair_status`]): a gVCF, a BAM or a CRAM gives a full
//! check. The verdict code lives in `pair.rs`, private to it, so only
//! `pair_status` turns a pairs table into a status.

use crate::{IdentityError, Refusal, Unsure, Whose};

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

/// The two sketch names (`sample_a`, `sample_b`) of the one pair in a
/// `somalier relate` pairs table: the names the sketches store.
pub fn pair_names(text: &str) -> Result<(String, String), IdentityError> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header = lines
        .next()
        .ok_or_else(|| IdentityError::Failed(Refusal::new("the somalier pairs table is empty")))?;
    let cols: Vec<&str> = header.trim_start_matches('#').split('\t').collect();
    let at = |name: &str| {
        cols.iter().position(|c| *c == name).ok_or_else(|| {
            IdentityError::Failed(Refusal::new(
                "the somalier pairs table lacks a column og reads (sample_a, sample_b)",
            ))
        })
    };
    let (a_at, b_at) = (at("sample_a")?, at("sample_b")?);
    let rows: Vec<&str> = lines.collect();
    if rows.len() != 1 {
        return Err(IdentityError::Failed(Refusal::new(
            "the somalier pairs table does not hold exactly one pair",
        )));
    }
    let cells: Vec<&str> = rows[0].split('\t').collect();
    match (cells.get(a_at), cells.get(b_at)) {
        (Some(a), Some(b)) => Ok(((*a).to_owned(), (*b).to_owned())),
        _ => Err(IdentityError::Failed(Refusal::new(
            "a short row in the somalier pairs table",
        ))),
    }
}

/// The table names exactly the sketches `a` and `b`, in either order.
pub fn names_pair(text: &str, a: &str, b: &str) -> Result<bool, IdentityError> {
    let (x, y) = pair_names(text)?;
    Ok((x == a && y == b) || (x == b && y == a))
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
