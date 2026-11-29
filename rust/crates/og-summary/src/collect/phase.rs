//! Count phase evidence from distinct alleles, including combined calls and their parts.

use super::two_hits::{PairCall, VKey, Verdict, phase_haps};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

type PhaseSets<'a> = BTreeMap<&'a str, Option<BTreeSet<usize>>>;

pub(super) fn phased<'a>(gt: &str, ps: Option<&'a str>) -> Option<(&'a str, BTreeSet<usize>)> {
    let ps = ps.filter(|p| !matches!(*p, "" | "."))?;
    let haps = phase_haps(Some(gt)).filter(|h| !h.is_empty())?;
    Some((ps, haps))
}

/// Keep the haplotypes each phase set agrees on. A disagreement within
/// one allele leaves its placement in that set unknown.
pub(super) fn consistent_phases<'a>(
    calls: impl IntoIterator<Item = (&'a str, Option<&'a str>)>,
) -> PhaseSets<'a> {
    let mut sets = PhaseSets::new();
    for (gt, ps) in calls {
        if let Some((ps, haps)) = phased(gt, ps) {
            sets.entry(ps)
                .and_modify(|old| {
                    if old.as_ref() != Some(&haps) {
                        *old = None;
                    }
                })
                .or_insert(Some(haps));
        }
    }
    sets
}

pub(super) fn half_hap(gt: &str) -> Option<usize> {
    let a: Vec<&str> = gt.split(['/', '|']).collect();
    match a.as_slice() {
        [x, "."] if !matches!(*x, "0" | ".") => Some(0),
        [".", y] if !matches!(*y, "0" | ".") => Some(1),
        _ => None,
    }
}

pub(super) struct AlleleCall<'a> {
    pub key: &'a VKey,
    pub joined: &'a [VKey],
    pub gt: &'a str,
    pub ps: Option<&'a str>,
    pub low: bool,
}

pub(super) struct AlleleGroups {
    units: BTreeMap<VKey, VKey>,
    unphased: BTreeSet<VKey>,
}

impl AlleleGroups {
    /// Resolve the parts after grouping every call of the same key. A
    /// combined allele with unresolved phase and multiple present parts
    /// counts through those parts. Its own call can supply no placement.
    pub(super) fn new<'a>(calls: impl IntoIterator<Item = AlleleCall<'a>>) -> Self {
        let mut by_key: BTreeMap<&VKey, Vec<AlleleCall<'_>>> = BTreeMap::new();
        for c in calls {
            by_key.entry(c.key).or_default().push(c);
        }
        let indexes: BTreeMap<_, _> = by_key
            .keys()
            .copied()
            .enumerate()
            .map(|(i, key)| (key, i))
            .collect();
        let mut parent: Vec<usize> = (0..indexes.len()).collect();
        let mut folded = vec![false; indexes.len()];
        let mut unphased = BTreeSet::new();
        for (&key, calls) in &by_key {
            let joined: BTreeSet<_> = calls.iter().flat_map(|c| c.joined).collect();
            if joined.is_empty() {
                continue;
            }
            let confident = calls.iter().any(|c| !c.low);
            let preferred = calls.iter().filter(|c| !confident || !c.low);
            let phases = consistent_phases(preferred.clone().map(|c| (c.gt, c.ps)));
            let in_phase = preferred.clone().all(|c| phased(c.gt, c.ps).is_some())
                && phases.values().all(Option::is_some);
            let parts: Vec<_> = joined
                .into_iter()
                .filter(|&k| k != key)
                .filter_map(|k| indexes.get(k).copied())
                .collect();
            let whole = indexes[key];
            if !in_phase && parts.len() > 1 {
                unphased.insert(key.clone());
                link(&mut parent, &mut folded, whole, parts[0]);
            } else {
                for part in parts {
                    link(&mut parent, &mut folded, part, whole);
                }
            }
        }

        // Prefer the unfolded key. Connected components also resolve
        // overlapping or nested declarations without a chain or cycle.
        let mut representative = vec![None; indexes.len()];
        for &i in indexes.values() {
            let rep = &mut representative[root(&mut parent, i)];
            let priority = |j: usize| (folded[j], j);
            if rep.is_none_or(|j| priority(i) < priority(j)) {
                *rep = Some(i);
            }
        }
        let keys: Vec<_> = indexes.keys().copied().collect();
        let units = indexes
            .iter()
            .filter_map(|(&key, &i)| {
                let rep = representative[root(&mut parent, i)].unwrap();
                (rep != i).then(|| (key.clone(), keys[rep].clone()))
            })
            .collect();
        Self { units, unphased }
    }

    pub(super) fn key<'a>(&'a self, key: &'a VKey) -> &'a VKey {
        self.units.get(key).unwrap_or(key)
    }

    pub(super) fn phase<'a>(&self, key: &VKey, ps: Option<&'a str>) -> Option<&'a str> {
        ps.filter(|_| !self.unphased.contains(key))
    }
}

pub(super) fn allele_groups_by_gene<'a>(
    calls: impl IntoIterator<Item = (&'a str, AlleleCall<'a>)>,
) -> HashMap<String, AlleleGroups> {
    let mut genes: HashMap<&str, Vec<AlleleCall<'_>>> = HashMap::new();
    for (gene, call) in calls {
        genes.entry(gene).or_default().push(call);
    }
    genes
        .into_iter()
        .map(|(gene, calls)| (gene.to_owned(), AlleleGroups::new(calls)))
        .collect()
}

fn link(parent: &mut [usize], folded: &mut [bool], from: usize, to: usize) {
    let (a, b) = (root(parent, from), root(parent, to));
    parent[a] = b;
    folded[from] = true;
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Source<'a> {
    ReadBacked(&'a str),
    Split(&'a VKey),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Relation<'a> {
    Unknown,
    Conflict,
    Cis(&'a str),
    Trans(Source<'a>),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Copies {
    One,
    Homozygous,
    Disputed,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Context {
    Single,
    Pair,
    DeletionOutside,
    DeletionInsideOneLeft,
    DeletionInsideUnresolved,
    DeletionInsideNoneLeft,
}

/// The shared decision table. Callers supply evidence from the actual
/// observations being compared. Neither phase nor dosage can be inferred
/// from the representative key of a combined allele.
pub(super) fn decide(
    relation: Relation<'_>,
    copies: Copies,
    confident: bool,
    context: Context,
) -> Verdict {
    use Context::*;
    use Verdict::*;
    match (relation, copies, confident, context) {
        (_, Copies::One, _, Single) => Cis,
        (_, _, false, _) => LowConfidence,
        (Relation::Conflict, _, _, _)
        | (_, Copies::Disputed, _, _)
        | (_, _, _, DeletionInsideNoneLeft) => PossiblyBiallelic,
        (_, Copies::Homozygous, _, Single | DeletionInsideOneLeft)
        | (Relation::Trans(_), Copies::One, _, Pair | DeletionOutside) => Biallelic,
        (Relation::Cis(_), Copies::One, _, _) => Cis,
        _ => PossiblyBiallelic,
    }
}

pub(super) const UNKNOWN_PHASE: &str = "phase unknown: no read-backed phase links the variants, so they may sit on the same copy (cis)";

pub(super) fn trans_reason(source: Source<'_>) -> String {
    match source {
        Source::ReadBacked(ps) => {
            format!("in trans: read-backed phase puts them on different copies (phase set {ps})")
        }
        Source::Split((chrom, pos, _, _)) => {
            format!("in trans: the two alt alleles of one call at {chrom}:{pos}")
        }
    }
}

pub(super) type Finding = (Verdict, String);

#[derive(Default)]
pub(super) struct SmallPairs {
    pub single: Option<Finding>,
    pub pair: Option<Finding>,
    pub has_call: bool,
    pub has_confident: bool,
}

impl SmallPairs {
    pub(super) fn best(&self) -> Option<&Finding> {
        self.single
            .iter()
            .chain(&self.pair)
            .min_by_key(|(verdict, _)| *verdict)
    }
}

fn keep_best(best: &mut Option<Finding>, verdict: Verdict, reason: impl FnOnce() -> String) {
    if best.as_ref().is_none_or(|(old, _)| verdict < *old) {
        *best = Some((verdict, reason()));
    }
}

type SplitSite<'a> = (&'a str, i128, &'a str);
type SplitAllele<'a> = (&'a VKey, usize);

struct Placement<'a> {
    sets: BTreeMap<(&'a str, &'a str), Option<usize>>,
    halves: BTreeMap<SplitSite<'a>, Option<SplitAllele<'a>>>,
    confident: bool,
    disputed: bool,
}

fn agreement<K: Ord, V: Eq>(map: &mut BTreeMap<K, Option<V>>, key: K, value: V) {
    map.entry(key)
        .and_modify(|old| {
            if old.as_ref() != Some(&value) {
                *old = None;
            }
        })
        .or_insert(Some(value));
}

fn between<'a>(a: &Placement<'a>, b: &Placement<'a>) -> Relation<'a> {
    let mut cis = None;
    let mut trans = None;
    for (&key, &left) in &a.sets {
        if let Some(&right) = b.sets.get(&key) {
            match (left, right) {
                (Some(x), Some(y)) if x == y => {
                    cis.get_or_insert(key.1);
                }
                (Some(_), Some(_)) => {
                    trans.get_or_insert(Source::ReadBacked(key.1));
                }
                _ => return Relation::Conflict,
            }
        }
    }
    if a.sets.is_empty() && b.sets.is_empty() {
        for (key, left) in &a.halves {
            if let (Some((raw, x)), Some(Some((other, y)))) = (left, b.halves.get(key))
                && raw != other
                && x != y
            {
                trans.get_or_insert(Source::Split(raw));
            }
        }
    }
    match (cis, trans) {
        (Some(_), Some(_)) => Relation::Conflict,
        (Some(ps), None) => Relation::Cis(ps),
        (None, Some(source)) => Relation::Trans(source),
        _ => Relation::Unknown,
    }
}

pub(super) fn small_pairs<'a>(
    calls: impl IntoIterator<Item = &'a PairCall<'a>>,
    uncertain: &HashSet<(String, VKey)>,
) -> SmallPairs {
    let mut groups: BTreeMap<&VKey, Vec<&PairCall<'_>>> = BTreeMap::new();
    let mut result = SmallPairs::default();
    for c in calls {
        result.has_call = true;
        result.has_confident |= !c.low;
        groups.entry(c.unit).or_default().push(c);
    }

    let mut hets = Vec::new();
    for group in groups.values() {
        let confident = group.iter().any(|c| !c.low);
        let mut placement = Placement {
            sets: BTreeMap::new(),
            halves: BTreeMap::new(),
            confident,
            disputed: false,
        };
        let mut is_het = false;
        for c in group {
            let v = c.variant;
            let disputed = uncertain.contains(&(v.gene.clone(), v.key.clone()));
            let copies = if disputed {
                Copies::Disputed
            } else if v.copies == 2 && v.ploidy == 2 {
                Copies::Homozygous
            } else {
                Copies::One
            };
            let verdict = decide(Relation::Unknown, copies, !c.low, Context::Single);
            if verdict != Verdict::Cis {
                keep_best(&mut result.single, verdict, || {
                    if disputed {
                        "phase unknown: conflicting copy-number or genotype calls".into()
                    } else {
                        let (chrom, pos, rf, alt) = &v.key;
                        format!("homozygous: one call puts {chrom}:{pos} {rf}>{alt} on both copies")
                    }
                });
            }
            if (confident && c.low) || (!disputed && (v.copies != 1 || v.ploidy != 2)) {
                continue;
            }
            is_het = true;
            if disputed {
                placement.disputed = true;
                continue;
            }
            if let Some((ps, haps)) = phased(&v.gt, c.ps)
                && haps.len() == 1
            {
                agreement(
                    &mut placement.sets,
                    (v.chrom.as_str(), ps),
                    *haps.first().unwrap(),
                );
            } else if c.unit == &v.key
                && let Some(hap) = half_hap(&v.gt)
            {
                agreement(
                    &mut placement.halves,
                    (v.chrom.as_str(), v.pos, v.key.2.as_str()),
                    (&v.key, hap),
                );
            }
        }
        if is_het {
            hets.push(placement);
        }
    }

    let mut parent: Vec<_> = (0..hets.len()).collect();
    let mut pairs = Vec::new();
    for (i, a) in hets.iter().enumerate() {
        for (j, b) in hets.iter().enumerate().skip(i + 1) {
            let relation = between(a, b);
            let confident = a.confident && b.confident;
            if confident && let Relation::Cis(_) = relation {
                let (x, y) = (root(&mut parent, i), root(&mut parent, j));
                parent[x] = y;
            }
            pairs.push((i, j, relation, confident));
        }
    }
    for (i, j, mut relation, confident) in pairs {
        let linked = root(&mut parent, i) == root(&mut parent, j);
        if linked && matches!(relation, Relation::Trans(_)) {
            relation = Relation::Conflict;
        } else if linked && relation == Relation::Unknown {
            // Every path considered here consists of confident cis links.
            continue;
        }
        let only_disputed =
            |p: &Placement<'_>| p.disputed && p.sets.is_empty() && p.halves.is_empty();
        let dosage = if only_disputed(&hets[i]) || only_disputed(&hets[j]) {
            Copies::Disputed
        } else {
            Copies::One
        };
        let verdict = decide(relation, dosage, confident, Context::Pair);
        keep_best(&mut result.pair, verdict, || match relation {
            Relation::Trans(source) if dosage == Copies::One => trans_reason(source),
            Relation::Cis(ps) if verdict == Verdict::Cis => format!(
                "two heterozygous variants in cis: read-backed phase puts them on the same copy (phase set {ps})"
            ),
            Relation::Conflict => "phase unknown: confident phase placements disagree".into(),
            _ => UNKNOWN_PHASE.into(),
        });
    }
    result
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}
