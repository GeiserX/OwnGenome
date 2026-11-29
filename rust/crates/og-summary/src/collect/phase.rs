//! Shared clinical genotype assessment for the carrier and secondary-findings cards.

use super::clinvar::Floor;
use super::two_hits::{Deletion, VKey};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

pub(crate) const TWO: &str = "two pathogenic alleles";
pub(crate) const UNPHASED: &str =
    "two variants found, phase not determined; confirm with clinical testing";
pub(crate) const UNCLEAR: &str = "result unclear; confirm with clinical testing";
pub(crate) const UNCERTAIN: &str = "variant found, genotype uncertain";

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Quality<'a> {
    pub gq: Option<i128>,
    pub dp: Option<i128>,
    pub ad: Option<&'a str>,
    pub floor: Floor,
    /// A stricter source-specific threshold already found an issue.
    pub flagged: bool,
}

pub(super) struct Call<'a> {
    pub key: &'a VKey,
    pub gt: &'a str,
    pub ps: Option<&'a str>,
    pub joined: &'a [VKey],
    pub quality: Quality<'a>,
    pub hypomorph: Option<&'a str>,
    pub excluded: bool,
    pub specific: bool,
    /// Predicted loss of function can inform follow-up without proving pathogenicity.
    pub predicted: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Rule {
    Single,
    Recessive,
    Hemizygous,
    SpecificHomozygous,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Genotype {
    Reference,
    Unknown,
    Het,
    Hom,
    Hemi,
}

impl Genotype {
    pub(super) fn word(self) -> &'static str {
        match self {
            Self::Reference | Self::Unknown => "unknown",
            Self::Het => "het",
            Self::Hom => "hom",
            Self::Hemi => "hemizygous",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Finding {
    Two,
    Unphased,
    Unclear,
}

impl Finding {
    pub(super) fn message(self) -> &'static str {
        match self {
            Self::Two => TWO,
            Self::Unphased => UNPHASED,
            Self::Unclear => UNCLEAR,
        }
    }

    pub(super) fn pair(self) -> Option<&'static str> {
        match self {
            Self::Two => Some("biallelic"),
            Self::Unphased => Some("possibly biallelic"),
            Self::Unclear => None,
        }
    }
}

pub(super) struct Assessment {
    pub rows: Vec<Row>,
    pub finding: Option<Finding>,
    pub deletion: Option<(usize, usize)>,
    pub partial: Option<String>,
    pub proof: Option<String>,
}

pub(super) struct Row {
    pub genotype: Genotype,
    pub interpretation: Option<&'static str>,
    pub report: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Gt {
    alt: u8,
    ploidy: u8,
    half: Option<u8>,
    hap: Option<u8>,
}

fn gt(s: &str) -> Option<Gt> {
    let (a, b, phased) = if let Some((a, b)) = s.split_once('|') {
        (a, Some(b), true)
    } else if let Some((a, b)) = s.split_once('/') {
        (a, Some(b), false)
    } else {
        (s, None, false)
    };
    let (alt, ploidy, half, hap) = match (a, b) {
        ("0", None) => (0, 1, None, None),
        ("1", None) => (1, 1, None, None),
        ("0", Some("0")) => (0, 2, None, None),
        ("1", Some("1")) => (2, 2, None, None),
        ("1", Some("0")) => (1, 2, None, phased.then_some(0)),
        ("0", Some("1")) => (1, 2, None, phased.then_some(1)),
        ("1", Some(".")) => (1, 2, Some(0), None),
        (".", Some("1")) => (1, 2, Some(1), None),
        _ => return None,
    };
    Some(Gt {
        alt,
        ploidy,
        half,
        hap,
    })
}

fn supported(call: &Call<'_>, gt: Gt) -> bool {
    let q = call.quality;
    if q.flagged || q.gq.is_none_or(|g| g < q.floor.gq) || q.dp.is_none_or(|d| d < q.floor.dp) {
        return false;
    }
    let Some((r, a)) = q.ad.and_then(|ad| ad.split_once(',')) else {
        return false;
    };
    let (Ok(r), Ok(a)) = (r.parse::<u64>(), a.parse::<u64>()) else {
        return false;
    };
    let Some(total) = r
        .checked_add(a)
        .filter(|&n| n > 0 && i128::from(n) >= q.floor.dp)
    else {
        return false;
    };
    let fraction = a as f64 / total as f64;
    match (gt.alt, gt.ploidy) {
        (0, _) => fraction <= 0.2,
        (1, 2) => (0.2..=0.8).contains(&fraction),
        _ => fraction >= 0.8,
    }
}

fn chrom(s: &str) -> &str {
    s.strip_prefix("chr").unwrap_or(s)
}

fn par(key: &VKey) -> bool {
    const PAR: &str = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../assets/par_grch38.bed"
    ));
    PAR.lines().any(|row| {
        let mut fields = row.split_whitespace();
        let c = fields.next().unwrap_or("");
        let a = fields.next().and_then(|s| s.parse::<i128>().ok());
        let b = fields.next().and_then(|s| s.parse::<i128>().ok());
        chrom(c) == chrom(&key.0) && a.zip(b).is_some_and(|(a, b)| a < key.1 && key.1 <= b)
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Dosage {
    NoneLeft,
    One,
    Two,
    Unknown,
    Conflict,
}

fn phase_set(ps: Option<&str>) -> Option<&str> {
    ps.filter(|s| !matches!(*s, "." | ""))
}

fn deletion_phase(d: &Deletion) -> Option<(&str, u8)> {
    Some((phase_set(d.ps.as_deref())?, gt(d.gt.as_deref()?)?.hap?))
}

fn qualifies(d: &Deletion) -> bool {
    matches!(d.class.as_deref(), Some("4" | "5"))
}

fn deletion_copies(d: &Deletion) -> Option<usize> {
    if d.remaining.is_some() && d.expected != Some(2) {
        return None;
    }
    d.remaining.or_else(|| {
        let g = gt(d.gt.as_deref()?)?;
        (g.ploidy == 2 && g.half.is_none() && g.alt > 0).then_some(usize::from(2 - g.alt))
    })
}

fn called(d: &Deletion) -> bool {
    d.remaining.is_some() || d.gt.as_deref().and_then(gt).is_some_and(|g| g.alt > 0)
}

fn at_site(d: &Deletion, key: &VKey) -> bool {
    chrom(&d.chrom) == chrom(&key.0) && d.start <= key.1 && key.1 <= d.end
}

fn overlap(a: &Deletion, b: &Deletion) -> bool {
    chrom(&a.chrom) == chrom(&b.chrom) && a.start <= b.end && b.start <= a.end
}

fn dosage(
    key: &VKey,
    deletions: &[Deletion],
    copies: Option<(f64, f64)>,
) -> (Dosage, Option<usize>) {
    let mut one = None;
    let mut unresolved = false;
    let mut two = false;
    let mut sets = BTreeMap::new();
    let end = key.1.saturating_add(key.2.len().saturating_sub(1) as i128);
    for (i, d) in deletions.iter().enumerate() {
        if !called(d) || chrom(&d.chrom) != chrom(&key.0) || d.start > end || key.1 > d.end {
            continue;
        }
        if !at_site(d, key) || end > d.end {
            unresolved = true;
            continue;
        }
        match deletion_copies(d) {
            Some(0) => return (Dosage::NoneLeft, None),
            Some(1) => {
                if let Some((ps, hap)) = deletion_phase(d)
                    && *sets.entry(ps).or_insert(hap) != hap
                {
                    return (Dosage::Conflict, None);
                }
                if let Some(first) = one {
                    let a: &Deletion = &deletions[first];
                    if (a.start, a.end) != (d.start, d.end)
                        && (deletion_phase(a).is_none() || deletion_phase(a) != deletion_phase(d))
                    {
                        unresolved = true;
                    }
                    if qualifies(d) && !qualifies(a) {
                        one = Some(i);
                    }
                } else {
                    one = Some(i);
                }
            }
            Some(2) => two = true,
            _ => unresolved = true,
        }
    }
    if one.is_some() && two {
        (Dosage::Conflict, None)
    } else if unresolved {
        (Dosage::Unknown, None)
    } else if one.is_some() {
        (Dosage::One, one)
    } else {
        let whole = |cn: f64| {
            let nearest = cn.round();
            (cn >= 0.0 && (cn - nearest).abs() <= super::sections::KARYOTYPE_TOL).then_some(nearest)
        };
        let base = match (chrom(&key.0), par(key), copies) {
            ("X", false, Some((x, _))) | ("Y", false, Some((_, x))) => match whole(x) {
                Some(0.0) => Dosage::NoneLeft,
                Some(1.0) => Dosage::One,
                Some(2.0) => Dosage::Two,
                _ => Dosage::Unknown,
            },
            ("X" | "Y", false, None) => Dosage::Unknown,
            _ => Dosage::Two,
        };
        (base, None)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Relation {
    Cis,
    Trans,
    Conflict,
}

fn join_relation(current: &mut Option<Relation>, next: Relation) {
    *current = Some(if current.is_some_and(|r| r != next) {
        Relation::Conflict
    } else {
        next
    });
}

fn complementary(a: &Call<'_>, ag: Gt, b: &Call<'_>, bg: Gt) -> bool {
    ag.half.zip(bg.half).is_some_and(|(x, y)| x != y)
        && chrom(&a.key.0) == chrom(&b.key.0)
        && a.key.1 == b.key.1
        && a.key.2 == b.key.2
        && a.key.3 != b.key.3
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn union(parent: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(parent, a), root(parent, b));
    parent[a.max(b)] = a.min(b);
}

fn label(k: &VKey) -> String {
    format!("{}:{} {}>{}", k.0, k.1, k.2, k.3)
}

/// The only rule used by either card. Inputs describe raw calls and
/// external evidence. The result supplies genotype, eligibility, and the
/// interpretation to print. Reporting code never infers copies from GT.
pub(super) fn evaluate(
    calls: &[Call<'_>],
    deletions: &[Deletion],
    copies: Option<(f64, f64)>,
    rule: Rule,
) -> Assessment {
    let parsed: Vec<_> = calls.iter().map(|c| gt(c.gt)).collect();
    let good: Vec<_> = calls
        .iter()
        .zip(&parsed)
        .map(|(c, g)| !c.excluded && g.is_some_and(|g| supported(c, g)))
        .collect();
    let mut observed = BTreeMap::new();
    let mut disputed = BTreeSet::new();
    for ((c, g), good) in calls.iter().zip(&parsed).zip(&good) {
        if let Some(g) = g.filter(|g| *good && g.half.is_none()) {
            let dose = (g.alt, g.ploidy);
            if *observed.entry(c.key).or_insert(dose) != dose {
                disputed.insert(c.key);
            }
        }
    }
    let mut conflict = !disputed.is_empty();
    for (i, a) in deletions.iter().enumerate() {
        if !qualifies(a) || !called(a) {
            continue;
        }
        let copy_number = deletion_copies(a);
        conflict |= copy_number == Some(0);
        if let Some((set, haplotype)) = deletion_phase(a) {
            conflict |= deletions.iter().skip(i + 1).any(|b| {
                qualifies(b)
                    && overlap(a, b)
                    && deletion_phase(b).is_some_and(|(other_set, other_hap)| {
                        set == other_set && haplotype != other_hap
                    })
            });
        }
    }
    let mut uncertain_keys = BTreeSet::new();
    let mut row_cn1 = vec![None; calls.len()];
    let mut zyg = Vec::with_capacity(calls.len());
    for (i, c) in calls.iter().enumerate() {
        let (local, deletion) = dosage(c.key, deletions, copies);
        let d = if c.excluded || parsed[i].is_some_and(|g| g.alt == 0) && !disputed.contains(c.key)
        {
            Genotype::Reference
        } else if matches!(local, Dosage::NoneLeft | Dosage::Conflict) || disputed.contains(c.key) {
            conflict = true;
            uncertain_keys.insert(c.key);
            Genotype::Unknown
        } else if let Some(g) = parsed[i].filter(|_| good[i]) {
            match (local, g.alt, g.ploidy, g.half) {
                (Dosage::Two, 2, 2, None) => Genotype::Hom,
                (Dosage::Two, 1, 2, None) => Genotype::Het,
                (Dosage::Two, 1, 2, Some(_))
                    if calls.iter().enumerate().any(|(j, b)| {
                        good[j]
                            && !disputed.contains(b.key)
                            && dosage(b.key, deletions, copies).0 == Dosage::Two
                            && parsed[j].is_some_and(|bg| complementary(c, g, b, bg))
                    }) =>
                {
                    Genotype::Het
                }
                (Dosage::One, 2, 2, None) if deletion.is_some() => {
                    row_cn1[i] = deletion;
                    Genotype::Hemi
                }
                (Dosage::One, 1, 1, None) => {
                    row_cn1[i] = deletion;
                    Genotype::Hemi
                }
                (Dosage::One, _, 2, _) | (Dosage::Unknown, 2, 2, _) => {
                    conflict = true;
                    uncertain_keys.insert(c.key);
                    Genotype::Unknown
                }
                _ => Genotype::Unknown,
            }
        } else {
            Genotype::Unknown
        };
        zyg.push(d);
    }

    let keys: BTreeSet<_> = calls
        .iter()
        .zip(&zyg)
        .filter(|(_, z)| !matches!(z, Genotype::Unknown | Genotype::Reference))
        .map(|(c, _)| c.key)
        .collect();
    let keys: Vec<_> = keys.into_iter().collect();
    let indexes: BTreeMap<_, _> = keys.iter().enumerate().map(|(i, &k)| (k, i)).collect();
    let mut parent: Vec<_> = (0..keys.len()).collect();
    let mut redundant = BTreeSet::new();
    for &key in &keys {
        let rows = || {
            calls.iter().zip(&zyg).filter(|(c, z)| {
                c.key == key && !matches!(z, Genotype::Unknown | Genotype::Reference)
            })
        };
        let parts: BTreeSet<_> = rows()
            .flat_map(|(c, _)| c.joined)
            .filter(|&p| p != key && indexes.contains_key(p))
            .collect();
        let placed = rows().any(|(c, z)| {
            *z != Genotype::Het
                || (phase_set(c.ps).is_some() && gt(c.gt).is_some_and(|g| g.hap.is_some()))
        });
        if placed || parts.len() <= 1 {
            for p in parts {
                union(&mut parent, indexes[key], indexes[p]);
            }
        } else {
            redundant.insert(key);
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, c) in calls.iter().enumerate() {
        if !matches!(zyg[i], Genotype::Unknown | Genotype::Reference) && !redundant.contains(c.key)
        {
            groups
                .entry(root(&mut parent, indexes[c.key]))
                .or_default()
                .push(i);
        }
    }
    let groups: Vec<_> = groups.into_values().collect();
    let mut placed = Vec::new();
    for members in &groups {
        let mut sets: BTreeMap<(&str, &str), Option<(u8, usize)>> = BTreeMap::new();
        for &i in members {
            let c = &calls[i];
            if zyg[i] == Genotype::Het
                && let (Some(ps), Some(hap)) = (phase_set(c.ps), parsed[i].and_then(|g| g.hap))
            {
                sets.entry((chrom(&c.key.0), ps))
                    .and_modify(|old| {
                        if old.is_some_and(|(h, _)| h != hap) {
                            *old = None;
                        }
                    })
                    .or_insert(Some((hap, i)));
            }
        }
        placed.push(sets);
    }

    let mut edges = vec![Vec::new(); groups.len()];
    let mut proof_pair = None;
    for (i, a) in placed.iter().enumerate() {
        for (j, b) in placed.iter().enumerate().skip(i + 1) {
            let mut relation = None;
            let mut witness = None;
            for (set, v) in a {
                if let Some(w) = b.get(set) {
                    match (*v, *w) {
                        (Some((x, _)), Some((y, _))) if x == y => {
                            join_relation(&mut relation, Relation::Cis)
                        }
                        (Some((_, x)), Some((_, y))) => {
                            join_relation(&mut relation, Relation::Trans);
                            if !calls[x].predicted
                                && !calls[y].predicted
                                && (calls[x].hypomorph.is_none() || calls[y].hypomorph.is_none())
                            {
                                witness.get_or_insert((x, y, Some(set.1)));
                            }
                        }
                        _ => join_relation(&mut relation, Relation::Conflict),
                    }
                }
            }
            for &x in &groups[i] {
                for &y in &groups[j] {
                    if zyg[x] == Genotype::Het
                        && zyg[y] == Genotype::Het
                        && parsed[x]
                            .zip(parsed[y])
                            .is_some_and(|(xg, yg)| complementary(&calls[x], xg, &calls[y], yg))
                    {
                        join_relation(&mut relation, Relation::Trans);
                        if !calls[x].predicted
                            && !calls[y].predicted
                            && (calls[x].hypomorph.is_none() || calls[y].hypomorph.is_none())
                        {
                            witness.get_or_insert((x, y, None));
                        }
                    }
                }
            }
            match relation {
                Some(Relation::Conflict) => conflict = true,
                Some(rel) => {
                    let trans = rel == Relation::Trans;
                    edges[i].push((j, trans));
                    edges[j].push((i, trans));
                    if trans && let Some((x, y, ps)) = witness {
                        proof_pair.get_or_insert((x, y, ps));
                    }
                }
                None => {}
            }
        }
    }
    let mut haplotypes = vec![None; groups.len()];
    for i in 0..groups.len() {
        if haplotypes[i].is_some() {
            continue;
        }
        haplotypes[i] = Some(false);
        let mut queue = VecDeque::from([i]);
        while let Some(v) = queue.pop_front() {
            let h = haplotypes[v].unwrap_or(false);
            for &(u, trans) in &edges[v] {
                let expected = h ^ trans;
                if let Some(actual) = haplotypes[u] {
                    conflict |= expected != actual;
                } else {
                    haplotypes[u] = Some(expected);
                    queue.push_back(u);
                }
            }
        }
    }

    let mut proof_del = None;
    let mut possible_del = None;
    for (group, sets) in groups.iter().zip(placed.iter()) {
        for &i in group {
            let c = &calls[i];
            if let Some(j) = row_cn1[i].filter(|&j| qualifies(&deletions[j])) {
                possible_del.get_or_insert((i, j));
                if c.hypomorph.is_some() && parsed[i].is_some_and(|g| g.ploidy == 2) {
                    conflict = true;
                    uncertain_keys.insert(c.key);
                } else if !c.predicted {
                    proof_del.get_or_insert((i, j, None));
                }
            }
            if zyg[i] != Genotype::Het {
                continue;
            }
            for (j, d) in deletions.iter().enumerate().filter(|(_, d)| {
                qualifies(d) && chrom(&d.chrom) == chrom(&c.key.0) && deletion_copies(d) == Some(1)
            }) {
                possible_del.get_or_insert((i, j));
                if let Some((ps, deleted)) = deletion_phase(d)
                    && let Some(placement) = sets.get(&(chrom(&d.chrom), ps))
                {
                    // Only a placement of this raw call may prove trans.
                    let this = (phase_set(c.ps) == Some(ps))
                        .then(|| parsed[i].and_then(|g| g.hap))
                        .flatten();
                    if placement.is_none() {
                        conflict = true;
                    }
                    if !c.predicted && this.is_some_and(|h| h != deleted) {
                        if deletions.iter().any(|o| {
                            overlap(d, o)
                                && (deletion_copies(o) == Some(0)
                                    || deletion_phase(o).is_some_and(|(other, drop)| {
                                        sets.get(&(chrom(&o.chrom), other))
                                            .is_some_and(|p| p.is_none_or(|(hap, _)| hap == drop))
                                    }))
                        }) {
                            conflict = true;
                        } else {
                            proof_del.get_or_insert((i, j, Some(ps)));
                        }
                    }
                }
            }
        }
    }

    let hom = zyg.iter().enumerate().position(|(i, z)| {
        *z == Genotype::Hom
            && !calls[i].predicted
            && calls[i].hypomorph.is_none()
            && (rule != Rule::SpecificHomozygous || calls[i].specific)
    });
    let pair_rule = matches!(rule, Rule::Recessive | Rule::Hemizygous);
    let mut proof = None;
    let mut partial = None;
    let finding = if conflict {
        Some(Finding::Unclear)
    } else if let Some(i) = hom.filter(|_| rule != Rule::Single) {
        proof = Some(format!("homozygous call at {}", label(calls[i].key)));
        Some(Finding::Two)
    } else if pair_rule {
        if let Some((i, j, ps)) = proof_del {
            let source = ps.map_or_else(
                || String::from(" (on the one remaining copy)"),
                |set| format!(" in trans (read-backed phase set {set})"),
            );
            proof = Some(format!(
                "{} and {}{source}",
                label(calls[i].key),
                deletions[j].text
            ));
            partial = calls[i].hypomorph.map(str::to_owned);
            Some(Finding::Two)
        } else if let Some((i, j, ps)) = proof_pair {
            let source = ps.map_or("one split multiallelic call".into(), |s| {
                format!("read-backed phase set {s}")
            });
            proof = Some(format!(
                "{} and {} in trans ({source})",
                label(calls[i].key),
                label(calls[j].key)
            ));
            partial = calls[i].hypomorph.or(calls[j].hypomorph).map(str::to_owned);
            Some(Finding::Two)
        } else if groups.len() >= 2 || possible_del.is_some() {
            Some(Finding::Unphased)
        } else {
            None
        }
    } else {
        None
    };

    let rows = zyg
        .into_iter()
        .zip(calls)
        .map(|(z, c)| {
            let genotype = if uncertain_keys.contains(c.key) {
                Genotype::Unknown
            } else {
                z
            };
            let interpretation = if genotype == Genotype::Reference {
                None
            } else if finding == Some(Finding::Unclear) {
                Some(UNCLEAR)
            } else if genotype == Genotype::Unknown {
                Some(UNCERTAIN)
            } else {
                finding.map(Finding::message)
            };
            let report = genotype != Genotype::Reference
                && (rule == Rule::Single
                    || match rule {
                        Rule::Hemizygous if genotype == Genotype::Hemi => true,
                        Rule::SpecificHomozygous => genotype == Genotype::Hom && c.specific,
                        _ => {
                            genotype != Genotype::Unknown
                                && matches!(finding, Some(Finding::Two | Finding::Unphased))
                        }
                    });
            Row {
                genotype,
                interpretation,
                report,
            }
        })
        .collect();
    Assessment {
        rows,
        finding,
        deletion: proof_del.map(|(i, j, _)| (i, j)).or(possible_del),
        partial,
        proof,
    }
}
