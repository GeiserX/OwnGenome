//! `og family check`: for every pair of sequenced members, the relatedness
//! the pedigree implies against the one somalier relate measured. Exits 1
//! when a pair disagrees: a sample swap, or a wrong line in the pedigree.
//!
//! Relatedness alone cannot see a swap that keeps every pair's
//! relationship: a father's and mother's samples swapped, or a brother's
//! and sister's. With `--samples` (somalier relate's `samples.tsv`) each
//! sequenced member's sex is read from the reads, by somalier's own rule
//! ([`chrx_sex`] on chrX, then the chrY depth), and compared with the
//! pedigree's. A difference also exits 1 and names the likely swap. No
//! pedigree sex, too few chrX sites, or chrY depth that does not confirm
//! the chrX reading leave the member `not_checked`, never a mismatch.
//! `--sex-out` keeps these verdicts in a table of their own, written with
//! the pairs table, also when the check exits 1.
//!
//! Both tables name the run they belong to ([`og_pedigree::run_mark`]).
//! `--refused-report` is the family's report: when the check exits 1 over
//! the data, it writes the refusal there, in place of an earlier report. When
//! the check passes, a refusal of an earlier check there is removed.
//!
//! `--pedigree` is for a joint call made earlier (`FAMILY_IBD_ONLY`): the
//! check exits 1 when that pedigree no longer says what `--members`, written
//! with the joint call, says of the sequenced members and their ancestors.

use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use og_pedigree::{
    DISTANT, Die, Kinship, Members, build_members, cell, declared_relationship, degree,
    family_rows, missing, read_members, read_pedigree, read_table,
};
use pycompat::fmt::fixed;

use og_pedigree::run_mark;

use super::args::{Args, Kind, Spec};
use super::{Result, print_out, write_file};

pub const SPEC: Spec = Spec {
    prog: "og family check",
    usage: "usage: og family check [-h] --members MEMBERS --pairs PAIRS [--samples SAMPLES] --out OUT\n                       [--sex-out SEX_OUT] [--pedigree PEDIGREE] [--refused-report FILE]\n",
    options: &[
        ("--members", Kind::One),
        ("--pairs", Kind::One),
        ("--samples", Kind::One),
        ("--out", Kind::One),
        ("--sex-out", Kind::One),
        ("--pedigree", Kind::One),
        ("--refused-report", Kind::One),
    ],
    required: &["--members", "--pairs", "--out"],
};

/// somalier relate needs this many sites both samples have a genotype at
/// before its relatedness is read as a verdict.
const MIN_SITES: i128 = 1000;
/// A parent and child share an allele at every site: the share of sites
/// where they are opposite homozygotes (IBS0) stays near 0. Full siblings
/// share no allele by descent at about a quarter of the genome, so they are
/// opposite homozygotes at a few percent of common sites. A declared parent
/// and child above it is a mismatch; declared full siblings at or below it
/// are a warning (see [`verdict`]).
const PARENT_CHILD_MAX_IBS0: f64 = 0.01;

/// The limits that decide a stop: under second degree, first degree and the
/// same person ([`og_pedigree::BINS`]).
const LIMITS: [f64; 3] = [0.177, 0.354, 0.707];
/// An expected value this near to one of [`LIMITS`] falls on either side of
/// it in correct families: 0.375 for three-quarter siblings does. 0.25 and
/// 0.5, the usual second and first degree, are farther from all three (0.073
/// or more), so they keep the limits as they are.
const NEAR_LIMIT: f64 = 0.07;
/// How far somalier's number may lie from the expected one for a pair the
/// limits cannot judge: this, and a third of the two people's summed
/// inbreeding coefficients, because the spread grows with them. About three
/// standard deviations in simulated families (17,000 sites): 0.039 for
/// three-quarter siblings and for a grandparent of a child of first
/// cousins, 0.055 where the parents are uncle and niece, 0.073 and 0.085
/// where they are full siblings.
const FAR: f64 = 0.12;

/// What somalier should measure for a pair.
struct Expected {
    /// Twice the kinship, as the pedigree gives it.
    kinship: f64,
    /// The two people's inbreeding coefficients, summed.
    inbreeding: f64,
    /// Those of the two whose parents are related.
    inbred: String,
}

impl Expected {
    fn new(kin: &mut Kinship, x: &str, y: &str) -> Expected {
        let kinship = 2.0 * kin.phi(x, y);
        let of = [x, y].map(|p| (p, 2.0 * kin.phi(p, p) - 1.0));
        let inbred: Vec<&str> = of
            .iter()
            .filter(|(_, f)| *f > 0.0)
            .map(|(p, _)| *p)
            .collect();
        Expected {
            kinship,
            inbreeding: of.iter().map(|(_, f)| f).sum(),
            inbred: inbred.join(" and "),
        }
    }

    /// The kinship on somalier's scale. somalier divides (shared
    /// heterozygous sites - 2 x opposite homozygotes) by the mean number of
    /// heterozygous sites, and a stretch a person holds twice has none: 0.375
    /// for a grandparent of a child of first cousins becomes 0.323.
    fn somalier(&self) -> f64 {
        2.0 * (self.kinship - self.inbreeding) / (2.0 - self.inbreeding)
    }

    /// The degree limits cannot judge this pair: its two values are in
    /// different degrees, or somalier's lies beside a limit.
    fn unclear(&self) -> bool {
        let e = self.somalier();
        degree(e) != degree(self.kinship) || LIMITS.iter().any(|l| (e - l).abs() < NEAR_LIMIT)
    }

    /// Why a measured value near the expected one is in another degree.
    fn why(&self, declared: &str, rel: f64) -> String {
        let (e, got) = (fixed(self.somalier(), 3), degree(rel));
        let because = if self.inbreeding > 0.0 && rel < self.kinship {
            format!(
                "The parents of {} are related in the pedigree, and that lowers somalier's number \
                 (about {e} expected, {} measured)",
                self.inbred,
                fixed(rel, 3)
            )
        } else {
            format!(
                "The value expected for this pair ({e}) is near the limit between two degrees, so \
                 somalier can measure either ({} measured)",
                fixed(rel, 3)
            )
        };
        format!(
            "declared {declared}, somalier measures {got}. {because}. This check cannot rule out \
             that a close relative's sample is in this place. Check the samples."
        )
    }
}

/// somalier's own chrX sex rule (relate.nim, `add_parents_and_check_sex`):
/// more than 10 chrX sites, heterozygous over homozygous-ALT under 0.05 is
/// male and over 0.4 female; under 6% of sites with a middling allele
/// balance (`middling`: `None` when somalier wrote no such column, as older
/// releases did; `Some(None)` for a value that is no number, which fails).
/// `og qc sample` applies the same rule.
pub fn chrx_sex(n: f64, het: f64, hom: f64, middling: Option<Option<f64>>) -> Option<&'static str> {
    if let Some(m) = middling {
        match m {
            Some(m) if m < 0.06 => {}
            _ => return None,
        }
    }
    if n <= 10.0 {
        return None;
    }
    if hom == 0.0 {
        return (het > 0.0).then_some("female");
    }
    let ratio = het / hom;
    if ratio < 0.05 {
        Some("male")
    } else if ratio > 0.4 {
        Some("female")
    } else {
        None
    }
}

/// somalier's chrY rule: twice the chrY depth over the depth at its sites.
/// Under this a chrX-male sample has an "apparent loss of Y"; over it a
/// chrX-female sample has "apparent Y".
const Y_RATIO: f64 = 0.4;

/// (verdict, reason) for one sequenced member, from its row of somalier's
/// samples table and the pedigree sex.
fn sex_verdict(
    row: Option<&indexmap::IndexMap<String, String>>,
    declared: Option<&str>,
) -> (&'static str, String) {
    let Some(declared) = declared else {
        return ("not_checked", "the pedigree gives no sex".to_owned());
    };
    let Some(row) = row else {
        return (
            "not_checked",
            "somalier's samples table has no row for this sample".to_owned(),
        );
    };
    let num = |k: &str| {
        row.get(k)
            .and_then(|v| pycompat::num::parse_float(v).ok())
            .filter(|v| !v.is_nan())
    };
    let middling = row.get("p_middling_ab").map(|_| num("p_middling_ab"));
    let x = match (num("X_n"), num("X_het"), num("X_hom_alt")) {
        (Some(n), Some(het), Some(hom)) => chrx_sex(n, het, hom, middling),
        _ => None,
    };
    let Some(x) = x else {
        return (
            "not_checked",
            format!(
                "somalier could not tell the sex from {} chrX sites (it needs more than 10 with \
                 reads, and allele balances that look like one person)",
                row.get("X_n").map_or("0", String::as_str)
            ),
        );
    };
    // A chrY reading only where somalier had chrY sites and a depth.
    let y = match (num("Y_n"), num("Y_depth_mean"), num("gt_depth_mean")) {
        (Some(n), Some(y), Some(gt)) if n > 0.0 && gt > 0.0 => Some(2.0 * y / gt),
        _ => None,
    };
    let inferred = match (x, y) {
        ("male", None) => {
            return (
                "not_checked",
                "chrX looks male, but somalier has no chrY depth to confirm it".to_owned(),
            );
        }
        ("male", Some(r)) if r < Y_RATIO => {
            return (
                "not_checked",
                format!(
                    "chrX looks male, but chrY has little depth (ratio {}): a loss of chrY, \
                     a 45,X sample, or a callset without chrY",
                    fixed(r, 2)
                ),
            );
        }
        ("female", Some(r)) if r > Y_RATIO => {
            return (
                "not_checked",
                format!(
                    "chrX is heterozygous like a female sample but chrY has reads (ratio {}): \
                     a sex-chromosome aneuploidy or a mixed sample",
                    fixed(r, 2)
                ),
            );
        }
        (x, _) => x,
    };
    if inferred == declared {
        ("ok", format!("{inferred}, as declared"))
    } else {
        (
            "mismatch",
            format!("declared {declared}, but the reads look {inferred}"),
        )
    }
}

/// The members whose samples may have been swapped with `x`'s: the other
/// parent of a child of `x`, and a sibling of `x` of the other declared sex.
fn swap_partners(x: &str, members: &Members) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let Some(mx) = members.get(x) else {
        return out;
    };
    let sequenced = |s: &str| members.get(s).is_some_and(|m| m.sequenced);
    for m in members.values() {
        let parents: Vec<&str> = m.parents().collect();
        if parents.contains(&x) {
            for p in parents {
                if p != x && sequenced(p) {
                    let entry = format!("{p} (the other parent)");
                    if !out.contains(&entry) {
                        out.push(entry);
                    }
                }
            }
        }
    }
    let mine: Vec<&str> = mx.parents().collect();
    let mut sibs: Vec<(&String, &og_pedigree::Member)> = members
        .iter()
        .filter(|(s, m)| {
            s.as_str() != x
                && m.sequenced
                && m.sex.is_some()
                && m.sex != mx.sex
                && m.parents().any(|p| mine.contains(&p))
        })
        .collect();
    sibs.sort_by(|a, b| a.0.cmp(b.0));
    for (s, _) in sibs {
        out.push(format!("{s} (a sibling of the other sex)"));
    }
    out
}

/// What [`sex_check`] found.
#[derive(Default)]
struct SexCheck {
    /// The stdout lines.
    say: String,
    /// The warnings.
    warn: String,
    /// The mismatches, with their likely swaps.
    bad: Vec<String>,
    /// The rows of `--sex-out`: sample, verdict, reason, run.
    table: String,
}

/// The sex check of every sequenced member against somalier's samples
/// table.
fn sex_check(
    samples_path: &str,
    members: &Members,
    seq: &[&String],
    mark: &str,
) -> std::result::Result<SexCheck, Die> {
    let mut rows = HashMap::new();
    for r in read_table(samples_path, true)? {
        let id = cell(&r, "sample_id", samples_path)?.to_owned();
        rows.insert(id, r);
    }
    let mut out = SexCheck::default();
    for x in seq {
        let declared = members.get(x.as_str()).and_then(|m| m.sex.as_deref());
        let (v, why) = sex_verdict(rows.get(x.as_str()), declared);
        out.say.push_str(&format!("{x}: sex {v}; {why}\n"));
        out.table.push_str(&format!("{x}\t{v}\t{why}\t{mark}\n"));
        match v {
            "ok" => {}
            "mismatch" => {
                let partners = swap_partners(x, members);
                let mut line = format!("{x}: {why}");
                if !partners.is_empty() {
                    line.push_str(&format!("; a sample swap with {}?", partners.join(" or ")));
                }
                out.bad.push(line);
            }
            _ => out
                .warn
                .push_str(&format!("WARNING: {x}: sex not checked: {why}\n")),
        }
    }
    Ok(out)
}

/// The sequenced members and their ancestors whose sex or parents differ
/// between the members of the joint call and the pedigree as it is now.
/// Anyone else, and who is whose partner, has no part in the check.
fn changed(then: &Members, now: &Members) -> Vec<String> {
    let mut todo: Vec<&str> = then
        .iter()
        .filter(|(_, m)| m.sequenced)
        .map(|(s, _)| s.as_str())
        .collect();
    let (mut seen, mut out) = (BTreeSet::new(), BTreeSet::new());
    while let Some(x) = todo.pop() {
        if !seen.insert(x) {
            continue;
        }
        let (a, b) = (then.get(x), now.get(x));
        let of = |m: Option<&og_pedigree::Member>| {
            m.map(|m| (m.sex.clone(), m.father.clone(), m.mother.clone()))
        };
        if of(a) != of(b) {
            out.insert(x.to_owned());
        }
        todo.extend(a.into_iter().flat_map(og_pedigree::Member::parents));
    }
    out.into_iter().collect()
}

/// (verdict, reason) for one pair.
fn verdict(
    declared: &str,
    pair: &Expected,
    rel: f64,
    ibs0_rate: f64,
    n: i128,
) -> (&'static str, String) {
    if n < MIN_SITES {
        return (
            "not_checked",
            format!(
                "somalier compared the two at {n} sites, fewer than {MIN_SITES}: too few to tell \
                 (a sliced or targeted sample, or the wrong sites file)"
            ),
        );
    }
    let expected = pair.kinship;
    let (want, got) = (degree(expected), degree(rel));
    if expected >= 0.177 {
        let e = pair.somalier();
        // Unrelated people always stop, also where the parents are so closely
        // related that the allowed distance would reach down to them.
        let far = (rel - e).abs() > FAR + pair.inbreeding / 3.0 || got == "unrelated";
        if pair.unclear() && far && got == want {
            return (
                "mismatch",
                format!(
                    "declared {declared}, but somalier measures {} ({got}), far from the {} this \
                     pedigree gives",
                    fixed(rel, 3),
                    fixed(e, 3)
                ),
            );
        }
        if got != want && (far || !pair.unclear()) {
            return (
                "mismatch",
                format!("declared {declared} ({want}), but somalier measures {got}"),
            );
        }
        if declared == "parent-child" && ibs0_rate > PARENT_CHILD_MAX_IBS0 {
            return (
                "mismatch",
                format!(
                    "{got}, but opposite homozygotes at {}% of sites: a parent and \
                     child share an allele at every site (siblings do not)",
                    fixed(100.0 * ibs0_rate, 1)
                ),
            );
        }
        // A warning, not a stop: the 1% cut is not validated for siblings
        // on somalier's panel across ancestry, marker coverage and related
        // parents (who lower siblings' IBS0).
        if declared == "full siblings" && ibs0_rate <= PARENT_CHILD_MAX_IBS0 {
            let rate = fixed(100.0 * ibs0_rate, 1);
            if got != want {
                return (
                    "warn",
                    format!(
                        "{} Opposite homozygotes are at only {rate}% of sites, the pattern of a \
                         parent and child, and related parents lower that number too: check this \
                         pedigree line",
                        pair.why(declared, rel)
                    ),
                );
            }
            return (
                "warn",
                format!(
                    "{got}, but opposite homozygotes at only {rate}% of sites, the pattern of a \
                     parent and child, who share an allele at every site (full siblings usually \
                     do not). The 1% cut is not validated for siblings across ancestry, marker \
                     coverage and related parents: check this pedigree line"
                ),
            );
        }
        if got != want {
            return ("warn", pair.why(declared, rel));
        }
        return ("ok", format!("{got}, as declared"));
    }
    // Related beyond third degree: somalier cannot tell such a pair from
    // unrelated people, so a low value agrees but is no "unrelated, as declared".
    if declared == DISTANT && got == "unrelated" {
        return (
            "ok",
            format!(
                "below third degree, as expected for {declared}: somalier cannot tell relatives \
                 beyond third degree from unrelated people"
            ),
        );
    }
    if rel >= 0.354 {
        return (
            "mismatch",
            format!("declared {declared}, but somalier measures {got}"),
        );
    }
    if got != want && rel > expected {
        return (
            "warn",
            format!("declared {declared}, somalier measures {got}: closer than the pedigree says"),
        );
    }
    // A third-degree pair varies a lot around 0.125, so a lower bin is a
    // warning, never a stop; it is still no "as declared".
    if got != want {
        return (
            "warn",
            format!(
                "declared {declared} ({want}), but somalier measures {got}: more distant than the \
                 pedigree says"
            ),
        );
    }
    ("ok", format!("{got}, as declared"))
}

/// Why somalier's numbers for one pair are no measurement, or None.
/// A `nan` (or `inf`) relatedness compares false with everything, so
/// [`verdict`] would bin it as unrelated and call a pair declared unrelated
/// or distant ok. A negative count, or more opposite homozygotes (ibs0) or
/// identical genotypes (ibs2) than sites, is no count somalier can make.
/// somalier 0.3.7 divides by the heterozygous calls of the two samples at
/// their shared sites (`hets_ab`), raised to 1 when there are none, so with
/// no such call it writes a finite relatedness of 0 or less from no
/// information at all: `hets_ab` 0 is no measurement either. A table with
/// no `hets_ab` column (`hets_ab` None) skips that check.
/// Under [`MIN_SITES`] sites [`verdict`] already says too few to tell, the
/// more useful reason, so only a negative count comes before it.
fn unmeasured(
    rel_text: &str,
    rel: f64,
    ibs0: i128,
    ibs2: i128,
    n: i128,
    hets_ab: Option<i128>,
) -> Option<String> {
    let counts = || {
        format!(
            "somalier gave ibs0 {ibs0}, ibs2 {ibs2} and {n} sites for this pair: not counts \
             of sites, not measured"
        )
    };
    if ibs0 < 0 || ibs2 < 0 || n < 0 {
        return Some(counts());
    }
    if n < MIN_SITES {
        return None;
    }
    if ibs0 > n || ibs2 > n {
        return Some(counts());
    }
    if !rel.is_finite() {
        return Some(format!(
            "somalier gave relatedness '{}' for this pair: not measured",
            rel_text.trim()
        ));
    }
    if hets_ab.is_some_and(|h| h <= 0) {
        return Some(format!(
            "somalier found no heterozygous call in either sample at their {n} shared sites: \
             the overlapping sites did not support a relatedness estimate, not measured"
        ));
    }
    None
}

/// The family's report when the check refuses it: what disagrees, and
/// nothing of an earlier run.
fn refused_report(bad: &[String], mark: &str) -> String {
    let mut s = format!(
        "# Family analysis\n\n{} The data disagree with the pedigree, so the family analysis stopped \
         at the relationship check. It gives no result for this family.\n\n## What disagrees\n\n",
        run_mark::REFUSED
    );
    for b in bad {
        s.push_str(&format!("- {b}\n"));
    }
    s.push_str(
        "\nA sample swap (at the lab or in the samplesheet), or a wrong line in the pedigree. Check both, then run \
         the family analysis again. `relationships.tsv` and `sex_check.tsv` hold every verdict.\n\n",
    );
    s.push_str(&run_mark::line(mark));
    s
}

/// The family's report when the check compared nothing: the pedigree is not
/// the one of the joint call. No result of the earlier pedigree is left in it.
fn unchecked_report(who: &str, mark: &str) -> String {
    format!(
        "# Family analysis\n\n{} The pedigree changed for {who} since the joint call was made and checked, so the \
         check compared nothing, and this report gives no result for this family. Run the whole family step again \
         with this pedigree.\n\n{}",
        run_mark::NOT_CHECKED,
        run_mark::line(mark)
    )
}

/// Whether `text` is, from its first to its last byte, what [`refused_report`]
/// or [`unchecked_report`] writes. Only the names and the reasons can differ: a
/// line more or less, or a mark that is no SHA-256, makes it another report.
fn is_own_refusal(text: &str) -> bool {
    const HOLE: &str = "\0";
    let Some(mark) = run_mark::of_report(text) else {
        return false;
    };
    let hex = |b: u8| matches!(b, b'0'..=b'9' | b'a'..=b'f');
    if mark.len() != 64 || !mark.bytes().all(hex) {
        return false;
    }
    let filled = |form: String| {
        let (head, tail) = form.split_once(HOLE)?;
        text.strip_prefix(head)?.strip_suffix(tail)
    };
    // The two ways a reason of `verdict` and of `sex_verdict` says it disagrees
    let reason = |l: &str| {
        !l.contains('\n')
            && (l.contains(": declared ") || l.contains(", but opposite homozygotes at "))
    };
    filled(unchecked_report(HOLE, mark)).is_some_and(|who| !who.is_empty() && !who.contains('\n'))
        || filled(refused_report(&[HOLE.to_owned()], mark))
            .is_some_and(|bad| bad.split("\n- ").all(reason))
}

/// Removes the refusal of an earlier check at `path`: beside the tables of a
/// check that passed, a reader takes the check as not finished. Any other
/// report stays as it is, also a refusal that somebody added a line to.
fn remove_refusal(path: &str) -> std::result::Result<(), Die> {
    let text = match std::fs::read(path) {
        Ok(bytes) => bytes,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(e) => return Err(Die::io(path, &e)),
    };
    if std::str::from_utf8(&text).is_ok_and(is_own_refusal) {
        match std::fs::remove_file(path) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(Die::one(format!("cannot remove {path}: {e}")));
            }
            _ => {}
        }
    }
    Ok(())
}

pub fn run(a: &Args) -> Result<()> {
    let members_path = a.one("--members").unwrap_or_default();
    let pairs_path = a.one("--pairs").unwrap_or_default();
    let members = read_members(members_path)?;
    let mark = run_mark::of_members(members_path).map_err(|e| Die::io(members_path, &e))?;
    if let Some(p) = a.one("--pedigree") {
        // The rows as they are: family_rows would refuse a person who has
        // the default family name, though this family has another. A families
        // file goes through it, which refuses one that holds more families. A
        // column with no name in it is no family, as in split_families.
        let (mut rows, mut errors) = read_pedigree(p)?;
        if rows.iter().any(|r| !missing(r.get("family"))) {
            rows = family_rows(p, None, None)?.1;
        }
        let (now, bad) = build_members(&rows, &HashMap::new(), p, "");
        errors.extend(bad);
        if !errors.is_empty() {
            return Err(Die::new(errors).into());
        }
        let who = changed(&members, &now);
        if !who.is_empty() {
            let who = who.join(", ");
            if let Some(r) = a.one("--refused-report") {
                write_file(Path::new(r), unchecked_report(&who, &mark).as_bytes())?;
            }
            let lines = vec![format!(
                "{p}: the pedigree changed for {who} since the joint call was made and checked \
                 ({members_path}): run the whole family step again with this pedigree"
            )];
            return Err(Die { lines, code: 1 }.into());
        }
    }
    let mut pairs: HashMap<BTreeSet<String>, indexmap::IndexMap<String, String>> = HashMap::new();
    for r in read_table(pairs_path, true)? {
        let key: BTreeSet<String> = [
            cell(&r, "sample_a", pairs_path)?.to_owned(),
            cell(&r, "sample_b", pairs_path)?.to_owned(),
        ]
        .into_iter()
        .collect();
        pairs.insert(key, r);
    }
    let mut kin = Kinship::new(&members);
    let mut seq: Vec<&String> = members
        .iter()
        .filter(|(_, m)| m.sequenced)
        .map(|(s, _)| s)
        .collect();
    seq.sort();
    let (mut out, mut bad, mut errors) = (Vec::new(), Vec::new(), Vec::new());
    let mut warn = String::new();
    let num_err = |v: &str, k: &str| Die::one(format!("{pairs_path}: {k} '{v}' is not a number"));
    for (i, x) in seq.iter().enumerate() {
        for y in &seq[i + 1..] {
            let key: BTreeSet<String> = [(*x).clone(), (*y).clone()].into_iter().collect();
            let Some(r) = pairs.get(&key) else {
                let all: BTreeSet<&String> = pairs.keys().flatten().collect();
                let all: Vec<&str> = all.into_iter().map(String::as_str).collect();
                errors.push(format!(
                    "somalier relate has no row for {x} and {y}; its samples are: {}",
                    all.join(", ")
                ));
                continue;
            };
            let expected = Expected::new(&mut kin, x, y);
            let e = expected.kinship;
            let d = declared_relationship(x, y, &members, e);
            let float = |k: &str| -> std::result::Result<f64, Die> {
                let v = cell(r, k, pairs_path)?;
                pycompat::num::parse_float(v).map_err(|_| num_err(v, k))
            };
            let int = |k: &str| -> std::result::Result<i128, Die> {
                let v = cell(r, k, pairs_path)?;
                pycompat::num::parse_int(v).map_err(|_| num_err(v, k))
            };
            let (rel, ibs0, ibs2, n) =
                (float("relatedness")?, int("ibs0")?, int("ibs2")?, int("n")?);
            let rate = if n != 0 { ibs0 as f64 / n as f64 } else { 0.0 };
            // An older or hand-made table may have no hets_ab column.
            let hets_ab = match r.get("hets_ab") {
                Some(_) => Some(int("hets_ab")?),
                None => None,
            };
            let rel_text = cell(r, "relatedness", pairs_path)?;
            let (v, mut why) = match unmeasured(rel_text, rel, ibs0, ibs2, n, hets_ab) {
                Some(why) => ("not_checked", why),
                None => verdict(&d, &expected, rel, rate, n),
            };
            // "half siblings" here means one parent in common is named; with
            // the other parent left out, full siblings are not ruled out
            let unnamed = |s: &str| members.get(s).is_some_and(|m| m.parents().count() < 2);
            if v == "mismatch" && d == "half siblings" && rel > e && (unnamed(x) || unnamed(y)) {
                why.push_str(
                    ": they share one named parent and the other parent is not recorded, so they may \
                     be full siblings; if so, name that parent for both in the pedigree (it need not be \
                     sequenced)",
                );
            }
            if v == "mismatch" {
                bad.push(format!("{x} and {y}: {why}"));
            } else if v != "ok" {
                warn.push_str(&format!("WARNING: {x} and {y}: {why}\n"));
            }
            out.push([
                (*x).clone(),
                (*y).clone(),
                d,
                fixed(e, 3),
                fixed(rel, 3),
                ibs0.to_string(),
                fixed(rate, 4),
                ibs2.to_string(),
                n.to_string(),
                v.to_owned(),
                why,
                mark.clone(),
            ]);
        }
    }
    let mut sex = SexCheck::default();
    if let Some(samples) = a.one("--samples").filter(|s| !s.is_empty()) {
        sex = sex_check(samples, &members, &seq, &mark)?;
        warn.push_str(&sex.warn);
        bad.append(&mut sex.bad);
    }
    if !warn.is_empty() {
        eprint!("{warn}");
    }
    if !errors.is_empty() {
        return Err(Die::new(errors).into());
    }
    let mut text = format!(
        "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0\tibs0_rate\tibs2\tsites\tverdict\treason\t{}\n",
        run_mark::COLUMN
    );
    for row in &out {
        text.push_str(&row.join("\t"));
        text.push('\n');
    }
    write_file(
        Path::new(a.one("--out").unwrap_or_default()),
        text.as_bytes(),
    )?;
    if let Some(p) = a.one("--sex-out") {
        let text = format!(
            "sample\tverdict\treason\t{}\n{}",
            run_mark::COLUMN,
            sex.table
        );
        write_file(Path::new(p), text.as_bytes())?;
    }
    let mut say = String::new();
    for row in &out {
        say.push_str(&format!(
            "{} and {}: {}; relatedness {} (expected {}), {} sites: {}\n",
            row[0], row[1], row[2], row[4], row[3], row[8], row[9]
        ));
    }
    say.push_str(&sex.say);
    print_out(&say);
    if !bad.is_empty() {
        if let Some(p) = a.one("--refused-report") {
            write_file(Path::new(p), refused_report(&bad, &mark).as_bytes())?;
        }
        let mut lines = vec!["the data disagree with the pedigree:".to_owned()];
        lines.extend(bad.iter().map(|b| format!("  {b}")));
        lines.push(
            "A sample swap (at the lab or in the samplesheet), or a wrong line in the pedigree. \
             Check the pedigree and the samplesheet; somalier's own tables are beside relationships.tsv."
                .to_owned(),
        );
        return Err(Die { lines, code: 1 }.into());
    }
    if let Some(p) = a.one("--refused-report") {
        remove_refusal(p)?;
    }
    Ok(())
}
