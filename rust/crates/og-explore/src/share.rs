//! The DNA the person shares with each relative, as step 38 measured it.
//!
//! The family folders are found as the live site finds them, by its own
//! code (`og_live::family::family_dirs`): a folder under the root, links
//! followed, that stays inside the root and holds `members.tsv` or
//! `pedigree.tsv`, read by og-pedigree, that lists the run. A table that is
//! a link out of its family folder is read as not there, as the family
//! page reads it (`og_live::family::read_tsv`); a members file that is one
//! leaves the family unread. From each, in name order, every pair
//! of `ibd_pairs.tsv` with the run in it, and that pair's stretches from
//! `ibd_segments.tsv`. A relative in two families is read from the first.
//!
//! Step 38 writes a stretch's first and last marker, 1-based, so a span is
//! `[start - 1, end)`. It measures the stretches where both copies are
//! shared (IBD2) in cM only (`ibd2_cm`), so the per-chromosome totals give
//! the bases of all shared stretches and the cM of both kinds; the cM
//! shared on one copy only is `cm - ibd2_cm`. Nothing is recomputed.

use crate::{Ctx, Layer, State};
use og_map::reference::chrom_index;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

/// Step 38's tables in a family folder. Rows of the contract.
pub const PAIRS_PATH: &str = "{family}/ibd_pairs.tsv";
pub const SEGMENTS_PATH: &str = "{family}/ibd_segments.tsv";
/// The files that make a folder a family's, in the order read.
pub const MEMBER_PATHS: [&str; 2] = ["{family}/members.tsv", "{family}/pedigree.tsv"];

const STEP: &str = "38";
const NAME: &str = "Shared with relatives";
const CAVEAT: &str = "Stretches shared by descent, from the family's joint call: short \
     stretches (a few cM) can be shared by chance with anyone from the same population.";

/// One relative and what the pair shares.
#[derive(Debug, Clone, PartialEq)]
pub struct Pair {
    pub other: String,
    pub family: String,
    pub declared: Option<String>,
    pub relatedness: Option<f64>,
    pub degree: Option<String>,
    pub shared_fraction: Option<f64>,
    pub shared_cm: Option<f64>,
    pub ibd2_cm: Option<f64>,
    pub longest_cm: Option<f64>,
    /// The number of stretches `ibd_pairs.tsv` counts.
    pub n_segments: Option<u64>,
    /// The stretches of `ibd_segments.tsv`, sorted.
    pub segments: Vec<Segment>,
    /// False when the family's `ibd_segments.tsv` is not there.
    pub has_segments: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Segment {
    pub chrom: usize,
    pub s: u64,
    pub e: u64,
    pub cm: f64,
    pub ibd2_cm: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Share {
    pub layer: Layer,
    pub pairs: Vec<Pair>,
}

/// The family folders under `root` that list `run`: (name, folder), by name.
/// The members file og-pedigree reads (the first of [`MEMBER_PATHS`] there)
/// must stay inside its folder, links followed, or the family is not read.
pub fn families_of(root: &Path, run: &str) -> Vec<(String, PathBuf)> {
    og_live::family::family_dirs(root)
        .into_iter()
        .filter(|(_, d)| {
            let members = MEMBER_PATHS
                .iter()
                .map(|p| d.join(p.trim_start_matches("{family}/")))
                .find(|p| p.is_file());
            members.is_some_and(|p| og_live::family::inside(&p, d))
                && og_live::family::members_of(d).is_ok_and(|people| people.contains_key(run))
        })
        .collect()
}

/// `file` of a family folder `dir`, when it is a file that stays inside the
/// folder, links followed.
fn own_file(dir: &Path, file: &str) -> Option<PathBuf> {
    let p = dir.join(file);
    (p.is_file() && og_live::family::inside(&p, dir)).then_some(p)
}

/// The files the layer depends on, present or not (for the stamp): the root
/// itself, so a new family folder changes it, and each family's tables.
pub fn inputs(root: &Path, run: &str) -> Vec<PathBuf> {
    let mut v = vec![root.to_path_buf()];
    for (_, d) in families_of(root, run) {
        for p in MEMBER_PATHS.iter().chain([&PAIRS_PATH, &SEGMENTS_PATH]) {
            v.push(d.join(p.trim_start_matches("{family}/")));
        }
    }
    v
}

/// A tab-separated table with a header: its column names and rows.
fn table(path: &Path, name: &str) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{name}: {e}"))?;
    let mut lines = text
        .lines()
        .map(|l| l.trim_end_matches('\r'))
        .filter(|l| !l.is_empty());
    let head: Vec<String> = lines
        .next()
        .ok_or_else(|| format!("{name}: no header"))?
        .trim_start_matches('#')
        .split('\t')
        .map(str::to_owned)
        .collect();
    let rows = lines
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect();
    Ok((head, rows))
}

fn column(head: &[String], name: &str, file: &str) -> Result<usize, String> {
    head.iter()
        .position(|h| h == name)
        .ok_or_else(|| format!("{file}: no column {name}"))
}

fn opt_text(v: Option<&String>) -> Option<String> {
    v.map(|x| x.trim())
        .filter(|x| !x.is_empty() && *x != ".")
        .map(str::to_owned)
}

fn opt_num(v: Option<&String>) -> Option<f64> {
    opt_text(v).and_then(|x| {
        pycompat::num::parse_float(&x)
            .ok()
            .filter(|f| f.is_finite())
    })
}

/// The pairs of one family with `run` in them.
fn family_pairs(run: &str, family: &str, dir: &Path) -> Result<Option<Vec<Pair>>, String> {
    let Some(pairs_file) = own_file(dir, "ibd_pairs.tsv") else {
        return Ok(None);
    };
    let pname = format!("{family}/ibd_pairs.tsv");
    let (head, rows) = table(&pairs_file, &pname)?;
    let (a, b) = (
        column(&head, "sample_a", &pname)?,
        column(&head, "sample_b", &pname)?,
    );
    let at = |r: &Vec<String>, k: &str| {
        head.iter()
            .position(|h| h == k)
            .and_then(|i| r.get(i))
            .cloned()
    };
    let mut out = Vec::new();
    for r in &rows {
        let (x, y) = (r.get(a).map(String::as_str), r.get(b).map(String::as_str));
        let other = match (x, y) {
            (Some(x), Some(y)) if x == run && y != run => y,
            (Some(x), Some(y)) if y == run && x != run => x,
            _ => continue,
        };
        out.push(Pair {
            other: other.to_owned(),
            family: family.to_owned(),
            declared: opt_text(at(r, "declared").as_ref()),
            relatedness: opt_num(at(r, "relatedness").as_ref()),
            degree: opt_text(at(r, "degree").as_ref()),
            shared_fraction: opt_num(at(r, "shared_fraction").as_ref()),
            shared_cm: opt_num(at(r, "shared_cm").as_ref()),
            ibd2_cm: opt_num(at(r, "ibd2_cm").as_ref()),
            longest_cm: opt_num(at(r, "longest_cm").as_ref()),
            n_segments: opt_text(at(r, "segments").as_ref()).and_then(|x| x.parse().ok()),
            segments: Vec::new(),
            has_segments: false,
        });
    }
    let Some(seg_file) = own_file(dir, "ibd_segments.tsv") else {
        return Ok(Some(out));
    };
    let sname = format!("{family}/ibd_segments.tsv");
    let (head, rows) = table(&seg_file, &sname)?;
    let col = |k: &str| column(&head, k, &sname);
    let (ca, cb, cc, cs, ce, cm, c2) = (
        col("sample_a")?,
        col("sample_b")?,
        col("chrom")?,
        col("start")?,
        col("end")?,
        col("cm")?,
        col("ibd2_cm")?,
    );
    for p in &mut out {
        p.has_segments = true;
    }
    for (i, r) in rows.iter().enumerate() {
        let at = |why: String| format!("{sname}:{}: {why}", i + 2);
        let cell = |k: usize| r.get(k).map(String::as_str).unwrap_or("");
        let (x, y) = (cell(ca), cell(cb));
        let Some(p) = out
            .iter_mut()
            .find(|p| (x == run && y == p.other) || (y == run && x == p.other))
        else {
            continue;
        };
        let int = |k: usize, what: &str| {
            cell(k)
                .parse::<u64>()
                .map_err(|_| at(format!("{what} is not a whole number: {:?}", cell(k))))
        };
        let float = |k: usize, what: &str| {
            pycompat::num::parse_float(cell(k))
                .ok()
                .filter(|f| f.is_finite())
                .ok_or_else(|| at(format!("{what} is not a number: {:?}", cell(k))))
        };
        let (start, end) = (int(cs, "start")?, int(ce, "end")?);
        if start == 0 || end < start {
            return Err(at(format!("{start}-{end} is not a 1-based span")));
        }
        let Some(chrom) = chrom_index(cell(cc)) else {
            continue;
        };
        p.segments.push(Segment {
            chrom,
            s: start - 1,
            e: end,
            cm: float(cm, "cm")?,
            ibd2_cm: float(c2, "ibd2_cm")?,
        });
    }
    for p in &mut out {
        p.segments
            .sort_by(|a, b| (a.chrom, a.s, a.e).cmp(&(b.chrom, b.s, b.e)));
    }
    Ok(Some(out))
}

/// Per chromosome with a stretch: (chrom, bases, cM, IBD2 cM).
pub fn per_chrom(segments: &[Segment]) -> Vec<(usize, u64, f64, f64)> {
    let mut out: Vec<(usize, u64, f64, f64)> = Vec::new();
    for s in segments {
        if out.last().is_none_or(|x| x.0 != s.chrom) {
            out.push((s.chrom, 0, 0.0, 0.0));
        }
        let x = out.last_mut().expect("pushed above");
        x.1 += s.e - s.s;
        x.2 += s.cm;
        x.3 += s.ibd2_cm;
    }
    out
}

/// Reads the layer.
pub fn read(ctx: &Ctx<'_>) -> Share {
    let fams = families_of(ctx.root, ctx.run);
    if fams.is_empty() {
        let mut l = crate::missing(
            STEP,
            NAME,
            String::new(),
            format!("{} is in no family folder under the root", ctx.run),
        );
        l.caveat = CAVEAT.to_owned();
        return Share {
            layer: l,
            pairs: Vec::new(),
        };
    }
    let mut pairs: Vec<Pair> = Vec::new();
    let mut read_from: Vec<String> = Vec::new();
    let mut no_segments: BTreeSet<String> = BTreeSet::new();
    for (name, dir) in &fams {
        match family_pairs(ctx.run, name, dir) {
            Ok(None) => {}
            Ok(Some(found)) => {
                read_from.push(format!("{name}/ibd_pairs.tsv"));
                for p in found {
                    if !p.has_segments {
                        no_segments.insert(p.family.clone());
                    }
                    if !pairs.iter().any(|q| q.other == p.other) {
                        pairs.push(p);
                    }
                }
            }
            Err(note) => {
                let mut l = crate::unreadable(STEP, NAME, format!("{name}/ibd_pairs.tsv"), note);
                l.caveat = CAVEAT.to_owned();
                return Share {
                    layer: l,
                    pairs: Vec::new(),
                };
            }
        }
    }
    if read_from.is_empty() {
        let first = &fams[0].0;
        let mut l = crate::missing(
            STEP,
            NAME,
            format!("{first}/ibd_pairs.tsv"),
            format!("step 38 has not measured the shared DNA in {first} yet (no ibd_pairs.tsv)"),
        );
        l.caveat = CAVEAT.to_owned();
        return Share {
            layer: l,
            pairs: Vec::new(),
        };
    }
    let mut layer = Layer::new(STEP, NAME);
    layer.state = State::Ok;
    layer.source = read_from.join(", ");
    layer.caveat = CAVEAT.to_owned();
    layer.count = pairs.len();
    layer.totals = Some((pairs.len(), pairs.len()));
    layer.empty = Some("Step 38 measured no pair with this person.".to_owned());
    if !no_segments.is_empty() {
        layer.note = Some(format!(
            "no ibd_segments.tsv in {}: the pairs are drawn without their stretches",
            no_segments.into_iter().collect::<Vec<_>>().join(", ")
        ));
    }
    Share { layer, pairs }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chromosome_totals() {
        let seg = |chrom, s, e, cm| Segment {
            chrom,
            s,
            e,
            cm,
            ibd2_cm: 0.5,
        };
        let t = per_chrom(&[seg(0, 0, 10, 1.0), seg(0, 20, 30, 2.0), seg(3, 5, 6, 0.25)]);
        assert_eq!(t, [(0, 20, 3.0, 1.0), (3, 1, 0.25, 0.5)]);
    }
}
