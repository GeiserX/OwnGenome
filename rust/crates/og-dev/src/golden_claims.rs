//! `og dev golden-claims`: is every change a landing train makes to the
//! parity goldens one that a car of the train made on purpose?
//!
//! A train replays several pull requests (its cars) on main, and
//! `scripts/ci/regen-goldens.sh` regenerates the parity goldens at the
//! train's tip. This verb checks the regenerated goldens `R` against the
//! goldens the cars claim, `E`:
//!
//! - `E` starts as main's goldens. Each car's own golden diff, from its merge
//!   base with main to its head, is replayed on `E` in train order.
//! - The check passes only when `R` equals `E` byte for byte, file by file.
//!   A part of `R` that differs from `E` where `E` still holds main's text is
//!   **unclaimed**: the train changes an output no car changed. A part where
//!   `E` holds a car's text is **lost**: that car's change did not survive.
//!
//! Replaying a car composes its changes with what `E` already holds (main's
//! newer goldens and the cars before it) only when the result is forced:
//!
//! 1. Changes to different lines compose. Lines are different when no line
//!    is changed by both, and no insertion falls between two lines the other
//!    changed. An insertion at the edge of a changed range keeps its side:
//!    after the range when the car inserted after it, before when before.
//! 2. Changes to the same lines compose when both keep the line count of the
//!    lines they change, and in each line their character edits are disjoint
//!    or identical. A combined line therefore holds both edits.
//! 3. Insertions at the same point compose in either order; `R` picks it.
//! 4. Anything else is **contested** and fails: the check cannot tell which
//!    combination the cars meant, so the train must be split.
//!
//! A checksum golden (`*.sha256`) and a binary file are opaque: two cars
//! that change one differently are contested, since a combined checksum is
//! never the characters of both.
//!
//! Two cars that make the identical edit claim it once. The check is textual:
//! a combined output that differs from what both cars wrote, such as a count
//! both cars raised by one that the train raises by two, is reported, never
//! accepted.

use serde_json::{Value, json};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

/// The most edits one diff follows before it treats the rest as one change.
const MAX_D: usize = 2000;
/// The most ways one combined line or region may be ordered.
const MAX_ALTS: usize = 24;
/// The most choices the check orders against `R` in one file.
const MAX_CHOICES: usize = 200;
/// The most orderings of `E` one file keeps open across cars.
const MAX_OPEN: usize = 64;
/// The single line that stands for a file that does not exist.
const ABSENT: &[u8] = b"\0og golden-claims: no such file\0";
/// The most lines and bytes per line one report quotes.
const QUOTE_LINES: usize = 12;
const QUOTE_BYTES: usize = 240;

type Line = Vec<u8>;

/// `a[s..e]` becomes `b[bs..be]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Edit {
    s: usize,
    e: usize,
    bs: usize,
    be: usize,
}

impl Edit {
    fn keeps_length(&self) -> bool {
        self.e - self.s == self.be - self.bs
    }
}

/// The edits that turn `a` into `b`: a Myers diff after the common prefix
/// and suffix. When the middle needs more than `MAX_D` edits, it is one edit.
/// The claim never depends on the diff being minimal: `E` is built only from
/// each car's own text, and `R` must equal it.
fn diff<T: PartialEq>(a: &[T], b: &[T]) -> Vec<Edit> {
    let mut pre = 0;
    while pre < a.len() && pre < b.len() && a[pre] == b[pre] {
        pre += 1;
    }
    let mut suf = 0;
    while suf < a.len() - pre && suf < b.len() - pre && a[a.len() - 1 - suf] == b[b.len() - 1 - suf]
    {
        suf += 1;
    }
    let (ma, mb) = (&a[pre..a.len() - suf], &b[pre..b.len() - suf]);
    if ma.is_empty() && mb.is_empty() {
        return Vec::new();
    }
    let Some(matches) = myers(ma, mb) else {
        return vec![Edit {
            s: pre,
            e: pre + ma.len(),
            bs: pre,
            be: pre + mb.len(),
        }];
    };
    let mut edits = Vec::new();
    let (mut i, mut j) = (0, 0);
    for (mi, mj) in matches
        .into_iter()
        .chain(std::iter::once((ma.len(), mb.len())))
    {
        if mi > i || mj > j {
            edits.push(Edit {
                s: pre + i,
                e: pre + mi,
                bs: pre + j,
                be: pre + mj,
            });
        }
        i = mi + 1;
        j = mj + 1;
    }
    edits
}

/// The matched pairs `(i, j)`, `a[i] == b[j]`, of a shortest edit script, in
/// order; `None` past `MAX_D` edits.
#[allow(clippy::cast_possible_wrap, clippy::cast_sign_loss)]
fn myers<T: PartialEq>(a: &[T], b: &[T]) -> Option<Vec<(usize, usize)>> {
    let (n, m) = (a.len() as isize, b.len() as isize);
    let limit = (n + m).min(MAX_D as isize);
    let off = limit + 1;
    let mut v = vec![0isize; (2 * limit + 3) as usize];
    let mut trace: Vec<Vec<isize>> = Vec::new();
    for d in 0..=limit {
        let mut done = false;
        let mut k = -d;
        while k <= d {
            let at = (k + off) as usize;
            let mut x = if k == -d || (k != d && v[at - 1] < v[at + 1]) {
                v[at + 1]
            } else {
                v[at - 1] + 1
            };
            let mut y = x - k;
            while x < n && y < m && a[x as usize] == b[y as usize] {
                x += 1;
                y += 1;
            }
            v[at] = x;
            if x >= n && y >= m {
                done = true;
                break;
            }
            k += 2;
        }
        trace.push(v[(off - d) as usize..=(off + d) as usize].to_vec());
        if done {
            return Some(backtrack(&trace, n, m));
        }
    }
    None
}

#[allow(clippy::cast_possible_wrap, clippy::cast_sign_loss)]
fn backtrack(trace: &[Vec<isize>], n: isize, m: isize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let (mut x, mut y) = (n, m);
    for d in (1..trace.len() as isize).rev() {
        let prev = &trace[(d - 1) as usize];
        let at = |k: isize| prev[(k + d - 1) as usize];
        let k = x - y;
        let down = k == -d || (k != d && at(k - 1) < at(k + 1));
        let pk = if down { k + 1 } else { k - 1 };
        let px = at(pk);
        let mx = if down { px } else { px + 1 };
        while x > mx {
            x -= 1;
            y -= 1;
            out.push((x as usize, y as usize));
        }
        x = px;
        y = px - pk;
    }
    while x > 0 && y > 0 {
        x -= 1;
        y -= 1;
        out.push((x as usize, y as usize));
    }
    out.reverse();
    out
}

/// Do two changes, `a[s..e]` and `b[s..e]` of the same text, touch? Ranges
/// that overlap touch, and so do two insertions at one point, whose order is
/// not forced. An insertion touches a range only strictly inside it: at the
/// range's edge its place, before or after the range's new text, is forced.
fn touch(a: (usize, usize), b: (usize, usize)) -> bool {
    match (a.0 == a.1, b.0 == b.1) {
        (true, true) => a.0 == b.0,
        (true, false) => b.0 < a.0 && a.0 < b.1,
        (false, true) => a.0 < b.0 && b.0 < a.1,
        (false, false) => a.0 < b.1 && b.0 < a.1,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    A,
    B,
    Both,
}

/// One region of the common base `o` that side `a`, side `b` or both changed,
/// with the matching ranges of `a` and `b`.
#[derive(Clone, Copy, Debug)]
struct Group {
    o: (usize, usize),
    a: (usize, usize),
    b: (usize, usize),
    side: Side,
    /// Every edit in the region keeps its line count.
    in_place: bool,
}

/// The regions where `a` and `b` changed `o`, edits that touch merged into
/// one region.
#[allow(clippy::cast_possible_wrap, clippy::cast_sign_loss)]
fn groups<T: PartialEq>(o: &[T], a: &[T], b: &[T]) -> Vec<Group> {
    let mut all: Vec<(Edit, bool)> = diff(o, a)
        .into_iter()
        .map(|e| (e, false))
        .chain(diff(o, b).into_iter().map(|e| (e, true)))
        .collect();
    all.sort_by_key(|(e, side_b)| (e.s, e.e, *side_b));
    let mut out = Vec::new();
    let (mut da, mut db) = (0isize, 0isize);
    let mut i = 0;
    while i < all.len() {
        let mut span = (all[i].0.s, all[i].0.e);
        let (mut ga, mut gb) = (0isize, 0isize);
        let (mut has_a, mut has_b, mut in_place) = (false, false, true);
        let mut j = i;
        while j < all.len() && (j == i || touch(span, (all[j].0.s, all[j].0.e))) {
            let (e, side_b) = all[j];
            span = (span.0.min(e.s), span.1.max(e.e));
            let grow = (e.be - e.bs) as isize - (e.e - e.s) as isize;
            in_place &= e.keeps_length();
            if side_b {
                gb += grow;
                has_b = true;
            } else {
                ga += grow;
                has_a = true;
            }
            j += 1;
        }
        let at = |p: usize, d: isize| (p as isize + d) as usize;
        out.push(Group {
            o: span,
            a: (at(span.0, da), at(span.1, da + ga)),
            b: (at(span.0, db), at(span.1, db + gb)),
            side: match (has_a, has_b) {
                (true, true) => Side::Both,
                (true, false) => Side::A,
                _ => Side::B,
            },
            in_place,
        });
        da += ga;
        db += gb;
        i = j;
    }
    out
}

/// Every way to combine the character edits `a` and `b` made to the line
/// `o`, or `None` when they are contested.
fn merge_chars(o: &[u8], a: &[u8], b: &[u8]) -> Option<Vec<Line>> {
    let mut alts: Vec<Line> = vec![Vec::new()];
    let mut pos_a = 0;
    let extend = |alts: &mut Vec<Line>, parts: &[&[u8]]| -> Option<()> {
        let mut next = Vec::new();
        for alt in alts.iter() {
            for part in parts {
                let mut x = alt.clone();
                x.extend_from_slice(part);
                if !next.contains(&x) {
                    next.push(x);
                }
            }
        }
        if next.len() > MAX_ALTS {
            return None;
        }
        *alts = next;
        Some(())
    };
    for g in groups(o, a, b) {
        extend(&mut alts, &[&a[pos_a..g.a.0]])?;
        let (ga, gb) = (&a[g.a.0..g.a.1], &b[g.b.0..g.b.1]);
        match g.side {
            Side::A => extend(&mut alts, &[ga])?,
            Side::B => extend(&mut alts, &[gb])?,
            Side::Both if ga == gb => extend(&mut alts, &[ga])?,
            Side::Both if g.o.0 == g.o.1 => {
                let (ab, ba) = ([ga, gb].concat(), [gb, ga].concat());
                extend(&mut alts, &[&ab, &ba])?;
            }
            Side::Both => return None,
        }
        pos_a = g.a.1;
    }
    extend(&mut alts, &[&a[pos_a..]])?;
    Some(alts)
}

/// The goldens the cars claim, line by line: who changed each line, and
/// whether it sits in a contested region.
#[derive(Clone, Debug, Default)]
struct Doc {
    lines: Vec<Line>,
    /// Bit `i` set: car `i` wrote this line, or part of it.
    by: Vec<u64>,
    contested: Vec<bool>,
}

impl Doc {
    fn push(&mut self, line: &[u8], by: u64, contested: bool) {
        self.lines.push(line.to_vec());
        self.by.push(by);
        self.contested.push(contested);
    }
}

/// A part of the next `E`: fixed lines, or the ways a region may be ordered.
enum Piece {
    Fixed(Doc),
    Choice(Vec<Doc>),
}

/// A region where a car's change could not be combined with `E`.
#[derive(Debug, Clone)]
struct Contest {
    /// The cars whose lines in `E` the change met; `main` when main's newer
    /// goldens changed those lines after the car's merge base.
    met: u64,
    met_main: bool,
    /// 1-based lines of `E` the region covers (before the car).
    at: (usize, usize),
    theirs: Vec<Line>,
    car_text: Vec<Line>,
}

/// Replays car `car`'s change, `o` to `b`, on `e`; leaves each free order
/// open as a choice.
fn apply_car(
    e: &Doc,
    o: &[Line],
    b: &[Line],
    car: usize,
    opaque: bool,
) -> (Vec<Piece>, Vec<Contest>) {
    let bit = 1u64 << car;
    let mut pieces: Vec<Piece> = Vec::new();
    let mut contests = Vec::new();
    let (mut pos_a, mut fixed) = (0, Doc::default());
    let copy = |doc: &mut Doc, from: (usize, usize)| {
        for i in from.0..from.1 {
            doc.push(&e.lines[i], e.by[i], e.contested[i]);
        }
    };
    for g in groups(o, &e.lines, b) {
        copy(&mut fixed, (pos_a, g.a.0));
        pos_a = g.a.1;
        let (ga, gb, go) = (&e.lines[g.a.0..g.a.1], &b[g.b.0..g.b.1], &o[g.o.0..g.o.1]);
        match g.side {
            Side::A => copy(&mut fixed, g.a),
            // A contested region stays contested when a later car rewrites it.
            Side::B => {
                let cont = e.contested[g.a.0..g.a.1].iter().any(|&c| c);
                gb.iter().for_each(|l| fixed.push(l, bit, cont));
            }
            Side::Both if ga == gb => {
                for i in g.a.0..g.a.1 {
                    fixed.push(&e.lines[i], e.by[i] | bit, e.contested[i]);
                }
            }
            Side::Both if g.in_place && ga.len() == go.len() && gb.len() == go.len() => {
                let mut ok = true;
                let mut lines: Vec<(Vec<Line>, u64, bool)> = Vec::new();
                for (k, ((lo, la), lb)) in go.iter().zip(ga).zip(gb).enumerate() {
                    let (by, cont) = (e.by[g.a.0 + k], e.contested[g.a.0 + k]);
                    if la == lb || lb == lo {
                        lines.push((
                            vec![la.clone()],
                            by | if la == lb && lb != lo { bit } else { 0 },
                            cont,
                        ));
                    } else if la == lo {
                        lines.push((vec![lb.clone()], by | bit, cont));
                    } else if let Some(alts) = (!opaque
                        && ![lo, la, lb].iter().any(|l| l.contains(&0)))
                    .then(|| merge_chars(lo, la, lb))
                    .flatten()
                    {
                        lines.push((alts, by | bit, cont));
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    for (alts, by, cont) in lines {
                        if alts.len() == 1 {
                            fixed.push(&alts[0], by, cont);
                        } else {
                            pieces.push(Piece::Fixed(std::mem::take(&mut fixed)));
                            let docs = alts
                                .iter()
                                .map(|l| {
                                    let mut d = Doc::default();
                                    d.push(l, by, cont);
                                    d
                                })
                                .collect();
                            pieces.push(Piece::Choice(docs));
                        }
                    }
                } else {
                    contests.push(contest(e, g, go, gb));
                    copy(&mut fixed, g.a);
                    mark_contested(&mut fixed, g.a.1 - g.a.0);
                }
            }
            // Two insertions at one point: either order, but never for a
            // checksum or a binary file, whose text cannot be spliced.
            Side::Both
                if g.o.0 == g.o.1 && !opaque && !ga.iter().chain(gb).any(|l| l.contains(&0)) =>
            {
                pieces.push(Piece::Fixed(std::mem::take(&mut fixed)));
                let (mut ab, mut ba) = (Doc::default(), Doc::default());
                copy(&mut ab, g.a);
                gb.iter().for_each(|l| ab.push(l, bit, false));
                gb.iter().for_each(|l| ba.push(l, bit, false));
                copy(&mut ba, g.a);
                pieces.push(Piece::Choice(vec![ab, ba]));
            }
            Side::Both => {
                contests.push(contest(e, g, go, gb));
                copy(&mut fixed, g.a);
                mark_contested(&mut fixed, g.a.1 - g.a.0);
            }
        }
    }
    copy(&mut fixed, (pos_a, e.lines.len()));
    pieces.push(Piece::Fixed(fixed));
    (pieces, contests)
}

/// Every ordering the pieces allow, or `None` when there are more than
/// `MAX_OPEN`.
fn expand(pieces: &[Piece]) -> Option<Vec<Doc>> {
    let mut docs = vec![Doc::default()];
    for p in pieces {
        let alts = match p {
            Piece::Fixed(f) => std::slice::from_ref(f),
            Piece::Choice(alts) => alts.as_slice(),
        };
        if docs.len() * alts.len() > MAX_OPEN {
            return None;
        }
        let mut next = Vec::new();
        for d in &docs {
            for part in alts {
                let mut x = d.clone();
                x.lines.extend(part.lines.iter().cloned());
                x.by.extend(&part.by);
                x.contested.extend(&part.contested);
                next.push(x);
            }
        }
        docs = next;
    }
    Some(docs)
}

/// How far `d` is from `r`: the lines a diff deletes and inserts.
fn cost(d: &Doc, r: &[Line]) -> usize {
    diff(&d.lines, r)
        .iter()
        .map(|e| (e.e - e.s) + (e.be - e.bs))
        .sum()
}

fn mark_contested(doc: &mut Doc, n: usize) {
    let len = doc.contested.len();
    doc.contested[len - n..].iter_mut().for_each(|c| *c = true);
    if n == 0 {
        // An insertion point: mark the lines on either side so the final
        // comparison folds any difference there into this contest.
        if let Some(c) = doc.contested.last_mut() {
            *c = true;
        }
    }
}

fn contest(e: &Doc, g: Group, go: &[Line], gb: &[Line]) -> Contest {
    let ga = &e.lines[g.a.0..g.a.1];
    let met = e.by[g.a.0..g.a.1].iter().fold(0, |m, b| m | b);
    // Main changed the region since the car branched when `E` differs from
    // the car's base there on a line no car wrote.
    let met_main = ga != go && (ga.is_empty() || e.by[g.a.0..g.a.1].contains(&0));
    Contest {
        met,
        met_main,
        at: (g.a.0 + 1, g.a.1),
        theirs: ga.to_vec(),
        car_text: gb.to_vec(),
    }
}

/// Joins the pieces, ordering each choice the way that fits `r` best.
fn choose(pieces: Vec<Piece>, r: &[Line]) -> Doc {
    let n_choices = pieces
        .iter()
        .filter(|p| matches!(p, Piece::Choice(_)))
        .count();
    let mut pick = vec![0usize; pieces.len()];
    let join = |pick: &[usize]| {
        let mut d = Doc::default();
        for (p, &k) in pieces.iter().zip(pick) {
            let part = match p {
                Piece::Fixed(f) => f,
                Piece::Choice(alts) => &alts[k],
            };
            d.lines.extend(part.lines.iter().cloned());
            d.by.extend(&part.by);
            d.contested.extend(&part.contested);
        }
        d
    };
    if n_choices > 0 && n_choices <= MAX_CHOICES {
        for (i, piece) in pieces.iter().enumerate() {
            let Piece::Choice(alts) = piece else { continue };
            let mut best = (usize::MAX, 0);
            for k in 0..alts.len() {
                pick[i] = k;
                let c = cost(&join(&pick), r);
                if c < best.0 {
                    best = (c, k);
                }
            }
            pick[i] = best.1;
        }
    }
    join(&pick)
}

/// A file's text as lines, each with its newline. A file holding a NUL byte
/// is one line; a missing file is the one line `ABSENT`.
fn lines(content: Option<&[u8]>) -> Vec<Line> {
    match content {
        None => vec![ABSENT.to_vec()],
        Some(b) if b.contains(&0) => vec![b.to_vec()],
        Some(b) => b
            .split_inclusive(|&c| c == b'\n')
            .map(<[u8]>::to_vec)
            .collect(),
    }
}

/// One car: its name, and the goldens at its merge base with main and at
/// its head.
pub struct Car {
    pub name: String,
    pub base: PathBuf,
    pub head: PathBuf,
}

/// What the check found in one golden file.
#[derive(Debug, Default)]
struct FileResult {
    problems: Vec<Value>,
    cars: u64,
    /// The claimed text `E`, when no region of it is contested and the file
    /// exists in it.
    expected: Option<Vec<u8>>,
}

fn read(dir: &Path, rel: &str) -> Result<Option<Vec<u8>>, String> {
    let p = dir.join(rel);
    match fs::read(&p) {
        Ok(b) => Ok(Some(b)),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(format!("{}: {e}", p.display())),
    }
}

fn quote(ls: &[Line]) -> Value {
    let mut out: Vec<Value> = ls
        .iter()
        .take(QUOTE_LINES)
        .map(|l| {
            if l.as_slice() == ABSENT {
                return Value::from("<no such file>");
            }
            let s = String::from_utf8_lossy(l);
            let s = s.strip_suffix('\n').unwrap_or(&s);
            if s.len() > QUOTE_BYTES {
                let mut cut = QUOTE_BYTES;
                while !s.is_char_boundary(cut) {
                    cut -= 1;
                }
                Value::from(format!("{}… ({} bytes)", &s[..cut], s.len()))
            } else {
                Value::from(s)
            }
        })
        .collect();
    if ls.len() > QUOTE_LINES {
        out.push(Value::from(format!(
            "… {} more lines",
            ls.len() - QUOTE_LINES
        )));
    }
    Value::Array(out)
}

fn names(mask: u64, cars: &[Car]) -> Vec<String> {
    cars.iter()
        .enumerate()
        .filter(|(i, _)| (mask >> i) & 1 == 1)
        .map(|(_, c)| c.name.clone())
        .collect()
}

/// The claim check of one golden file, `rel` under each tree.
fn check_file(main: &Path, regen: &Path, cars: &[Car], rel: &str) -> Result<FileResult, String> {
    let mut e = Doc::default();
    for l in lines(read(main, rel)?.as_deref()) {
        e.push(&l, 0, false);
    }
    let r = lines(read(regen, rel)?.as_deref());
    let mut res = FileResult::default();
    // Each ordering of `E` still open, with the contests met on the way to
    // it. A free order is fixed only after every car has replayed, so a
    // later car's edit cannot make an early pick wrong.
    let mut open: Vec<(Doc, Vec<(usize, Contest)>)> = vec![(e, Vec::new())];
    for (i, car) in cars.iter().enumerate() {
        let o = lines(read(&car.base, rel)?.as_deref());
        let b = lines(read(&car.head, rel)?.as_deref());
        if o == b {
            continue;
        }
        res.cars |= 1 << i;
        let mut next = Vec::new();
        for (e, met) in &open {
            let (pieces, contests) = apply_car(e, &o, &b, i, rel.ends_with(".sha256"));
            let mut met = met.clone();
            met.extend(contests.into_iter().map(|c| (i, c)));
            match expand(&pieces) {
                Some(docs) => docs.into_iter().for_each(|d| next.push((d, met.clone()))),
                None => next.push((choose(pieces, &r), met)),
            }
        }
        if next.len() > MAX_OPEN {
            next.sort_by_key(|(d, met)| (!met.is_empty(), cost(d, &r)));
            next.truncate(MAX_OPEN);
        }
        open = next;
    }
    let (e, met) = open
        .into_iter()
        .min_by_key(|(d, met)| (!met.is_empty(), cost(d, &r)))
        .unwrap_or_default();
    let had_contest = !met.is_empty();
    for (i, c) in met {
        let car = &cars[i];
        let mut met = names(c.met, cars);
        if c.met_main {
            met.push("main".into());
        }
        res.problems.push(json!({
                "kind": "contested",
                "why": "the car changes lines that main or an earlier car also changed, and the two changes cannot be combined line by line",
                "car": car.name,
                "met": met,
                "expected_lines": [c.at.0, c.at.1],
                "theirs": quote(&c.theirs),
                "car_text": quote(&c.car_text),
            }));
    }
    if !had_contest && !e.contested.contains(&true) && e.lines != [ABSENT.to_vec()] {
        res.expected = Some(e.lines.concat());
    }
    for d in diff(&e.lines, &r) {
        if e.contested[d.s..d.e].iter().any(|&c| c)
            || (d.s == d.e
                && (d.s > 0 && e.contested[d.s - 1] || d.s < e.lines.len() && e.contested[d.s]))
        {
            continue;
        }
        let lo = d.s.saturating_sub(3);
        let hi = (d.e + 3).min(e.lines.len());
        let around = e.by[lo..hi].iter().fold(0, |m, b| m | b);
        let written = e.by[d.s..d.e].iter().fold(0, |m, b| m | b);
        let kind = if written == 0 { "unclaimed" } else { "lost" };
        let why = if written == 0 {
            "the regenerated golden changes main's text here, and no car's golden diff makes this change"
        } else {
            "a car's golden diff changes these lines, and the regenerated golden does not hold that change"
        };
        res.problems.push(json!({
            "kind": kind,
            "why": why,
            "cars": names(if written == 0 { around } else { written }, cars),
            "regen_lines": [d.bs + 1, d.be],
            "expected": quote(&e.lines[d.s..d.e]),
            "regen": quote(&r[d.bs..d.be]),
        }));
    }
    Ok(res)
}

/// The case a golden path belongs to: `TOOL/CASE`, or `fixtures/NAME`.
fn case_of(rel: &str) -> String {
    rel.split('/').take(2).collect::<Vec<_>>().join("/")
}

/// Runs the check on every path; returns the JSON result and whether it
/// passed. With `write_expected`, also writes each path's claimed text `E`
/// under that directory, where no region of it is contested.
pub fn check(
    main: &Path,
    regen: &Path,
    cars: &[Car],
    paths: &[String],
    write_expected: Option<&Path>,
) -> Result<(Value, bool), String> {
    if cars.len() > 63 {
        return Err("at most 63 cars".into());
    }
    let mut by_case: Vec<(String, Vec<Value>, bool)> = Vec::new();
    let mut pass = true;
    let mut paths: Vec<&String> = paths.iter().filter(|p| !p.is_empty()).collect();
    paths.sort();
    paths.dedup();
    for rel in paths {
        if rel.starts_with('/') || rel.split('/').any(|c| c == ".." || c.is_empty()) {
            return Err(format!("not a relative golden path: {rel}"));
        }
        let f = check_file(main, regen, cars, rel)?;
        if let (Some(dir), Some(text)) = (write_expected, &f.expected) {
            let p = dir.join(rel);
            if let Some(parent) = p.parent() {
                fs::create_dir_all(parent).map_err(|e| format!("{}: {e}", parent.display()))?;
            }
            fs::write(&p, text).map_err(|e| format!("{}: {e}", p.display()))?;
        }
        let ok = f.problems.is_empty();
        pass &= ok;
        let case = case_of(rel);
        let entry = json!({
            "path": rel,
            "result": if ok { "pass" } else { "fail" },
            "cars": names(f.cars, cars),
            "problems": f.problems,
        });
        match by_case.last_mut() {
            Some((c, files, case_ok)) if *c == case => {
                files.push(entry);
                *case_ok &= ok;
            }
            _ => by_case.push((case, vec![entry], ok)),
        }
    }
    let cases: Vec<Value> = by_case
        .into_iter()
        .map(|(case, files, ok)| json!({"case": case, "result": if ok { "pass" } else { "fail" }, "files": files}))
        .collect();
    let out = json!({
        "result": if pass { "pass" } else { "fail" },
        "cars": cars.iter().map(|c| c.name.clone()).collect::<Vec<_>>(),
        "cases": cases,
    });
    Ok((out, pass))
}

/// A line per failing file for people; the JSON on stdout is for tools.
fn summary(out: &Value) -> String {
    let mut s = String::new();
    for case in out["cases"].as_array().into_iter().flatten() {
        for file in case["files"].as_array().into_iter().flatten() {
            for p in file["problems"].as_array().into_iter().flatten() {
                let who = p
                    .get("cars")
                    .or_else(|| p.get("met"))
                    .cloned()
                    .unwrap_or(Value::Null);
                let _ = writeln!(
                    s,
                    "{} {} {}{}: {}",
                    p["kind"].as_str().unwrap_or("?"),
                    file["path"].as_str().unwrap_or("?"),
                    p.get("car")
                        .map(|c| format!("car {} ", c.as_str().unwrap_or("?")))
                        .unwrap_or_default(),
                    who,
                    p["why"].as_str().unwrap_or(""),
                );
            }
        }
    }
    let _ = writeln!(
        s,
        "golden-claims: {} ({} cases)",
        out["result"].as_str().unwrap_or("?"),
        out["cases"].as_array().map_or(0, Vec::len)
    );
    s
}

const USAGE: &str = "usage: og dev golden-claims --main DIR --regen DIR --paths FILE [--car NAME BASE_DIR HEAD_DIR]... [--note KEY=VALUE]... [--write-expected DIR]\n       og dev golden-claims --self-test";

/// `og dev golden-claims`: 0 when every change is claimed, 1 when not, 2 on
/// a usage or read error.
pub fn cli(args: &[String]) -> u8 {
    if args.len() == 1 && args[0] == "--self-test" {
        return self_test::run();
    }
    let (mut main, mut regen, mut paths, mut cars) = (None, None, None, Vec::new());
    let mut notes = serde_json::Map::new();
    let mut write_expected = None;
    let mut i = 0;
    while i < args.len() {
        match (args[i].as_str(), args.get(i + 1)) {
            ("--main", Some(v)) => main = Some(PathBuf::from(v)),
            ("--regen", Some(v)) => regen = Some(PathBuf::from(v)),
            ("--paths", Some(v)) => paths = Some(PathBuf::from(v)),
            ("--write-expected", Some(v)) => write_expected = Some(PathBuf::from(v)),
            ("--note", Some(v)) if v.contains('=') => {
                let (k, val) = v.split_once('=').unwrap_or_default();
                notes.insert(k.to_owned(), Value::from(val));
            }
            ("--car", Some(name)) if i + 3 < args.len() => {
                cars.push(Car {
                    name: name.clone(),
                    base: PathBuf::from(&args[i + 2]),
                    head: PathBuf::from(&args[i + 3]),
                });
                i += 2;
            }
            _ => {
                eprintln!("{USAGE}");
                return 2;
            }
        }
        i += 2;
    }
    let (Some(main), Some(regen), Some(paths)) = (main, regen, paths) else {
        eprintln!("{USAGE}");
        return 2;
    };
    let list = match fs::read_to_string(&paths) {
        Ok(s) => s.lines().map(str::to_owned).collect::<Vec<_>>(),
        Err(e) => {
            eprintln!("og dev golden-claims: {}: {e}", paths.display());
            return 2;
        }
    };
    match check(&main, &regen, &cars, &list, write_expected.as_deref()) {
        Ok((mut out, pass)) => {
            out["notes"] = Value::Object(notes);
            println!("{}", serde_json::to_string_pretty(&out).unwrap_or_default());
            eprint!("{}", summary(&out));
            u8::from(!pass)
        }
        Err(e) => {
            eprintln!("og dev golden-claims: {e}");
            2
        }
    }
}

/// Planted trains, each with the verdict the check must reach.
mod self_test {
    use super::{Car, check};
    use std::fs;
    use std::path::Path;

    /// One planted file: main, each car's base and head, the regenerated
    /// text (`None`: no such file), and the kinds of problem it must report.
    pub struct Plant {
        pub label: &'static str,
        pub path: &'static str,
        pub main: Option<&'static str>,
        pub cars: Vec<(Option<&'static str>, Option<&'static str>)>,
        pub regen: Option<&'static str>,
        pub want: &'static [&'static str],
    }

    const M: &str = "head\nalpha one\nbeta two\ngamma three\ndelta four\ntail\n";

    pub fn plants() -> Vec<Plant> {
        let p = |label, main, cars, regen, want| Plant {
            label,
            path: "t/c/f.txt",
            main,
            cars,
            regen,
            want,
        };
        vec![
            p(
                "one car, regenerated as it wrote",
                Some(M),
                vec![(
                    Some(M),
                    Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                )],
                Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                &[],
            ),
            p(
                "two cars on different lines compose",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\ngamma three\ndelta FOUR\ntail\n"),
                    ),
                ],
                Some("head\nalpha ONE\nbeta two\ngamma three\ndelta FOUR\ntail\n"),
                &[],
            ),
            p(
                "two cars edit one line in disjoint places",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nALPHA one\nbeta two\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nALPHA ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                &[],
            ),
            p(
                "two cars insert at one point, either order",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\nX\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\nY\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\nbeta two\nY\nX\ngamma three\ndelta four\ntail\n"),
                &[],
            ),
            p(
                "an insertion right after a line another car rewrote composes",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta TWO\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\nnote\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\nbeta TWO\nnote\ngamma three\ndelta four\ntail\n"),
                &[],
            ),
            p(
                "that insertion moved before the rewritten line is lost",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta TWO\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\nnote\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\nnote\nbeta TWO\ngamma three\ndelta four\ntail\n"),
                &["lost", "unclaimed"],
            ),
            p(
                "an insertion inside lines another car rewrote: contested",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha one\nBETA\nGAMMA\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\nnote\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\nBETA\nnote\nGAMMA\ndelta four\ntail\n"),
                &["contested"],
            ),
            p(
                "a car based on an older main still applies",
                Some(M),
                vec![(
                    Some("head\nalpha 1\nbeta two\ngamma three\ndelta four\ntail\n"),
                    Some("head\nalpha 1\nbeta two\ngamma three\ndelta 4\ntail\n"),
                )],
                Some("head\nalpha one\nbeta two\ngamma three\ndelta 4\ntail\n"),
                &[],
            ),
            p(
                "two cars make the identical edit",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta 2\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta 2\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\nbeta 2\ngamma three\ndelta four\ntail\n"),
                &[],
            ),
            p(
                "a car adds a new file",
                None,
                vec![(None, Some("new\n"))],
                Some("new\n"),
                &[],
            ),
            p(
                "a change no car made is unclaimed",
                Some(M),
                vec![(
                    Some(M),
                    Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                )],
                Some("head\nalpha ONE\nbeta two\ngamma 3\ndelta four\ntail\n"),
                &["unclaimed"],
            ),
            p(
                "a regenerated case no car touched is unclaimed",
                Some(M),
                vec![],
                Some("head\nalpha one\nbeta two\ngamma three\ndelta four\ntail\nextra\n"),
                &["unclaimed"],
            ),
            p(
                "a car's change the train dropped is lost",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta two\ngamma three\ndelta FOUR\ntail\n"),
                    ),
                ],
                Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                &["lost"],
            ),
            p(
                "a combined line both cars must hold, holding one",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nALPHA one\nbeta two\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha ONE\nbeta two\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nALPHA one\nbeta two\ngamma three\ndelta four\ntail\n"),
                &["lost"],
            ),
            p(
                "two cars edit one word differently: contested",
                Some(M),
                vec![
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta 2\ngamma three\ndelta four\ntail\n"),
                    ),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta II\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\nbeta 3\ngamma three\ndelta four\ntail\n"),
                &["contested"],
            ),
            p(
                "a count both cars raise, raised twice: lost",
                Some("n: 10\n"),
                vec![
                    (Some("n: 10\n"), Some("n: 11\n")),
                    (Some("n: 10\n"), Some("n: 11\n")),
                ],
                Some("n: 12\n"),
                &["lost"],
            ),
            p(
                "a car that deletes lines another rewrote: contested",
                Some(M),
                vec![
                    (Some(M), Some("head\nalpha one\ndelta four\ntail\n")),
                    (
                        Some(M),
                        Some("head\nalpha one\nbeta TWO\ngamma three\ndelta four\ntail\n"),
                    ),
                ],
                Some("head\nalpha one\ndelta four\ntail\n"),
                &["contested"],
            ),
            p(
                "a stale car meets main's newer text: contested",
                Some("x: new\n"),
                vec![(Some("x: old\n"), Some("x: car\n"))],
                Some("x: car\n"),
                &["contested"],
            ),
            p(
                "a checksum two cars changed: contested",
                Some("aaaa\n"),
                vec![
                    (Some("aaaa\n"), Some("bbbb\n")),
                    (Some("aaaa\n"), Some("cccc\n")),
                ],
                Some("dddd\n"),
                &["contested"],
            ),
            p(
                "a file the train deletes that no car deleted",
                Some(M),
                vec![],
                None,
                &["unclaimed"],
            ),
            p(
                "a later car rewriting a contested line keeps it contested",
                Some("x: new\n"),
                vec![
                    (Some("x: old\n"), Some("x: car1\n")),
                    (Some("x: new\n"), Some("x: car2\n")),
                ],
                Some("x: car2\n"),
                &["contested"],
            ),
            p(
                "two binary files written over one empty file: contested",
                Some(""),
                vec![(Some(""), Some("a\0x")), (Some(""), Some("b\0y"))],
                Some("a\0xb\0y"),
                &["contested"],
            ),
            Plant {
                label: "two checksums written over one empty checksum: contested",
                path: "t/c/f.txt.sha256",
                main: Some(""),
                cars: vec![(Some(""), Some("aa\n")), (Some(""), Some("bb\n"))],
                regen: Some("aa\nbb\n"),
                want: &["contested"],
            },
            Plant {
                label: "a checksum two cars changed in different characters: contested",
                path: "t/c/f.txt.sha256",
                main: Some("0a1b\n"),
                cars: vec![
                    (Some("0a1b\n"), Some("0a1c\n")),
                    (Some("0a1b\n"), Some("1a1b\n")),
                ],
                regen: Some("1a1c\n"),
                want: &["contested"],
            },
            p(
                "two insertions at one point, then a later car edits the line: order fits R",
                Some("pq\n"),
                vec![
                    (Some("pq\n"), Some("pXq\n")),
                    (Some("pq\n"), Some("pYq\n")),
                    (Some("pq\n"), Some("Pq\n")),
                ],
                Some("PYXq\n"),
                &[],
            ),
            p(
                "two inserted lines at one point, then a later car edits a line beside them",
                Some("a\nb\n"),
                vec![
                    (Some("a\nb\n"), Some("a\nX\nb\n")),
                    (Some("a\nb\n"), Some("a\nY\nb\n")),
                    (Some("a\nb\n"), Some("A\nb\n")),
                ],
                Some("A\nY\nX\nb\n"),
                &[],
            ),
        ]
    }

    /// Whether the claimed text of a plant is no file: main has none and no
    /// car adds one.
    fn plant_e_absent(plant: &Plant) -> bool {
        plant.main.is_none() && plant.cars.iter().all(|(_, head)| head.is_none())
    }

    /// Runs every plant; returns how many came out wrong.
    pub fn verdicts(dir: &Path) -> Result<Vec<(String, bool, String)>, String> {
        let mut out = Vec::new();
        for (n, plant) in plants().into_iter().enumerate() {
            let root = dir.join(n.to_string());
            let put = |tree: &str, text: Option<&str>| -> Result<std::path::PathBuf, String> {
                let d = root.join(tree);
                fs::create_dir_all(d.join("t/c")).map_err(|e| e.to_string())?;
                if let Some(t) = text {
                    fs::write(d.join(plant.path), t).map_err(|e| e.to_string())?;
                }
                Ok(d)
            };
            let main = put("main", plant.main)?;
            let regen = put("regen", plant.regen)?;
            let mut cars = Vec::new();
            for (i, (base, head)) in plant.cars.iter().enumerate() {
                cars.push(Car {
                    name: format!("#{}", i + 1),
                    base: put(&format!("base{i}"), *base)?,
                    head: put(&format!("head{i}"), *head)?,
                });
            }
            let expected = root.join("expected");
            let (res, pass) = check(
                &main,
                &regen,
                &cars,
                &[plant.path.to_string()],
                Some(&expected),
            )?;
            // The claimed text is written exactly when nothing is contested,
            // and on a pass it is the regenerated text.
            let written = std::fs::read(expected.join(plant.path)).ok();
            let contested = plant.want.contains(&"contested");
            let expect_ok = match (&written, contested) {
                (Some(_), true) => false,
                (Some(w), false) => !pass || plant.regen.map(str::as_bytes) == Some(w.as_slice()),
                (None, c) => c || plant_e_absent(&plant),
            };
            let mut kinds: Vec<String> = res["cases"][0]["files"][0]["problems"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|p| p["kind"].as_str().unwrap_or("").to_string())
                .collect();
            kinds.sort();
            kinds.dedup();
            let mut want: Vec<String> = plant.want.iter().map(|s| (*s).to_string()).collect();
            want.sort();
            let right = kinds == want && pass == want.is_empty() && expect_ok;
            out.push((plant.label.to_string(), right, format!("{kinds:?}")));
        }
        Ok(out)
    }

    pub fn run() -> u8 {
        let dir = std::env::temp_dir().join(format!("og-golden-claims-{}", std::process::id()));
        let res = verdicts(&dir);
        let _ = fs::remove_dir_all(&dir);
        match res {
            Ok(v) => {
                let wrong = v.iter().filter(|(_, ok, _)| !ok).count();
                for (label, ok, got) in &v {
                    if *ok {
                        println!("ok      golden-claims: {label}");
                    } else {
                        println!("WRONG   golden-claims: {label} (got {got})");
                    }
                }
                if wrong > 0 {
                    println!(
                        "golden-claims self-test: {wrong} of {} checks went wrong",
                        v.len()
                    );
                    1
                } else {
                    println!(
                        "golden-claims self-test: all {} checks came out as they must",
                        v.len()
                    );
                    0
                }
            }
            Err(e) => {
                eprintln!("og dev golden-claims --self-test: {e}");
                2
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn apply<T: Clone + PartialEq>(a: &[T], b: &[T], edits: &[Edit]) -> Vec<T> {
        let mut out = Vec::new();
        let mut pos = 0;
        for e in edits {
            out.extend_from_slice(&a[pos..e.s]);
            out.extend_from_slice(&b[e.bs..e.be]);
            pos = e.e;
        }
        out.extend_from_slice(&a[pos..]);
        out
    }

    #[test]
    fn diff_round_trips() {
        let cases: &[(&str, &str)] = &[
            ("", ""),
            ("abc", "abc"),
            ("abc", ""),
            ("", "abc"),
            ("abcabba", "cbabac"),
            ("the quick brown fox", "the quack brown box!"),
            ("aaaa", "bbbb"),
        ];
        for (a, b) in cases {
            let (a, b) = (a.as_bytes(), b.as_bytes());
            let edits = diff(a, b);
            assert_eq!(apply(a, b, &edits), b, "{a:?} -> {b:?}");
            for w in edits.windows(2) {
                assert!(
                    w[0].e < w[1].s || w[0].be < w[1].bs,
                    "edits must not touch: {edits:?}"
                );
            }
        }
    }

    #[test]
    fn diff_is_minimal_on_a_known_pair() {
        // The Myers paper's example: 5 edits.
        let edits = diff(b"abcabba", b"cbabac");
        let n: usize = edits.iter().map(|e| (e.e - e.s) + (e.be - e.bs)).sum();
        assert_eq!(n, 5);
    }

    #[test]
    fn touch_rules() {
        assert!(touch((2, 4), (3, 5)));
        assert!(!touch((2, 4), (4, 6)));
        assert!(!touch((4, 4), (4, 6)));
        assert!(!touch((4, 4), (2, 4)));
        assert!(touch((4, 4), (3, 6)));
        assert!(touch((5, 7), (6, 6)));
        assert!(touch((4, 4), (4, 4)));
        assert!(!touch((4, 4), (5, 5)));
    }

    #[test]
    fn merge_chars_combines_disjoint_edits() {
        assert_eq!(
            merge_chars(b"alpha one", b"ALPHA one", b"alpha ONE"),
            Some(vec![b"ALPHA ONE".to_vec()])
        );
        assert_eq!(merge_chars(b"n: 10", b"n: 11", b"n: 12"), None);
        let both = merge_chars(b"ab", b"aXb", b"aYb").unwrap();
        assert_eq!(both.len(), 2);
    }

    #[test]
    fn self_test_plants_come_out_right() {
        let dir =
            std::env::temp_dir().join(format!("og-golden-claims-test-{}", std::process::id()));
        let v = self_test::verdicts(&dir).unwrap();
        let _ = fs::remove_dir_all(&dir);
        let wrong: Vec<_> = v.iter().filter(|(_, ok, _)| !ok).collect();
        assert!(wrong.is_empty(), "{wrong:?}");
    }
}
