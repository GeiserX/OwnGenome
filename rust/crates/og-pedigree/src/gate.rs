//! The one answer on whether a family's results may be shown: the couple
//! screen, and the ranking of step 48.
//!
//! Step 38 checks a family's samples against its pedigree. It writes
//! `relationships.tsv` and `sex_check.tsv`, and last `family_report.md`. The
//! results show only when the family's current folder holds one whole check of
//! one run ([`crate::run_mark`]) and that check passed. A folder without any
//! trace of a check shows them too: step 39 can run alone. Everything else is
//! held. `previous/` never gives an answer. It only says that there was a check.
//!
//! A person named in a held folder is held, in every other family too: the
//! sample itself may be another person's.

use crate::layout::{self, People, header, record};
use crate::run_mark;
use std::collections::BTreeSet;
use std::ffi::OsStr;
use std::fs;
use std::io::{self, ErrorKind};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

const MEMBERS: &str = "members.tsv";
const PEDIGREE: &str = "pedigree.tsv";
const PAIRS: &str = "relationships.tsv";
const SEXES: &str = "sex_check.tsv";
const REPORT: &str = "family_report.md";
/// The files that only a relationship check leaves.
const CHECK_FILES: [&str; 3] = [PAIRS, SEXES, REPORT];
/// The verdict of a pair or a member that disagrees with the pedigree.
const MISMATCH: &str = "mismatch";

/// What the check in a family's folder says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Answer {
    /// The folder has no trace of a check.
    NeverChecked,
    /// One whole check of one run, with no disagreement.
    Passed,
    /// The same of version 1.0.1, which did not mark its runs.
    PassedUnmarked,
    /// One whole check of one run, with a disagreement.
    Refused,
    /// Anything else.
    NotFinished,
}

/// Why a result is held, the surest reason first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Why {
    Refused,
    NotFinished,
    /// The two people of a couple are not both in the family that passed.
    Left,
}

impl Answer {
    fn held(self) -> Option<Why> {
        match self {
            Answer::Refused => Some(Why::Refused),
            Answer::NotFinished => Some(Why::NotFinished),
            _ => None,
        }
    }
}

/// The answer of one folder, with the pairs table it is about.
pub struct Check {
    pub answer: Answer,
    /// The bytes of `relationships.tsv`, as the answer read them.
    pub pairs: Vec<u8>,
}

/// A folder that names people.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Family {
    held: Option<Why>,
    /// Everyone its files name.
    people: BTreeSet<String>,
    /// No list of its people can be read.
    unnamed: bool,
    passed: bool,
    /// The `<a>_<b>` of each `couple_<a>_<b>` file. A name can hold a `_`
    /// too, so both readings of such a file count.
    pairs: BTreeSet<String>,
    /// Those of a passed folder that no two people of its check or of its
    /// pedigree explain: the pair has left the family.
    old: BTreeSet<String>,
}

impl Family {
    fn names(&self, person: &str) -> bool {
        self.people.contains(person) || self.pairs.iter().any(|p| partner_in(p, person).is_some())
    }
}

/// The other half of the pair `<a>_<b>` when `person` is one of the two.
fn partner_in<'a>(pair: &'a str, person: &str) -> Option<&'a str> {
    let first = pair.strip_prefix(person).and_then(|p| p.strip_prefix('_'));
    first.or_else(|| pair.strip_suffix(person)?.strip_suffix('_'))
}

/// Which results under one results folder are held. It is read once, so all
/// of an answer rests on the same files.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Gate {
    root: PathBuf,
    /// A folder cannot be read: any family can be in it.
    closed: bool,
    families: Vec<Family>,
}

impl Gate {
    /// Reads every family folder under `root`. Only the output of `og` names
    /// a folder that cannot be read; no page, report or answer does.
    pub fn read(root: &Path) -> Gate {
        let mut closed = Vec::new();
        let mut families = Vec::new();
        for (name, dir) in folders(root, &mut closed) {
            match family(&dir) {
                Ok(f) => families.extend(f),
                // A disk has closed folders of its own with such a name, and no new family gets one.
                Err(_) if name.starts_with('.') => {}
                Err(_) => closed.push(dir),
            }
        }
        tell(root, &closed);
        Gate {
            root: root.to_owned(),
            closed: !closed.is_empty(),
            families,
        }
    }

    /// The gate of the folder that holds `dir`: a sample's, or a family's.
    pub fn around(dir: &Path) -> Gate {
        let dir = std::path::absolute(dir).unwrap_or_else(|_| dir.to_owned());
        Gate::read(dir.parent().unwrap_or(&dir))
    }

    /// The same files, read again.
    pub fn again(&self) -> Gate {
        Gate::read(&self.root)
    }

    /// The one that holds everything, for files that keep changing.
    pub fn shut(&self) -> Gate {
        Gate {
            closed: true,
            ..self.clone()
        }
    }

    /// Whether anything is held.
    pub fn holds_any(&self) -> bool {
        self.closed
            || self
                .families
                .iter()
                .any(|f| f.held.is_some() || !f.old.is_empty())
    }

    /// Whether a family that names `person` has passed its check.
    pub fn passed(&self, person: &str) -> bool {
        self.families.iter().any(|f| f.passed && f.names(person))
    }

    fn everyone(&self) -> Option<Why> {
        let unnamed = self.families.iter().filter(|f| f.unnamed);
        let closed = self.closed.then_some(Why::NotFinished);
        unnamed.filter_map(|f| f.held).chain(closed).min()
    }

    /// Why the results of `person` are held: a held folder names them.
    pub fn person(&self, person: &str) -> Option<Why> {
        let named = self.families.iter().filter(|f| f.names(person));
        named.filter_map(|f| f.held).chain(self.everyone()).min()
    }

    /// The same for what `person`'s own files can hold of a family: a ranking
    /// does not always say with whom it was made. So it is held with everyone
    /// who shares a family folder with them.
    pub fn sample(&self, person: &str) -> Option<Why> {
        let shared = self.families.iter().filter(|f| f.names(person));
        shared
            .flat_map(|f| {
                let partners = f.pairs.iter().filter_map(|p| partner_in(p, person));
                f.people.iter().map(String::as_str).chain(partners)
            })
            .filter_map(|p| self.person(p))
            .chain(self.person(person))
            .min()
    }

    /// The same for the couple screen of `a`. A table with no finding names
    /// no partner (`None`).
    pub fn couple(&self, a: &str, b: Option<&str>) -> Option<Why> {
        let old = |f: &Family| {
            f.old.iter().any(|pair| match b {
                Some(b) => partner_in(pair, a) == Some(b) || partner_in(pair, b) == Some(a),
                None => partner_in(pair, a).is_some(),
            })
        };
        let left = self.families.iter().any(old).then_some(Why::Left);
        let people = match b {
            Some(b) => self.person(a).into_iter().chain(self.person(b)).min(),
            None => self.sample(a),
        };
        people.into_iter().chain(left).min()
    }
}

/// The folders under `root` that a family can have, with their names.
fn folders(root: &Path, closed: &mut Vec<PathBuf>) -> Vec<(String, PathBuf)> {
    let entries = match fs::read_dir(root) {
        Ok(entries) => entries,
        Err(e) => {
            if !absent(&e) {
                closed.push(root.to_owned());
            }
            return Vec::new();
        }
    };
    let mut out = Vec::new();
    for entry in entries {
        let Ok(entry) = entry else {
            closed.push(root.to_owned());
            continue;
        };
        let name = entry.file_name();
        // Every name that a family's folder can have, those of earlier versions too.
        let Some(name) = name.to_str().filter(|n| !crate::bad_name(n)) else {
            continue;
        };
        out.push((name.to_owned(), root.join(name)));
    }
    out.sort();
    out
}

fn absent(e: &io::Error) -> bool {
    matches!(e.kind(), ErrorKind::NotFound | ErrorKind::NotADirectory)
}

/// One line for each folder that cannot be read. A server asks at each
/// request, so a folder gets a new line only after it could be read again.
fn tell(root: &Path, closed: &[PathBuf]) {
    static TOLD: Mutex<BTreeSet<PathBuf>> = Mutex::new(BTreeSet::new());
    let mut told = TOLD.lock().unwrap_or_else(PoisonError::into_inner);
    told.retain(|p| closed.contains(p) || (p != root && p.parent() != Some(root)));
    for p in closed {
        if told.insert(p.clone()) {
            eprintln!(
                "WARNING: the folder {} cannot be read, so it is not known whether the relationship check \
                 (step 38) refused a family in it. No couple screen and no ranking of step 48 is shown until \
                 this user can read it.",
                p.display()
            );
        }
    }
}

/// The family in `dir`; `None` for a folder that names no one. An error when
/// it cannot be listed or entered.
fn family(dir: &Path) -> io::Result<Option<Family>> {
    let entries = match fs::read_dir(dir) {
        Ok(entries) => entries,
        Err(e) if absent(&e) => return Ok(None),
        Err(e) => return Err(e),
    };
    let mut pairs = BTreeSet::new();
    for entry in entries {
        let name = entry?.file_name();
        let Some(rest) = name.to_str().and_then(|n| n.strip_prefix("couple_")) else {
            continue;
        };
        if let Some(pair) = rest.strip_suffix(".tsv").or(rest.strip_suffix(".md")) {
            pairs.insert(pair.to_owned());
        }
    }
    let files = Files::of(dir)?;
    let answer = files.answer(dir);
    let members = files.members.bytes().and_then(members);
    let pedigree = match files.pedigree {
        Got::Absent => None,
        _ => layout::load(&dir.join(PEDIGREE)).ok().map(|(p, _)| p),
    };
    let (mut checked, mut declared) = (names(members.as_ref()), names(pedigree.as_ref()));
    // The layout reads `NA` as no name; a sample can have it.
    checked.extend(named_in(&files.members, &["sample"]));
    declared.extend(named_in(&files.pedigree, &["sample"]));
    let mut people = &checked | &declared;
    if answer != Answer::NeverChecked {
        for (file, columns) in [
            (&files.pairs, &["sample_a", "sample_b"][..]),
            (&files.sexes, &["sample"][..]),
        ] {
            people.extend(named_in(file, columns));
        }
    }
    let held = answer.held();
    let passed = matches!(answer, Answer::Passed | Answer::PassedUnmarked);
    let together = |pair: &String, list: &BTreeSet<String>| {
        list.iter()
            .any(|a| partner_in(pair, a).is_some_and(|b| list.contains(b)))
    };
    let old = pairs
        .iter()
        .filter(|p| passed && !together(p, &checked) && !together(p, &declared))
        .cloned()
        .collect();
    if answer == Answer::NeverChecked && people.is_empty() {
        return Ok(None);
    }
    Ok(Some(Family {
        held,
        unnamed: held.is_some() && members.is_none() && pedigree.is_none(),
        passed,
        people,
        pairs,
        old,
    }))
}

/// Everyone a list names, relatives without a row of their own too.
fn names(people: Option<&People>) -> BTreeSet<String> {
    let rows = people.into_iter().flatten();
    rows.flat_map(|(name, p)| {
        let relatives = [&p.father, &p.mother, &p.partner].into_iter().flatten();
        std::iter::once(name).chain(relatives).cloned()
    })
    .collect()
}

/// The names in the columns of a table of the check, whatever else it has.
fn named_in(got: &Got, columns: &[&str]) -> Vec<String> {
    let text = String::from_utf8_lossy(got.bytes().unwrap_or_default());
    let mut lines = text.lines();
    let head = header(lines.next().unwrap_or(""));
    lines
        .flat_map(|l| {
            let r = record(&head, l);
            let cells = columns.iter().filter_map(|k| r.get(k).copied());
            cells
                .filter(|c| !c.is_empty())
                .map(str::to_owned)
                .collect::<Vec<_>>()
        })
        .collect()
}

/// A file of a family's folder, read once. A link is followed: Nextflow can
/// publish links, and here a file only decides.
enum Got {
    Absent,
    /// There, and not to be read.
    Bad,
    Bytes(Vec<u8>),
}

impl Got {
    fn of(path: &Path) -> io::Result<Got> {
        match fs::symlink_metadata(path) {
            Err(e) if absent(&e) => Ok(Got::Absent),
            // Its folder cannot be entered.
            Err(e) => Err(e),
            Ok(_) => Ok(fs::read(path).map_or(Got::Bad, Got::Bytes)),
        }
    }

    fn bytes(&self) -> Option<&[u8]> {
        match self {
            Got::Bytes(b) => Some(b),
            _ => None,
        }
    }
}

struct Files {
    members: Got,
    pedigree: Got,
    pairs: Got,
    sexes: Got,
    report: Got,
}

impl Files {
    fn of(dir: &Path) -> io::Result<Files> {
        let get = |f: &str| Got::of(&dir.join(f));
        Ok(Files {
            members: get(MEMBERS)?,
            pedigree: get(PEDIGREE)?,
            pairs: get(PAIRS)?,
            sexes: get(SEXES)?,
            report: get(REPORT)?,
        })
    }

    fn answer(&self, dir: &Path) -> Answer {
        let files = [&self.pairs, &self.sexes, &self.report];
        if files.iter().all(|f| matches!(f, Got::Absent)) {
            return if earlier_check(dir) {
                Answer::NotFinished
            } else {
                Answer::NeverChecked
            };
        }
        self.whole().unwrap_or(Answer::NotFinished)
    }

    /// What one whole check of one run says; `None` when it is not one.
    fn whole(&self) -> Option<Answer> {
        let bytes = self.members.bytes()?;
        let list = sequenced(bytes)?;
        let mark = run_mark::of_bytes(bytes);
        let pairs = table(&self.pairs, &["sample_a", "sample_b"])?;
        let report = match &self.report {
            Got::Absent => None,
            got => Some(String::from_utf8_lossy(got.bytes()?)),
        };
        // A user can have edited the report, so that its mark is gone.
        let of_run = report.as_deref().and_then(run_mark::of_report);
        if of_run.is_some_and(|m| m != mark) || !pairs.covers(&list.names) {
            return None;
        }
        if !list.marked && matches!(self.sexes, Got::Absent) {
            // Version 1.0.1 kept no word of the sexes: a pair that disagrees decides nothing there.
            let fits = pairs.marks.is_empty() && !pairs.mismatch;
            return fits.then_some(Answer::PassedUnmarked);
        }
        let sexes = table(&self.sexes, &["sample"])?;
        let one_run = |t: &Table| t.marks.len() == 1 && t.marks.contains(&mark);
        if !one_run(&pairs) || !one_run(&sexes) || !sexes.covers(&list.names) {
            return None;
        }
        if pairs.mismatch || sexes.mismatch {
            return Some(Answer::Refused);
        }
        let no_result = of_run.is_some() && report.as_deref().is_some_and(run_mark::no_result);
        (!no_result).then_some(Answer::Passed)
    }
}

/// What the check in the folder `dir` says, for a reader of its tables.
pub fn check(dir: &Path) -> Check {
    match Files::of(dir) {
        Ok(files) => Check {
            answer: files.answer(dir),
            pairs: match files.pairs {
                Got::Bytes(b) => b,
                _ => Vec::new(),
            },
        },
        Err(_) => Check {
            answer: Answer::NotFinished,
            pairs: Vec::new(),
        },
    }
}

/// Whether `previous/` holds a file of a check, or cannot say so. No file
/// there is opened.
fn earlier_check(dir: &Path) -> bool {
    let mut entries = match fs::read_dir(dir.join("previous")) {
        Ok(entries) => entries,
        Err(e) => return !absent(&e),
    };
    entries.any(|entry| {
        let Ok(entry) = entry else { return true };
        let is_check = |n: &OsStr| CHECK_FILES.iter().any(|f| n == OsStr::new(f));
        is_check(&entry.file_name())
            || CHECK_FILES.iter().any(|f| {
                fs::symlink_metadata(entry.path().join(f)).map_or_else(|e| !absent(&e), |_| true)
            })
    })
}

/// The people of a `members.tsv`.
fn members(bytes: &[u8]) -> Option<People> {
    let text = String::from_utf8_lossy(bytes);
    let lines: Vec<String> = text.lines().map(str::to_owned).collect();
    layout::read_members_tsv(Path::new(MEMBERS), &lines).ok()
}

/// The sequenced people of a whole `members.tsv`, by the writer's own cells:
/// `NA` is a name there.
struct Sequenced {
    names: BTreeSet<String>,
    marked: bool,
}

fn sequenced(bytes: &[u8]) -> Option<Sequenced> {
    let text = std::str::from_utf8(bytes).ok()?;
    let mut lines = text.lines();
    let head = header(lines.next()?);
    let has = |k: &str| head.iter().filter(|h| *h == k).count() == 1;
    if !has("sample") || !has("sequenced") {
        return None;
    }
    let (mut seen, mut names) = (BTreeSet::new(), BTreeSet::new());
    for line in lines {
        let r = record(&head, line);
        let name = r["sample"];
        if line.split('\t').count() != head.len()
            || name.is_empty()
            || !seen.insert(name.to_owned())
        {
            return None;
        }
        if r["sequenced"] == "yes" {
            names.insert(name.to_owned());
        }
    }
    Some(Sequenced {
        names,
        marked: has(run_mark::COLUMN),
    })
}

/// A whole table of the check.
struct Table {
    /// The people of each row.
    rows: Vec<Vec<String>>,
    /// The runs its rows name; none in version 1.0.1.
    marks: BTreeSet<String>,
    mismatch: bool,
}

/// `None` unless every line has all its cells and a verdict of the check.
fn table(got: &Got, people: &[&str]) -> Option<Table> {
    let text = std::str::from_utf8(got.bytes()?).ok()?;
    let mut lines = text.lines();
    let head = header(lines.next()?);
    let has = |k: &str| head.iter().any(|h| h == k);
    let marked = has(run_mark::COLUMN);
    // `reason` is the last column of a table without marks: a header cut before it is not whole.
    if !people.iter().all(|k| has(k))
        || !has("verdict")
        || !(marked || has("reason"))
        || head.iter().collect::<BTreeSet<_>>().len() != head.len()
    {
        return None;
    }
    let mut t = Table {
        rows: Vec::new(),
        marks: BTreeSet::new(),
        mismatch: false,
    };
    for line in lines {
        let r = record(&head, line);
        let verdict = r["verdict"];
        if line.split('\t').count() != head.len()
            || !matches!(verdict, "ok" | MISMATCH | "not_checked" | "warn")
        {
            return None;
        }
        t.mismatch |= verdict == MISMATCH;
        t.rows
            .push(people.iter().map(|k| r[*k].to_owned()).collect());
        if marked {
            t.marks.insert(r[run_mark::COLUMN].to_owned());
        }
    }
    Some(t)
}

impl Table {
    /// Whether it has one row for each of `people`, or one for each pair of
    /// them, and no other. A check of fewer than two compares nothing.
    fn covers(&self, people: &BTreeSet<String>) -> bool {
        let mut rows: Vec<Vec<&str>> = self
            .rows
            .iter()
            .map(|r| {
                let mut r: Vec<&str> = r.iter().map(String::as_str).collect();
                r.sort_unstable();
                r
            })
            .collect();
        rows.sort();
        let list: Vec<&str> = people.iter().map(String::as_str).collect();
        let singles = list.iter().map(|a| vec![*a]);
        let pairs = list.iter().enumerate();
        let pairs = pairs.flat_map(|(i, a)| list[i + 1..].iter().map(|b| vec![*a, *b]));
        list.len() > 1 && (rows == singles.collect::<Vec<_>>() || rows == pairs.collect::<Vec<_>>())
    }
}
