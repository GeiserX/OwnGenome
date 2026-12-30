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
use pycompat::text::{lower, strip};
use std::collections::{BTreeMap, BTreeSet};
use std::ffi::{OsStr, OsString};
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
    /// too, so every reading of such a file counts.
    pairs: BTreeSet<String>,
    /// The couples of a passed folder's files ([`couple_of_file`], else every
    /// reading of the name) who are not both in its check or both in its
    /// pedigree: they have left the family.
    old: BTreeSet<(String, String)>,
    /// What all this rests on, so that a run in the place of another one is a
    /// change, also with the same people and the same answer.
    files: Files,
}

impl Family {
    fn names(&self, person: &str) -> bool {
        self.people.contains(person)
            || self
                .pairs
                .iter()
                .any(|p| partners_in(p, person).next().is_some())
    }
}

/// Who the other one of the pair `<a>_<b>` can be when `person` is one of the two.
fn partners_in<'a>(pair: &'a str, person: &str) -> impl Iterator<Item = &'a str> {
    let second = pair.strip_prefix(person).and_then(|p| p.strip_prefix('_'));
    let first = pair.strip_suffix(person).and_then(|p| p.strip_suffix('_'));
    second.into_iter().chain(first).filter(|p| !p.is_empty())
}

/// Every way to read `<a>_<b>` as two names.
fn readings(pair: &str) -> Vec<(String, String)> {
    pair.match_indices('_')
        .map(|(i, _)| (pair[..i].to_owned(), pair[i + 1..].to_owned()))
        .filter(|(a, b)| !a.is_empty() && !b.is_empty())
        .collect()
}

/// The two people of the file `name` (`couple_<a>_<b>.tsv` or `.md`) in
/// `dir`. The table's rows say it, or the report's heading; a table without a
/// row is of the report beside it. The name alone counts only when nothing
/// says it and it reads in one way. `None` when nothing says it, or not of
/// one couple of that name, or when the two files say it of different ones.
pub fn couple_of_file(dir: &Path, name: &str) -> Option<(String, String)> {
    couple_of(name, |f| fs::read(dir.join(f)).ok())
}

/// [`couple_of_file`] with the files as `read` gives them.
pub fn couple_of(name: &str, read: impl Fn(&str) -> Option<Vec<u8>>) -> Option<(String, String)> {
    let base = name.strip_prefix("couple_")?;
    let (pair, table) = match base.strip_suffix(".tsv") {
        Some(pair) => (pair, true),
        None => (base.strip_suffix(".md")?, false),
    };
    let text = |end: &str| {
        let bytes = read(&format!("couple_{pair}{end}"))?;
        Some(String::from_utf8_lossy(&bytes).into_owned())
    };
    let heading = || {
        let text = text(".md")?;
        let line = text.lines().next()?;
        let (a, b) = line
            .strip_prefix("# Couple carrier screen: ")?
            .split_once(" and ")?;
        Some(BTreeSet::from([(a.to_owned(), b.to_owned())]))
    };
    let mut ways = readings(pair);
    // One table is of one couple.
    let of = |said: &BTreeSet<(String, String)>| {
        let (a, b) = said.first().filter(|_| said.len() == 1)?;
        let mut ways = ways.iter();
        ways.find(|(x, y)| (x, y) == (a, b) || (x, y) == (b, a))
            .cloned()
    };
    let (rows, heading) = (text(".tsv").and_then(|t| table_couples(&t)), heading());
    if let (Some(rows), Some(heading)) = (&rows, &heading)
        && !rows.is_empty()
        && of(rows) != of(heading)
    {
        return None;
    }
    let said = match rows {
        Some(rows) if table && !rows.is_empty() => Some(rows),
        None if table => None,
        _ => heading,
    };
    match said {
        Some(said) => of(&said),
        None if ways.len() == 1 => ways.pop(),
        None => None,
    }
}

/// The couples that the rows of a couple's table name; `None` when it is not
/// such a table.
pub fn table_couples(text: &str) -> Option<BTreeSet<(String, String)>> {
    let mut lines = text.lines();
    let head = header(lines.next()?);
    if !["partner_a", "partner_b"]
        .iter()
        .all(|k| head.iter().any(|h| h == k))
    {
        return None;
    }
    let rows = lines.filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let named = rows.map(|l| {
        let r = record(&head, l);
        (r["partner_a"].to_owned(), r["partner_b"].to_owned())
    });
    Some(named.collect())
}

/// Which results under one results folder are held. It is read once, so all
/// of an answer rests on the same files.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Gate {
    root: PathBuf,
    /// The folders that cannot be read: any family can be in one.
    closed: Vec<PathBuf>,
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
            closed,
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
        let mut gate = self.clone();
        gate.closed.push(self.root.clone());
        gate
    }

    /// Whether anything is held.
    pub fn holds_any(&self) -> bool {
        !self.closed.is_empty()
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
        let closed = (!self.closed.is_empty()).then_some(Why::NotFinished);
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
                let partners = f.pairs.iter().flat_map(|p| partners_in(p, person));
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
            f.old.iter().any(|(x, y)| match b {
                Some(b) => (x == a && y == b) || (x == b && y == a),
                None => x == a || y == a,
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

/// One walk over a results folder: what is in it under a name that a family
/// can have.
pub struct Folders {
    /// Those that can be listed and entered, by name.
    pub open: Vec<(String, PathBuf)>,
    /// The others, and the results folder itself when it cannot be read to
    /// its end. As in [`Gate::read`], a dot name counts for nothing here.
    pub closed: Vec<PathBuf>,
}

impl Folders {
    pub fn of(root: &Path) -> Folders {
        let mut closed = Vec::new();
        let mut open = folders(root, &mut closed);
        open.retain(|(name, dir)| {
            let shut = shut(dir);
            if shut && !name.starts_with('.') {
                closed.push(dir.clone());
            }
            !shut
        });
        Folders { open, closed }
    }
}

/// Whether `dir` is there and cannot be listed or entered.
fn shut(dir: &Path) -> bool {
    let no = |e: io::Error| !absent(&e);
    fs::read_dir(dir).is_err_and(no) || fs::symlink_metadata(dir.join(MEMBERS)).is_err_and(no)
}

/// The folders under `root` that a family can have, with their names.
fn folders(root: &Path, closed: &mut Vec<PathBuf>) -> Vec<(String, PathBuf)> {
    match fs::read_dir(root) {
        Ok(entries) => named(root, entries.map(|e| e.map(|e| e.file_name())), closed),
        // Also one that is not there: that is no word that there is no family.
        Err(_) => {
            closed.push(root.to_owned());
            Vec::new()
        }
    }
}

/// [`folders`] from the entries of `root`: one that cannot be read closes `root`.
pub(crate) fn named(
    root: &Path,
    entries: impl Iterator<Item = io::Result<OsString>>,
    closed: &mut Vec<PathBuf>,
) -> Vec<(String, PathBuf)> {
    let mut out = Vec::new();
    for entry in entries {
        let Ok(name) = entry else {
            closed.push(root.to_owned());
            continue;
        };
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
    let (mut pairs, mut couple_files) = (BTreeSet::new(), Vec::new());
    for entry in entries {
        let name = entry?.file_name();
        let Some(name) = name.to_str() else { continue };
        let Some(rest) = name.strip_prefix("couple_") else {
            continue;
        };
        if let Some(pair) = rest.strip_suffix(".tsv").or(rest.strip_suffix(".md")) {
            pairs.insert(pair.to_owned());
            couple_files.push((name.to_owned(), pair.to_owned()));
        }
    }
    let mut files = Files::of(dir)?;
    for (name, _) in &couple_files {
        files
            .couples
            .insert(name.clone(), Got::of(&dir.join(name))?);
    }
    let answer = files.answer(dir);
    let members = files.members.bytes().and_then(members);
    let pedigree = files.pedigree.bytes().and_then(pedigree);
    let (mut checked, mut declared) = (names(members.as_ref()), names(pedigree.as_ref()));
    // A list that is not whole names people too.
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
    let mut old = BTreeSet::new();
    if passed {
        for (name, pair) in couple_files {
            let couples =
                couple_of(&name, |f| files.couple(f)).map_or_else(|| readings(&pair), |c| vec![c]);
            old.extend(couples.into_iter().filter(|(a, b)| {
                ![&checked, &declared]
                    .iter()
                    .any(|list| list.contains(a) && list.contains(b))
            }));
        }
    }
    // A list without a person says as little as none.
    let lists = |p: &Option<People>| p.as_ref().is_some_and(|p| !p.is_empty());
    if answer == Answer::NeverChecked && people.is_empty() {
        return Ok(None);
    }
    Ok(Some(Family {
        held,
        unnamed: held.is_some() && !lists(&members) && !lists(&pedigree),
        passed,
        people,
        pairs,
        old,
        files,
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
#[derive(Debug, Clone, PartialEq, Eq)]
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

#[derive(Debug, Clone, PartialEq, Eq)]
struct Files {
    members: Got,
    pedigree: Got,
    pairs: Got,
    sexes: Got,
    report: Got,
    /// The couples' files by name; only [`family`] reads them.
    couples: BTreeMap<String, Got>,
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
            couples: BTreeMap::new(),
        })
    }

    fn couple(&self, name: &str) -> Option<Vec<u8>> {
        self.couples.get(name)?.bytes().map(<[u8]>::to_vec)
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
        // A check of now can start from the members of version 1.0.1, and end before its tables.
        let no_result = of_run.is_some() && report.as_deref().is_some_and(run_mark::no_result);
        if !list.marked && matches!(self.sexes, Got::Absent) {
            // Version 1.0.1 kept no word of the sexes: a pair that disagrees decides nothing there.
            let fits = pairs.marks.is_empty() && !pairs.mismatch && !no_result;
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

/// The people of a `pedigree.tsv`.
fn pedigree(bytes: &[u8]) -> Option<People> {
    let lines = crate::lines_of(bytes, PEDIGREE).ok()?;
    layout::people_of(Path::new(PEDIGREE), &lines).ok()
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
    if !has("sample") || !has("sequenced") || !unique(&head) {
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
        match r["sequenced"] {
            "yes" => {
                names.insert(name.to_owned());
            }
            "no" => {}
            // A cell that is cut would leave this person out of the check.
            _ => return None,
        }
    }
    Some(Sequenced {
        names,
        marked: has(run_mark::COLUMN),
    })
}

/// Whether no column is there twice, compared as the readers of a pedigree do.
fn unique(head: &[String]) -> bool {
    let names: BTreeSet<String> = head.iter().map(|h| lower(strip(h, None))).collect();
    names.len() == head.len()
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
        || !unique(&head)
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
