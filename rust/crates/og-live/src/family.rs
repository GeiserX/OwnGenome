//! `og live family`: the live site's family page, from the files the
//! family steps wrote.
//!
//! A family folder under GENOME_DIR (one holding `members.tsv` or
//! `pedigree.tsv`, as steps 38 and 39 and the Nextflow family workflow
//! leave it) is a run of kind `family`. Its page shows the pedigree (drawn
//! from that file at request time, [`og_pedigree::layout`]), each child's
//! chromosome map (`<child>_segments.svg`), the relationship check, the
//! shared segments and the couple carrier screen, as the steps wrote them.
//!
//! ```text
//! og live family state DIR [--name NAME]
//!     state.json's plugins.family of the family in DIR: its members, each
//!     child with its parents and map, the relationship and shared-segment
//!     rows, whether step 38's check refused the family, each couple's counts, the plan and the files the page may open.
//! og live family page DIR [--name NAME] [--root ROOT] [--input FILE|-]
//!     family.json: the state, the pedigree's layout (so each person is a
//!     link), the relationship and shared-segment rows with their measured
//!     numbers, each couple's gene rows, each child's inherited stretches
//!     (<child>_segments.tsv), the de novo and compound-het candidates
//!     (de_novo.tsv, compound_het.tsv) with whether each child was assessed
//!     and why not, and GRCh38's chromosome lengths. INPUT (JSON) holds what
//!     only the site knows: "runs" (each member run's entry, copied into
//!     family.json as it is), "candidates" (each child's run folder: the
//!     compound-het line then says whether step 23 wrote the candidates step
//!     38 pairs) and "summaries" (each member's run folder: the members side
//!     by side from each summary.json). A run folder is read only inside
//!     ROOT. Exit 1 when a file of the family cannot be read.
//! og live family families ROOT
//!     every family folder under ROOT as /runs.json lists it: name, dir,
//!     kind, members ([] while the pedigree cannot be read) and unreadable
//!     (while family.json cannot be built from the folder).
//! og live family files DIR
//!     the files of the family folder the page may open, as a JSON list.
//!     Exit 2 when the folder holds no pedigree that names anyone.
//! og live family svg DIR [--title TEXT]
//!     the pedigree as an SVG (default title: the folder's name). Exit 2 when
//!     the folder holds no pedigree that names anyone.
//! ```
//!
//! A verdict of the relationship check is shown only when it belongs to the
//! `members.tsv` beside it ([`og_pedigree::run_mark`]). Without one that
//! does, and after a refusal, no family result is shown or served: it is
//! from an earlier run, or nothing says which run it is from.
//!
//! It computes nothing about genetics: it reads the files the steps wrote,
//! counts their rows and draws the pedigree the file declares. A file of
//! the family folder that links out of it is never read, and the page never
//! shows where it points.

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{self, BufReader, Read, Write};
use std::path::{Component, Path, PathBuf};
use std::time::SystemTime;

use indexmap::IndexMap;
use og_io::{Lines, Utf8};
use og_pedigree::gate::{self, Answer, Folders, Gate, Why};
use og_pedigree::layout::{self, People};
use og_pedigree::{PED_COLUMNS, run_mark};
pub use og_summary::repeat_holds::hold_saved;
use pycompat::json::{Dump, Value, dumps, loads};
use pycompat::text::{lower, strip};
use pycompat::value::{get, py_str, truthy};

use crate::state::{obj, s};

const USAGE: &str = "usage: og live family state DIR [--name NAME]\n       \
     og live family page DIR [--name NAME] [--root ROOT] [--input FILE|-]\n       \
     og live family families ROOT\n       \
     og live family files DIR\n       \
     og live family svg DIR [--title TEXT]\n";

/// The family's result files the page may open, besides the drawn pedigree
/// and the per-child and per-couple files (named from the members).
const FIXED: [&str; 7] = [
    "family_report.md",
    "ibd_report.md",
    "relationships.tsv",
    "ibd_pairs.tsv",
    "family_plan.tsv",
    "members.tsv",
    "pedigree.tsv",
];
pub const TRIO_FILES: [&str; 2] = ["de_novo.tsv", "compound_het.tsv"];
const SEGMENT_KEYS: [&str; 10] = [
    "side",
    "parent",
    "chrom",
    "start",
    "end",
    "length_bp",
    "sites",
    "discordant",
    "ancestor",
    "basis",
];
const DE_NOVO_KEYS: [&str; 12] = [
    "child",
    "chrom",
    "pos",
    "ref",
    "alt",
    "child_gt",
    "father_gt",
    "mother_gt",
    "child_dp",
    "child_gq",
    "child_ab",
    "quality",
];
const COMP_KEYS: [&str; 7] = [
    "child",
    "gene",
    "variant_a",
    "variant_b",
    "a_from",
    "b_from",
    "phase",
];
const REL_KEYS: [&str; 10] = [
    "sample_a",
    "sample_b",
    "declared",
    "expected_relatedness",
    "relatedness",
    "ibs0",
    "ibs2",
    "sites",
    "verdict",
    "reason",
];
const SEX_KEYS: [&str; 3] = ["sample", "verdict", "reason"];
const IBD_KEYS: [&str; 9] = [
    "sample_a",
    "sample_b",
    "declared",
    "segments",
    "shared_cm",
    "ibd2_cm",
    "longest_cm",
    "relatedness",
    "degree",
];
const COUPLE_KEYS: [&str; 14] = [
    "gene",
    "inheritance",
    "condition",
    "result",
    "offspring_risk",
    "partner_a",
    "findings_a",
    "partner_b",
    "findings_b",
    "explanation",
    "genotype_model",
    "cdna_check_a",
    "cdna_check_b",
    // set by `couple_rows`: "yes" when the other partner was not fully assessed
    "partner_not_assessed",
];
/// GRCh38's chr1 to chr22 and chrX, which the painting of each child's
/// stretches scales by (UCSC hg38 chrom.sizes).
pub const GRCH38: [(&str, i64); 23] = [
    ("chr1", 248956422),
    ("chr2", 242193529),
    ("chr3", 198295559),
    ("chr4", 190214555),
    ("chr5", 181538259),
    ("chr6", 170805979),
    ("chr7", 159345973),
    ("chr8", 145138636),
    ("chr9", 138394717),
    ("chr10", 133797422),
    ("chr11", 135086622),
    ("chr12", 133275309),
    ("chr13", 114364328),
    ("chr14", 107043718),
    ("chr15", 101991189),
    ("chr16", 90338345),
    ("chr17", 83257441),
    ("chr18", 80373285),
    ("chr19", 58617616),
    ("chr20", 64444167),
    ("chr21", 46709983),
    ("chr22", 50818468),
    ("chrX", 156040895),
];
/// The groups of the side-by-side table, in its order.
const GROUPS: [&str; 4] = ["Medicines", "HLA", "Haplogroups", "Blood groups"];

/// A file of the family that exists but cannot be read: family.json is
/// then not built. The text names the kind of error, never a path.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unreadable(pub String);

impl Unreadable {
    fn of(e: &io::Error) -> Unreadable {
        Unreadable(
            match e.kind() {
                io::ErrorKind::PermissionDenied => "PermissionError",
                io::ErrorKind::NotFound => "FileNotFoundError",
                io::ErrorKind::IsADirectory => "IsADirectoryError",
                _ => "OSError",
            }
            .into(),
        )
    }
}

// --- paths ------------------------------------------------------------------------------

/// `os.path.realpath`: links followed as far as they go, `..` taken after
/// them; a part that does not exist is kept as written.
pub fn realpath(p: &Path) -> PathBuf {
    fn resolve(p: &Path, depth: usize) -> PathBuf {
        let mut out = PathBuf::from("/");
        for c in p.components() {
            match c {
                Component::Prefix(_) | Component::RootDir | Component::CurDir => {}
                Component::ParentDir => {
                    out.pop();
                }
                Component::Normal(name) => {
                    let cand = out.join(name);
                    let link =
                        fs::symlink_metadata(&cand).is_ok_and(|m| m.file_type().is_symlink());
                    out = match fs::read_link(&cand) {
                        Ok(t) if link && depth < 40 => resolve(&out.join(t), depth + 1),
                        _ => cand,
                    };
                }
            }
        }
        out
    }
    resolve(&absolute(p), 0)
}

/// `os.path.abspath`: against the working folder, `.` and `..` taken by
/// their names alone.
fn absolute(p: &Path) -> PathBuf {
    let joined = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("/"))
            .join(p)
    };
    let mut out = PathBuf::from("/");
    for c in joined.components() {
        match c {
            Component::ParentDir => {
                out.pop();
            }
            Component::Normal(n) => out.push(n),
            _ => {}
        }
    }
    out
}

/// Whether `path`, links followed, is `top` or inside it.
pub fn inside(path: &Path, top: &Path) -> bool {
    realpath(path).starts_with(realpath(top))
}

fn is_file(p: &Path) -> bool {
    fs::metadata(p).is_ok_and(|m| m.is_file())
}

/// A folder holding `members.tsv` or `pedigree.tsv`.
pub fn is_family(d: &Path) -> bool {
    d.is_dir() && layout::MARKERS.iter().any(|m| is_file(&d.join(m)))
}

/// A run name: a letter or digit, then letters, digits, `.`, `_` and `-`.
pub fn valid_name(n: &str) -> bool {
    let mut cs = n.chars();
    cs.next().is_some_and(|c| c.is_ascii_alphanumeric())
        && cs.all(|c| c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-'))
}

/// A name that a family's folder can have, those of earlier versions too: a
/// run name, or one that starts with `.` or `_`.
pub fn family_name(n: &str) -> bool {
    !og_pedigree::bad_name(n) && !matches!(n, "." | "..")
}

/// The family folders under `root` that can be listed and entered,
/// `(name, dir)` sorted by name.
pub fn family_dirs(root: &Path) -> Vec<(String, PathBuf)> {
    families_of(Folders::of(root).open, root)
}

fn families_of(mut dirs: Vec<(String, PathBuf)>, root: &Path) -> Vec<(String, PathBuf)> {
    dirs.retain(|(_, d)| inside(d, root) && is_family(d));
    dirs
}

// --- the family's files -----------------------------------------------------------------

/// A row of a tab-separated file by its header's names.
pub type Row = IndexMap<String, String>;

/// The rows of a tab-separated file with a header line, comments and blank
/// lines skipped, short rows padded; none when it is not there or is a link
/// out of its own folder (the page serves only what the family folder
/// itself holds).
pub fn read_tsv(path: &Path) -> Result<Vec<Row>, Unreadable> {
    let dir = absolute(path)
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_default();
    if !is_file(path) || !inside(path, &dir) {
        return Ok(Vec::new());
    }
    let f = fs::File::open(path).map_err(|e| Unreadable::of(&e))?;
    let mut lines = Lines::new(BufReader::new(f), Utf8::Replace);
    let mut line = String::new();
    let head: Vec<String> = if lines.read_line(&mut line).map_err(|e| Unreadable::of(&e))? {
        line.trim_end_matches(['\r', '\n'])
            .trim_start_matches('#')
            .split('\t')
            .map(str::to_owned)
            .collect()
    } else {
        vec![String::new()]
    };
    let mut rows = Vec::new();
    while lines.read_line(&mut line).map_err(|e| Unreadable::of(&e))? {
        let l = line.trim_end_matches(['\r', '\n']);
        if pycompat::text::strip(l, None).is_empty() || l.starts_with('#') {
            continue;
        }
        let vals: Vec<&str> = l.split('\t').collect();
        let mut r = Row::new();
        for (i, h) in head.iter().enumerate() {
            r.insert(h.clone(), vals.get(i).copied().unwrap_or("").to_owned());
        }
        rows.push(r);
    }
    Ok(rows)
}

fn cell<'a>(r: &'a Row, k: &str) -> Option<&'a str> {
    r.get(k).map(String::as_str)
}

fn opt(v: Option<&str>) -> Value {
    v.map_or(Value::Null, s)
}

fn keep(r: &Row, keys: &[&str]) -> Value {
    Value::Object(
        keys.iter()
            .map(|k| ((*k).to_owned(), opt(cell(r, k))))
            .collect(),
    )
}

fn as_obj(v: &mut Value) -> &mut IndexMap<String, Value> {
    match v {
        Value::Object(o) => o,
        _ => unreachable!("built as an object"),
    }
}

/// The people of the family folder, or why the pedigree cannot be read.
pub fn members_of(d: &Path) -> Result<People, String> {
    let (people, _) = layout::load(d)?;
    if people.is_empty() {
        return Err("the pedigree names no one".into());
    }
    // step 38 gives each parent and partner a row; without it a child could
    // pass for a person with no parents
    if people.values().any(|p| {
        [&p.father, &p.mother, &p.partner]
            .into_iter()
            .flatten()
            .any(|r| !people.contains_key(r))
    }) {
        return Err("the pedigree names a relative who has no row".into());
    }
    Ok(people)
}

/// `(a, b, couple_<a>_<b>)` of each pair of partners, `a` and `b` sorted by
/// name as step 39 names them.
pub fn couple_names(people: &People) -> Vec<(String, String, String)> {
    layout::couples(people)
        .into_iter()
        .filter(|(a, b)| {
            people[a].partner.as_deref() == Some(b.as_str())
                || people[b].partner.as_deref() == Some(a.as_str())
        })
        .map(|(a, b)| {
            let (x, y) = if a <= b { (a, b) } else { (b, a) };
            let base = format!("couple_{x}_{y}");
            (x, y, base)
        })
        .collect()
}

/// The file names of the family folder the page may open: those that are
/// there, inside the folder.
pub fn served_files(d: &Path, people: &People) -> Vec<String> {
    // a file of the check that cannot be read vouches for nothing
    served(
        d,
        people,
        &Verdict::of(d).unwrap_or_default(),
        &Gate::around(d),
    )
}

/// The bytes of the family's file `name` when the page may open it. A couple's
/// file can be exchanged after the list was made, so its own bytes say here
/// whose it is.
pub fn served_file(d: &Path, name: &str, gate: &Gate) -> Option<Vec<u8>> {
    let people = members_of(d).ok()?;
    let verdict = Verdict::of(d).unwrap_or_default();
    let listed = served(d, &people, &verdict, gate).iter().any(|f| f == name);
    let path = d.join(name);
    if !listed || !inside(&path, d) {
        return None;
    }
    let body = fs::read(path).ok()?;
    of_its_couple(d, name, &body, &people, gate).then_some(body)
}

/// Whether `body`, read from the file `name`, is not a couple's or is of the
/// couple here whose file has that name, and nothing holds them.
fn of_its_couple(d: &Path, name: &str, body: &[u8], people: &People, gate: &Gate) -> bool {
    let Some(base) = name.strip_suffix(".tsv").or(name.strip_suffix(".md")) else {
        return true;
    };
    if !base.starts_with("couple_") {
        return true;
    }
    let of = gate::couple_of(name, |f| {
        if f == name {
            Some(body.to_vec())
        } else {
            fs::read(d.join(f)).ok()
        }
    });
    of.is_some_and(|(a, b)| {
        gate.couple(&a, Some(&b)).is_none()
            && couple_names(people)
                .iter()
                .any(|(x, y, file)| (x, y) == (&a, &b) && file == base)
    })
}

fn served(d: &Path, people: &People, verdict: &Verdict, gate: &Gate) -> Vec<String> {
    let opted_out = opted_out_members(d, people);
    let mut names: Vec<String> = FIXED.iter().map(|f| (*f).to_owned()).collect();
    // a plan that cannot be read may name anyone
    let plan_hidden = plan_rows(d, people).map_or(true, |(_, hidden)| hidden);
    names.retain(|name| match name.as_str() {
        "family_plan.tsv" => !plan_hidden,
        "members.tsv" => !members_hold_others(d, people),
        "pedigree.tsv" => !pedigree_names_others(d, people),
        "relationships.tsv" => verdict.whole(),
        "family_report.md" => verdict.results() || verdict.no_result,
        "ibd_report.md" | "ibd_pairs.tsv" => verdict.ibd(),
        _ => true,
    });
    if !opted_out.is_empty() {
        names.retain(|name| name != "family_report.md");
    }
    if verdict.results() {
        names.extend(people.keys().map(|s| format!("{s}_segments.svg")));
    }
    for (a, b, base) in couple_names(people) {
        if gate.couple(&a, Some(&b)).is_some() || opted_out.contains(&a) || opted_out.contains(&b) {
            continue;
        }
        // The name can be another couple's too: the file says whose it is.
        names.extend(
            [format!("{base}.md"), format!("{base}.tsv")]
                .into_iter()
                .filter(|f| {
                    gate::couple_of_file(d, f).is_some_and(|c| c == (a.clone(), b.clone()))
                }),
        );
    }
    let mut out: Vec<String> = names
        .into_iter()
        .collect::<HashSet<_>>()
        .into_iter()
        .filter(|n| is_file(&d.join(n)) && inside(&d.join(n), d))
        .collect();
    out.sort();
    out
}

/// Whether `pedigree.tsv` may name a sample that is not among `people`. Step
/// 39 writes it too, so it can be newer than the `members.tsv` of the last
/// step 38. One that cannot be read may name anyone, and so may a comment, a
/// column of the user's own or a column that stands twice.
fn pedigree_names_others(d: &Path, people: &People) -> bool {
    let path = d.join("pedigree.tsv");
    if !is_file(&path) {
        return false;
    }
    let Ok(text) = og_pedigree::text_lines(&path.to_string_lossy()) else {
        return true;
    };
    let mut lines = text
        .iter()
        .map(|l| strip(l, None))
        .filter(|l| !l.is_empty());
    // the first line is the header, which can start with a '#'
    let head: Vec<String> = lines
        .next()
        .unwrap_or("")
        .trim_start_matches('#')
        .split('\t')
        .map(|c| lower(strip(c, None)))
        .collect();
    let own_columns = head
        .iter()
        .enumerate()
        .all(|(i, c)| PED_COLUMNS.contains(&c.as_str()) && !head[..i].contains(c));
    !own_columns
        || lines.any(|l| l.starts_with('#'))
        || layout::load(&path).map_or(true, |(named, _)| {
            named.keys().any(|sample| !people.contains_key(sample))
        })
}

/// The reason of a plan row whose own reason the page does not show.
const NEWER_PLAN: &str = "this plan does not fit the samples on this page: run step 38 again";

/// The header, analyses and decisions of `og family plan`.
const PLAN_HEAD: &str = "family\tanalysis\tmembers\tdecision\treason";
const PLAN_ANALYSES: [&str; 5] = [
    "joint_call",
    "trio_phasing",
    "inheritance_map",
    "shared_segments",
    "couple_carrier",
];
const PLAN_DECISIONS: [&str; 3] = ["runs", "skipped", "waiting"];

/// The reasons of `og family plan` that name no one.
const PLAN_REASONS: [&str; 6] = [
    "the family has 0 sample with a row (none); the family analysis needs two or more",
    "no child has both parents sequenced; phasing by inheritance needs a trio",
    "no child has a sequenced parent",
    "Beagle phases the joint call against step 26b's panel and hap-ibd lists the DNA each pair shares",
    "no phasing panel: install it with setup.sh --ancestry-fine-panel",
    "no two samples of the family are marked as partners",
];

/// What stands before and after the names in its reasons that list samples.
const PLAN_REASONS_OF: [(&str, &str); 4] = [
    (
        "the family has 1 sample with a row (",
        "); the family analysis needs two or more",
    ),
    (
        "no child has both parents sequenced (",
        " has one); phasing by inheritance needs a trio",
    ),
    ("WhatsHap phases ", " by inheritance from both parents"),
    (
        "the allele each sequenced parent passed on, and the chromosome map, of ",
        "",
    ),
];

/// Whether `reason` is a sentence of `og family plan` that names only samples
/// that are `listed`.
fn plan_reason(reason: &str, listed: &dyn Fn(&str) -> bool) -> bool {
    let names = |t: &str| t.split(", ").all(listed);
    let lacking = |t: &str| {
        t.split("; ").all(|one| {
            one.split_once(" has no ").is_some_and(|(s, what)| {
                listed(s)
                    && (what == format!("gVCF yet: run run-all.sh {s} first")
                        || what
                            == format!(
                                "ClinVar hits yet (step 06 writes clinvar/{s}_clinvar_hits.vcf): run run-all.sh {s} first"
                            ))
            })
        })
    };
    if let Some(rest) = reason
        .strip_prefix("GLnexus joint call, somalier relationship check and the family report of ")
    {
        return match rest.split_once("; left out: ") {
            None => names(rest),
            Some((called, out)) => {
                names(called)
                    && out
                        .strip_suffix(" (run step 38 again after its run)")
                        .is_some_and(lacking)
            }
        };
    }
    if let Some((a, b)) = reason
        .strip_prefix("carrier screen of ")
        .and_then(|pair| pair.split_once(" and "))
    {
        return listed(a) && listed(b);
    }
    PLAN_REASONS.contains(&reason)
        || lacking(reason)
        || PLAN_REASONS_OF.iter().any(|(before, after)| {
            reason
                .strip_prefix(before)
                .and_then(|r| r.strip_suffix(after))
                .is_some_and(names)
        })
}

/// The rows of `family_plan.tsv`, and whether the page may not open the file.
/// Each run-all.sh writes the plan again from the family file, but the page's
/// people come from the last step 38, so the two can differ. A row that names
/// another sample keeps its decision and the members the page lists. The file
/// can be opened only when all of it is what `og family plan` writes about
/// this family; a row in another form is not shown.
fn plan_rows(d: &Path, people: &People) -> Result<(Vec<Row>, bool), Unreadable> {
    let path = d.join("family_plan.tsv");
    if !is_file(&path) || !inside(&path, d) {
        return Ok((Vec::new(), false));
    }
    let bytes = fs::read(&path).map_err(|e| Unreadable::of(&e))?;
    let text = String::from_utf8_lossy(&bytes);
    let mut lines = text.strip_suffix('\n').unwrap_or(&text).split('\n');
    if lines.next() != Some(PLAN_HEAD) {
        return Ok((Vec::new(), true));
    }
    let listed = |s: &str| people.contains_key(s);
    let folder = folder_name(d);
    let mut rows = Vec::new();
    let mut hidden = false;
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let &[family, analysis, members, decision, reason] = cells.as_slice() else {
            hidden = true;
            continue;
        };
        if !PLAN_ANALYSES.contains(&analysis) || !PLAN_DECISIONS.contains(&decision) {
            hidden = true;
            continue;
        }
        // the page does not show this cell, but the file does
        hidden |= family != folder && family != og_pedigree::DEFAULT_FAMILY;
        let (mut members, mut reason) = (members.to_owned(), reason);
        if (members != "." && !members.split(',').all(listed)) || !plan_reason(reason, &listed) {
            hidden = true;
            let kept: Vec<&str> = members.split(',').filter(|m| listed(m)).collect();
            members = if kept.is_empty() {
                ".".to_owned()
            } else {
                kept.join(",")
            };
            reason = NEWER_PLAN;
        }
        rows.push(Row::from_iter([
            ("analysis".to_owned(), analysis.to_owned()),
            ("members".to_owned(), members),
            ("decision".to_owned(), decision.to_owned()),
            ("reason".to_owned(), reason.to_owned()),
        ]));
    }
    Ok((rows, hidden))
}

/// Whether `members.tsv` holds more than `og family prepare` writes about
/// `people`: a comment, a cell or column of the user's own, another name.
fn members_hold_others(d: &Path, people: &People) -> bool {
    const HEAD: &str = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced";
    let Ok(text) = fs::read_to_string(d.join("members.tsv")) else {
        return true;
    };
    let mut lines = text.strip_suffix('\n').unwrap_or(&text).split('\n');
    let has_run = match lines.next().and_then(|head| head.strip_prefix(HEAD)) {
        Some("") => false,
        Some("\trun") => true,
        _ => return true,
    };
    let yes_no = |v: &str| matches!(v, "yes" | "no");
    // step 38's run: a time and numbers, or the name of a Nextflow work folder
    let run_id = |v: &str| {
        v.chars()
            .all(|c| c.is_ascii_hexdigit() || matches!(c, 'T' | 'Z' | '-'))
    };
    !lines.all(|line| {
        let cells: Vec<&str> = line.split('\t').collect();
        let (own, run) = cells.split_at(cells.len().min(7));
        let &[sample, sex, father, mother, partner, row, sequenced] = own else {
            return false;
        };
        people.contains_key(sample)
            && matches!(sex, "" | "male" | "female")
            && [father, mother, partner]
                .iter()
                .all(|p| p.is_empty() || people.contains_key(*p))
            && yes_no(row)
            && yes_no(sequenced)
            && run.len() == usize::from(has_run)
            && run.iter().all(|v| run_id(v))
    })
}

fn opted_out_members(d: &Path, people: &People) -> HashSet<String> {
    let Some(root) = d.parent() else {
        return HashSet::new();
    };
    people
        .keys()
        .filter(|name| family_name(name))
        .filter_map(|name| {
            let member = root.join(name);
            (!inside(&member, root) || !crate::state::secondary_findings_enabled(&member))
                .then(|| name.clone())
        })
        .collect()
}

const COUPLE_REQUIRED: [&str; 9] = [
    "gene",
    "condition",
    "result",
    "offspring_risk",
    "partner_a",
    "findings_a",
    "partner_b",
    "findings_b",
    "explanation",
];

/// Reads and validates `couple_<a>_<b>.tsv` for the pair `(a, b)`.
/// Returns `Ok(None)` when the TSV is absent, outside the folder, lacks
/// required columns, or contains rows whose partners/results do not match
/// `(a, b)` consistently. Returns `Ok(Some(rows))` only for a valid table.
fn couple_table(
    d: &Path,
    a: &str,
    b: &str,
    base: &str,
    hide: bool,
) -> Result<Option<Vec<Row>>, Unreadable> {
    let path = d.join(format!("{base}.tsv"));
    if !is_file(&path) || !inside(&path, d) {
        return Ok(None);
    }
    let f = fs::File::open(&path).map_err(|e| Unreadable::of(&e))?;
    let mut lines = Lines::new(BufReader::new(f), Utf8::Replace);
    let mut line = String::new();
    if !lines.read_line(&mut line).map_err(|e| Unreadable::of(&e))? {
        return Ok(None);
    }
    let head: Vec<String> = line
        .trim_end_matches(['\r', '\n'])
        .trim_start_matches('#')
        .split('\t')
        .map(str::to_owned)
        .collect();
    if COUPLE_REQUIRED.iter().any(|k| !head.iter().any(|h| h == k)) {
        return Ok(None);
    }
    let mut rows = Vec::new();
    let mut first_pair: Option<(String, String)> = None;
    while lines.read_line(&mut line).map_err(|e| Unreadable::of(&e))? {
        let l = line.trim_end_matches(['\r', '\n']);
        if pycompat::text::strip(l, None).is_empty() || l.starts_with('#') {
            continue;
        }
        let vals: Vec<&str> = l.split('\t').collect();
        let mut r = Row::new();
        for (i, h) in head.iter().enumerate() {
            r.insert(h.clone(), vals.get(i).copied().unwrap_or("").to_owned());
        }
        let pa = cell(&r, "partner_a").unwrap_or("");
        let pb = cell(&r, "partner_b").unwrap_or("");
        let res = cell(&r, "result").unwrap_or("");
        let matches_slot = a != b && ((pa == a && pb == b) || (pa == b && pb == a));
        let valid_res = matches!(res, "shared" | "x_linked" | "one_partner" | "unresolved");
        if !matches_slot || !valid_res {
            return Ok(None);
        }
        match &first_pair {
            None => first_pair = Some((pa.to_owned(), pb.to_owned())),
            Some((fa, fb)) if fa != pa || fb != pb => return Ok(None),
            _ => {}
        }
        rows.push(r);
    }
    // Without a row the table names no one, and its name can be another couple's.
    // The report beside it can also be of another couple.
    if gate::couple_of_file(d, &format!("{base}.tsv")).is_none_or(|c| c != (a.into(), b.into())) {
        return Ok(None);
    }
    if hide {
        rows.retain(|row| !cell(row, "gene").is_some_and(og_summary::secondary_findings::hides));
    }
    // A one-partner row whose other partner was not fully assessed (step
    // 39 ends its risk so): the page counts and labels it on its own.
    for row in &mut rows {
        if cell(row, "result") == Some("one_partner")
            && cell(row, "offspring_risk").is_some_and(|r| {
                r.ends_with(og_summary::collect::group_c::ONE_PARTNER_NOT_ASSESSED)
            })
        {
            row.insert("partner_not_assessed".to_owned(), "yes".to_owned());
        }
    }
    Ok(Some(rows))
}

fn people_rows(people: &People) -> Vec<Value> {
    people
        .iter()
        .map(|(s_, m)| {
            obj([
                ("sample", s(s_)),
                ("sex", s(&m.sex)),
                ("father", opt(m.father.as_deref())),
                ("mother", opt(m.mother.as_deref())),
                ("partner", opt(m.partner.as_deref())),
                ("sequenced", Value::Bool(m.sequenced)),
            ])
        })
        .collect()
}

/// What the relationship check of the family's current run said.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
enum Check {
    /// No table of the check is here, nor a report it stands before.
    #[default]
    NotRun,
    /// What is here is from an earlier run, or from a version that did not
    /// say which run: neither a match nor a mismatch.
    Again,
    /// A pair or a member's sex disagrees with the pedigree.
    Refused,
    /// No pair disagrees, and `sex_check.tsv` is missing, empty or cannot be read.
    Unreadable,
    /// Nothing disagrees.
    Passed,
}

impl Check {
    fn word(self) -> &'static str {
        match self {
            Check::NotRun => "not_run",
            Check::Again => "again",
            Check::Refused => "refused",
            Check::Unreadable => "unreadable",
            Check::Passed => "passed",
        }
    }
}

/// The check's outcome and its rows, and which reports are the current
/// run's.
#[derive(Debug, Default)]
struct Verdict {
    check: Check,
    /// `relationships.tsv`; empty unless it is of one whole check of the current run.
    pairs: Vec<Row>,
    /// `sex_check.tsv`; the same.
    sex: Vec<Row>,
    report: bool,
    /// `family_report.md` is the current run's and says only that the check
    /// refused the family or was not made.
    no_result: bool,
    /// The `de_novo.tsv` and `trio_sites.tsv` that report names
    /// ([`run_mark::screen`]).
    screen: Option<String>,
    ibd_report: bool,
    /// The first of `sex_check.tsv` (missing beside the pairs too) and the
    /// two reports that cannot be read. Only what rests on it is left out of the page.
    unreadable: Option<&'static str>,
}

impl Verdict {
    fn of(d: &Path) -> Result<Verdict, Unreadable> {
        let here = |f: &str| file_state(d, f) == "here";
        let mark = if here("members.tsv") {
            Some(run_mark::of_members(d.join("members.tsv")).map_err(|e| Unreadable::of(&e))?)
        } else {
            None
        };
        let pairs = read_tsv(&d.join("relationships.tsv"))?;
        let sex = read_tsv(&d.join("sex_check.tsv"));
        // The check writes both tables, so pairs without a sex row are not a whole check.
        let no_sex = sex
            .as_ref()
            .map_or(true, |rows| rows.is_empty() && !pairs.is_empty());
        let mut unreadable = no_sex.then_some("sex_check.tsv");
        let mut marked = |f: &'static str| {
            if !here(f) {
                return None;
            }
            let Ok(text) = fs::read(d.join(f)) else {
                unreadable.get_or_insert(f);
                return None;
            };
            let text = String::from_utf8_lossy(&text).into_owned();
            (mark.is_some() && run_mark::of_report(&text) == mark.as_deref()).then_some(text)
        };
        let report = marked("family_report.md");
        let ibd_report = marked("ibd_report.md").is_some();
        let no_result = report.as_deref().is_some_and(run_mark::no_result);
        let mut v = Verdict {
            pairs,
            sex: sex.unwrap_or_default(),
            report: report.is_some() && !no_result,
            no_result,
            screen: report
                .as_deref()
                .and_then(run_mark::screen_of_report)
                .map(str::to_owned),
            ibd_report,
            unreadable,
            ..Verdict::default()
        };
        // The gate decides; the tables read here only say it in more words.
        let answer = gate::check(d).answer;
        if v.pairs.is_empty() && v.sex.is_empty() {
            if no_sex {
                v.check = Check::Unreadable;
                return Ok(v);
            }
            if ["family_report.md", "ibd_report.md", "de_novo.tsv"]
                .iter()
                .any(|f| here(f))
                || answer != Answer::NeverChecked
            {
                v.check = Check::Again;
            }
            return Ok(v);
        }
        let mut rows = v.pairs.iter().chain(&v.sex);
        let disagrees = rows.clone().any(|r| cell(r, "verdict") == Some("mismatch"));
        let of_run = mark.is_some_and(|m| rows.all(|r| cell(r, run_mark::COLUMN) == Some(&m)));
        // No pair, or a report that says the check gave no result: the tables alone are no match.
        let no_result = no_result || v.pairs.is_empty();
        v.check = match answer {
            Answer::Refused if of_run && disagrees => Check::Refused,
            _ if of_run && !disagrees && !no_result && no_sex => Check::Unreadable,
            Answer::Passed if of_run && !disagrees && !no_result => Check::Passed,
            _ => Check::Again,
        };
        if !v.whole() {
            v.pairs.clear();
            v.sex.clear();
        }
        Ok(v)
    }

    /// Whether it is of one whole check: a part of one proves nothing.
    fn whole(&self) -> bool {
        matches!(self.check, Check::Refused | Check::Passed)
    }

    /// Whether the family report's tables and maps are the current run's.
    fn results(&self) -> bool {
        self.check == Check::Passed && self.report
    }

    /// Whether the shared segments are the current run's.
    fn ibd(&self) -> bool {
        self.check == Check::Passed && self.ibd_report
    }

    /// Why no family result is shown.
    fn why(&self) -> &'static str {
        match self.check {
            Check::NotRun => "the family analysis (step 38) has not run",
            Check::Again => "the relationship check must be run again (step 38)",
            Check::Refused => "the relationship check refused this family (step 38)",
            Check::Unreadable => {
                "the relationship check is not complete: sex_check.tsv is missing or cannot be read (step 38)"
            }
            Check::Passed if self.unreadable.is_some() => {
                "a report of the family analysis cannot be read (step 38)"
            }
            Check::Passed => "the family analysis stopped after its check: run it again (step 38)",
        }
    }
}

/// What step 38's relationship check said, as state.json has it: `state`
/// ([`Check::word`]), `refused` when a pair or a
/// member's sex disagrees with the pedigree. `sex` holds the members
/// of `sex_check.tsv` whose sex disagrees or could not be checked (empty when
/// every one matches: no word here reads as an all-clear), null without one: older versions, whose check read only
/// the pairs or kept no word of the sexes. `unreadable` is there only when a
/// file of the check cannot be read, and names it.
fn check_outcome(verdict: &Verdict) -> Value {
    let sex = &verdict.sex;
    let rows = sex
        .iter()
        .filter(|r| cell(r, "verdict") != Some("ok"))
        .map(|r| keep(r, &SEX_KEYS))
        .collect();
    let mut out = obj([
        ("state", s(verdict.check.word())),
        ("refused", Value::Bool(verdict.check == Check::Refused)),
        (
            "sex",
            if sex.is_empty() {
                Value::Null
            } else {
                Value::Array(rows)
            },
        ),
    ]);
    if let Some(f) = verdict.unreadable {
        as_obj(&mut out).insert("unreadable".into(), s(f));
    }
    out
}

/// state.json's `plugins.family` on the family's page.
pub fn family_state(name: &str, d: &Path) -> Result<Value, Unreadable> {
    state_of(name, d, &Gate::around(d), &members_of(d))
}

fn state_of(
    name: &str,
    d: &Path,
    gate: &Gate,
    people: &Result<People, String>,
) -> Result<Value, Unreadable> {
    let people = match people {
        Ok(p) => p,
        // The reader's own words hold the folder's path and can hold a name.
        Err(_) => {
            return Ok(obj([
                ("kind", s("family")),
                (
                    "error",
                    s("the pedigree could not be read: og live family files FOLDER says why"),
                ),
            ]));
        }
    };
    let verdict = Verdict::of(d)?;
    let files = served(d, people, &verdict, gate);
    let opted_out = opted_out_members(d, people);
    let url = format!("/family/{name}/");
    let link = |f: &str| {
        if files.iter().any(|x| x == f) {
            Value::Str(format!("{url}{f}"))
        } else {
            Value::Null
        }
    };
    let children: Vec<Value> = people
        .iter()
        .filter(|(_, m)| m.father.is_some() || m.mother.is_some())
        .map(|(c, m)| {
            obj([
                ("child", s(c)),
                ("father", opt(m.father.as_deref())),
                ("mother", opt(m.mother.as_deref())),
                ("segments", link(&format!("{c}_segments.svg"))),
            ])
        })
        .collect();
    let rel = verdict
        .pairs
        .iter()
        .map(|r| {
            obj([
                ("a", opt(cell(r, "sample_a"))),
                ("b", opt(cell(r, "sample_b"))),
                ("declared", opt(cell(r, "declared"))),
                ("verdict", opt(cell(r, "verdict"))),
                ("reason", opt(cell(r, "reason"))),
            ])
        })
        .collect();
    let check = check_outcome(&verdict);
    let ibd = ibd_rows(d, &verdict)?
        .iter()
        .map(|r| {
            obj([
                ("a", opt(cell(r, "sample_a"))),
                ("b", opt(cell(r, "sample_b"))),
                ("declared", opt(cell(r, "declared"))),
                ("shared_cm", opt(cell(r, "shared_cm"))),
                ("degree", opt(cell(r, "degree"))),
            ])
        })
        .collect();
    let mut couples = Vec::new();
    for (a, b, base) in couple_names(people) {
        // the samples may be swapped, in this family or in another one of the two people: no screen is shown
        let held = held_couple(gate, &verdict, &a, &b);
        let table = if held.is_some() {
            None
        } else {
            couple_table(
                d,
                &a,
                &b,
                &base,
                opted_out.contains(&a) || opted_out.contains(&b),
            )?
        };
        let screened = held.is_none() && table.is_some();
        let rows = table.unwrap_or_default();
        let count = |w: &str| rows.iter().filter(|r| cell(r, "result") == Some(w)).count() as i128;
        let md = format!("{base}.md");
        // The relatedness somalier measured, and its degree at third degree or closer: related partners can
        // share a variant from a common ancestor that the screen does not count, so the page says so. Only a check
        // that passed gives it: with an unreadable sex check the samples may still be swapped.
        let measured = verdict
            .pairs
            .iter()
            .filter(|_| verdict.check == Check::Passed)
            .find(|r| {
                let pair = (cell(r, "sample_a"), cell(r, "sample_b"));
                pair == (Some(a.as_str()), Some(b.as_str()))
                    || pair == (Some(b.as_str()), Some(a.as_str()))
            })
            .filter(|r| cell(r, "verdict") != Some("not_checked"))
            .and_then(|r| cell(r, "relatedness"))
            .map(str::trim)
            .and_then(|t| {
                let x = pycompat::num::parse_float(t).ok()?;
                x.is_finite().then_some((t, x))
            });
        let degree = measured
            .map(|(_, x)| og_pedigree::degree(x))
            .filter(|d| *d != "unrelated");
        couples.push(obj([
            ("a", s(&a)),
            ("b", s(&b)),
            ("relatedness", opt(measured.map(|(t, _)| t))),
            ("related_degree", opt(degree)),
            ("report", link(&md)),
            ("table", link(&format!("{base}.tsv"))),
            ("screened", Value::Bool(screened)),
            ("held", Value::Bool(held.is_some())),
            ("held_text", held.map_or(Value::Null, Value::Str)),
            ("shared", Value::Int(count("shared"))),
            ("x_linked", Value::Int(count("x_linked"))),
            ("unresolved", Value::Int(count("unresolved"))),
        ]));
    }
    let plan = plan_rows(d, people)?
        .0
        .iter()
        .map(|r| {
            obj([
                ("analysis", opt(cell(r, "analysis"))),
                ("members", opt(cell(r, "members"))),
                ("decision", opt(cell(r, "decision"))),
                ("reason", opt(cell(r, "reason"))),
            ])
        })
        .collect();
    let reports = files
        .iter()
        .filter(|f| f.ends_with(".md"))
        .map(|f| obj([("name", s(f)), ("url", Value::Str(format!("{url}{f}")))]))
        .collect();
    Ok(obj([
        ("kind", s("family")),
        ("name", s(name)),
        ("pedigree", Value::Str(format!("{url}pedigree.svg"))),
        ("members", Value::Array(people_rows(people))),
        ("children", Value::Array(children)),
        ("relationships", Value::Array(rel)),
        ("check", check),
        ("ibd_pairs", Value::Array(ibd)),
        ("couples", Value::Array(couples)),
        ("plan", Value::Array(plan)),
        ("reports", Value::Array(reports)),
        ("files", Value::Array(files.iter().map(|f| s(f)).collect())),
    ]))
}

/// The sentence for a couple whose screen is held.
fn held_couple(gate: &Gate, verdict: &Verdict, a: &str, b: &str) -> Option<String> {
    let why = gate.couple(a, Some(b))?;
    let reason = match (verdict.check, why) {
        (Check::Refused, _) => {
            "not shown, because the relationship check refused this family (step 38)."
        }
        (Check::Passed | Check::NotRun, Why::Refused | Why::NotFinished) => {
            "not shown, because of the relationship check of another family folder (step 38)."
        }
        (_, Why::Left) => {
            "not shown, because this family's relationship check (step 38) does not include both of them."
        }
        _ => {
            "not shown: the family's relationship check (step 38) is not finished. If step 38 is running, \
             wait until it ends. If not, run it again."
        }
    };
    Some(format!("{a} and {b}: the carrier screen is {reason}"))
}

/// `ibd_pairs.tsv`; none unless it is the current run's.
fn ibd_rows(d: &Path, verdict: &Verdict) -> Result<Vec<Row>, Unreadable> {
    if verdict.ibd() {
        read_tsv(&d.join("ibd_pairs.tsv"))
    } else {
        Ok(Vec::new())
    }
}

/// The pedigree drawing's geometry as data, so the page draws each person
/// as a link.
pub fn layout_value(people: &People) -> Value {
    let l = layout::page_layout(people);
    obj([
        ("width", Value::Int(l.width.into())),
        ("height", Value::Int(l.height.into())),
        ("size", Value::Int(l.size.into())),
        (
            "people",
            Value::Array(
                l.people
                    .iter()
                    .map(|p| {
                        obj([
                            ("sample", s(&p.sample)),
                            ("x", Value::Float(p.x)),
                            ("y", Value::Float(p.y)),
                            ("gen", Value::Int(p.generation.into())),
                            ("sex", s(&p.sex)),
                            ("sequenced", Value::Bool(p.sequenced)),
                        ])
                    })
                    .collect(),
            ),
        ),
        (
            "lines",
            Value::Array(
                l.lines
                    .iter()
                    .map(|ln| Value::Array(ln.iter().map(|v| Value::Float(*v)).collect()))
                    .collect(),
            ),
        ),
    ])
}

/// Step 38 writes the verdict "ok" for a pair that matches its declared
/// relation. The page says that in words: no word on the page reads as an
/// all-clear (state.json keeps the file's own value).
pub fn verdict_words(v: &Value) -> Value {
    match v {
        Value::Str(x) if pycompat::text::lower(pycompat::text::strip(x, None)) == "ok" => {
            s("matches the declared relation")
        }
        _ => v.clone(),
    }
}

fn with_verdict_words(rows: &mut Value) {
    if let Value::Array(rows) = rows {
        for r in rows {
            let o = as_obj(r);
            let w = verdict_words(o.get("verdict").unwrap_or(&Value::Null));
            o.insert("verdict".into(), w);
        }
    }
}

/// family.json without what only the site knows (the member runs): the
/// state, the layout, the full pair rows and couple rows, each child's
/// stretches and the trio tables.
pub fn family_page(name: &str, d: &Path) -> Result<Value, Unreadable> {
    page_of(name, d, &Gate::around(d), &mut members_of)
}

/// How a page reads the people of a family's folder: [`members_of`].
pub(crate) type Reader<'a> = dyn FnMut(&Path) -> Result<People, String> + 'a;

/// [`family_page`] with the people as `read` gives them. They are read once
/// for all of the page, and again at its end: a page whose people changed
/// meanwhile is unreadable.
pub(crate) fn page_of(
    name: &str,
    d: &Path,
    gate: &Gate,
    read: &mut Reader<'_>,
) -> Result<Value, Unreadable> {
    let first = read(d);
    let st = state_of(name, d, gate, &first)?;
    let mut out = obj([
        ("state", st.clone()),
        ("layout", Value::Null),
        ("relationships", Value::Array(Vec::new())),
        ("ibd_pairs", Value::Array(Vec::new())),
        ("couples", Value::Object(IndexMap::new())),
        ("couple_note", s(og_render::notes::COUPLE_NOTE)),
        ("segments", Value::Object(IndexMap::new())),
        ("de_novo", Value::Array(Vec::new())),
        ("compound_het", Value::Array(Vec::new())),
        ("trio_files", Value::Object(IndexMap::new())),
        ("side_by_side", Value::Null),
    ]);
    let Ok(people) = first else {
        return Ok(out);
    };
    let opted_out = opted_out_members(d, &people);
    let o = as_obj(&mut out);
    o.insert("layout".into(), layout_value(&people));
    let verdict = Verdict::of(d)?;
    let rows =
        |rows: &[Row], keys: &[&str]| Value::Array(rows.iter().map(|r| keep(r, keys)).collect());
    o.insert("relationships".into(), rows(&verdict.pairs, &REL_KEYS));
    o.insert("ibd_pairs".into(), rows(&ibd_rows(d, &verdict)?, &IBD_KEYS));
    let mut couples = IndexMap::new();
    for (a, b, base) in couple_names(&people) {
        if gate.couple(&a, Some(&b)).is_some() {
            continue;
        }
        let mut rs = couple_table(
            d,
            &a,
            &b,
            &base,
            opted_out.contains(&a) || opted_out.contains(&b),
        )?
        .unwrap_or_default();
        rs.sort_by_key(|r| match cell(r, "result") {
            Some("shared") => 0,
            Some("x_linked") => 1,
            Some("unresolved") => 2,
            Some("one_partner") => 3,
            _ => 4,
        });
        couples.insert(
            format!("{a} {b}"),
            Value::Array(rs.iter().map(|r| keep(r, &COUPLE_KEYS)).collect()),
        );
    }
    o.insert("couples".into(), Value::Object(couples));
    for (k, v) in child_depth(d, &people, &verdict)? {
        o.insert(k, v);
    }
    o.insert(
        "chrom_lengths".into(),
        Value::Array(
            GRCH38
                .iter()
                .map(|(c, n)| Value::Array(vec![s(c), Value::Int((*n).into())]))
                .collect(),
        ),
    );
    let mut state = st;
    if let Some(r) = as_obj(&mut state).get_mut("relationships") {
        with_verdict_words(r);
    }
    o.insert("state".into(), state);
    if let Some(r) = o.get_mut("relationships") {
        with_verdict_words(r);
    }
    if read(d).map_err(Unreadable)? != people {
        return Err(Unreadable("the pedigree changed meanwhile".into()));
    }
    Ok(out)
}

/// `here`, `rejected` (a link out of the family folder: it is not read, and
/// the page never shows where it points) or `missing`.
pub fn file_state(d: &Path, f: &str) -> &'static str {
    let p = d.join(f);
    if fs::symlink_metadata(&p).is_err() {
        return "missing";
    }
    if !inside(&p, &absolute(d)) {
        return "rejected";
    }
    if is_file(&p) { "here" } else { "missing" }
}

/// Each child's stretches (step 38's `<child>_segments.tsv`) and the trio
/// tables, as the steps wrote them: the compound-het pairs in trans first.
/// None of them unless they are the current run's.
fn child_depth(
    d: &Path,
    people: &People,
    verdict: &Verdict,
) -> Result<Vec<(String, Value)>, Unreadable> {
    let table = |f: &str| {
        if verdict.results() {
            read_tsv(&d.join(f))
        } else {
            Ok(Vec::new())
        }
    };
    let mut segs = IndexMap::new();
    for (c, m) in people {
        if m.father.is_none() && m.mother.is_none() {
            continue;
        }
        let rows = table(&format!("{c}_segments.tsv"))?;
        if !rows.is_empty() {
            segs.insert(
                c.clone(),
                Value::Array(rows.iter().map(|r| keep(r, &SEGMENT_KEYS)).collect()),
            );
        }
    }
    let files: IndexMap<&str, &str> = TRIO_FILES
        .iter()
        .map(|f| match file_state(d, f) {
            "here" if !verdict.results() => (*f, "earlier"),
            state => (*f, state),
        })
        .collect();
    let mut comp = table("compound_het.tsv")?;
    let opted_out = opted_out_members(d, people);
    comp.retain(|row| {
        let from_opted_out = cell(row, "child").is_some_and(|child| {
            opted_out.contains(child)
                || people.get(child).is_some_and(|person| {
                    [person.father.as_deref(), person.mother.as_deref()]
                        .into_iter()
                        .flatten()
                        .any(|parent| opted_out.contains(parent))
                })
        });
        !from_opted_out || !cell(row, "gene").is_some_and(og_summary::secondary_findings::hides)
    });
    comp.sort_by_key(|r| match cell(r, "phase") {
        Some("in trans") => 0,
        Some("in cis") => 2,
        _ => 1,
    });
    let de_novo = table("de_novo.tsv")?;
    let status = trio_status(d, people, &files, verdict)?;
    Ok(vec![
        ("segments".into(), Value::Object(segs)),
        (
            "de_novo".into(),
            Value::Array(de_novo.iter().map(|r| keep(r, &DE_NOVO_KEYS)).collect()),
        ),
        (
            "compound_het".into(),
            Value::Array(comp.iter().map(|r| keep(r, &COMP_KEYS)).collect()),
        ),
        (
            "trio_files".into(),
            Value::Object(
                files
                    .iter()
                    .map(|(f, st)| ((*f).to_owned(), Value::Bool(*st == "here")))
                    .collect(),
            ),
        ),
        (
            "trio_file_state".into(),
            Value::Object(
                files
                    .iter()
                    .map(|(f, st)| ((*f).to_owned(), s(st)))
                    .collect(),
            ),
        ),
        ("trio_status".into(), status),
    ])
}

fn line(assessed: Option<bool>, why: String) -> Value {
    obj([
        ("assessed", assessed.map_or(Value::Null, Value::Bool)),
        ("why", Value::Str(why)),
    ])
}

/// Per child, whether step 38 assessed it for de novo candidates and
/// compound-het pairs, and why not. The rule is step 38's (`og family
/// report`): de novo candidates need both parents sequenced, compound-het
/// pairs a sequenced parent; a file that is not here, or is a link out of
/// the folder, means no child was assessed. A child whose de novo screen
/// compared no site (`trio_sites.tsv`) was not assessed either. That count
/// holds only for the `de_novo.tsv` of the same report; with another one the
/// page cannot tell.
fn trio_status(
    d: &Path,
    people: &People,
    files: &IndexMap<&str, &str>,
    verdict: &Verdict,
) -> Result<Value, Unreadable> {
    let mut plan: HashMap<Option<String>, Row> = HashMap::new();
    for r in plan_rows(d, people)?.0 {
        plan.insert(cell(&r, "analysis").map(str::to_owned), r);
    }
    let pl = |k: &str| plan.get(&Some(k.to_owned()));
    let filled = |r: Option<&Row>, k: &str| {
        r.and_then(|r| cell(r, k))
            .filter(|v| !v.is_empty())
            .map(str::to_owned)
    };
    let trio = pl("trio_phasing");
    let absent = |f: &str| {
        if files[f] == "rejected" {
            return format!(
                "{f} is a link out of the family folder, so this page does not read it"
            );
        }
        if files[f] == "earlier" {
            return verdict.why().to_owned();
        }
        let mut why = format!("{f} is not here");
        if let Some(dec) = filled(trio, "decision") {
            let reason = filled(trio, "reason")
                .map(|r| format!(" ({r})"))
                .unwrap_or_default();
            why.push_str(&format!(": trio phasing {dec}{reason}"));
        }
        why
    };
    let joint = pl("joint_call");
    let called: Option<HashSet<String>> = (joint.and_then(|r| cell(r, "decision")) == Some("runs"))
        .then(|| {
            joint
                .and_then(|r| cell(r, "members"))
                .unwrap_or("")
                .split(',')
                .map(str::to_owned)
                .collect()
        });
    let seq = |p: Option<&str>| {
        p.filter(|p| !p.is_empty())
            .and_then(|p| people.get(p).map(|m| (p, m)))
            .is_some_and(|(p, m)| m.sequenced && called.as_ref().is_none_or(|c| c.contains(p)))
    };
    let need = if called.is_none() {
        "sequenced"
    } else {
        "sequenced and in the joint call"
    };
    let not_called = |p: &str| {
        if people[p].sequenced {
            format!("{p} is not in the joint call (family_plan.tsv)")
        } else {
            format!("{p} is not sequenced")
        }
    };
    let gaps = |m: &layout::Person| {
        [
            ("father", m.father.as_deref()),
            ("mother", m.mother.as_deref()),
        ]
        .into_iter()
        .filter(|(_, p)| !seq(*p))
        .map(|(w, p)| match p {
            None => format!("no {w} is named"),
            Some(p) => format!("{p} (the {w}) is not"),
        })
        .collect::<Vec<_>>()
        .join("; ")
    };
    // the sites step 38's de novo screen compared, per child; none from a
    // step 38 older than the count
    let screened: HashMap<String, u64> = read_tsv(&d.join("trio_sites.tsv"))?
        .iter()
        .filter_map(|r| {
            let n = cell(r, "de_novo_sites")?.parse().ok()?;
            Some((cell(r, "child")?.to_owned(), n))
        })
        .collect();
    // Read after the count, so a report that starts meanwhile is seen here.
    let sites = file_state(d, "trio_sites.tsv");
    let one_report = match &verdict.screen {
        Some(named) => {
            files["de_novo.tsv"] == "here"
                && sites == "here"
                && run_mark::screen(d).map_err(|e| Unreadable::of(&e))? == *named
        }
        // a step 38 older than the count wrote none
        None => sites != "here",
    };
    let mut out = IndexMap::new();
    for (c, m) in people {
        if m.father.is_none() && m.mother.is_none() {
            continue;
        }
        let de_novo = if files["de_novo.tsv"] != "here" {
            line(Some(false), absent("de_novo.tsv"))
        } else if !seq(Some(c)) {
            line(Some(false), not_called(c))
        } else if seq(m.father.as_deref()) && seq(m.mother.as_deref()) && !one_report {
            line(
                None,
                "both parents are sequenced, but de_novo.tsv and the count of sites compared \
                 (trio_sites.tsv) are not shown to be of the same report: run step 38 again"
                    .into(),
            )
        } else if seq(m.father.as_deref()) && seq(m.mother.as_deref()) {
            match screened.get(c) {
                Some(0) => line(
                    Some(false),
                    "both parents are sequenced, but no eligible variant site of the child's could be \
                     screened (trio_sites.tsv)"
                        .into(),
                ),
                Some(n) => line(
                    Some(true),
                    format!("both parents are sequenced; {n} of the child's variants compared"),
                ),
                None => line(
                    None,
                    if sites == "here" {
                        "both parents are sequenced, but trio_sites.tsv has no valid site count for this child"
                    } else {
                        "both parents are sequenced; how many sites were compared is not recorded (no count in trio_sites.tsv)"
                    }
                    .into(),
                ),
            }
        } else {
            line(
                Some(false),
                format!("de novo candidates need both parents {need}: {}", gaps(m)),
            )
        };
        let comp = if files["compound_het.tsv"] != "here" {
            line(Some(false), absent("compound_het.tsv"))
        } else if !seq(Some(c)) {
            line(Some(false), not_called(c))
        } else if seq(m.father.as_deref()) || seq(m.mother.as_deref()) {
            line(
                Some(true),
                "a parent is sequenced; pairs come only from the child's clinical-filter candidates (step 23), so \
                 with none given no pair is listed"
                    .into(),
            )
        } else {
            line(
                Some(false),
                format!("compound-het pairs need a parent {need}"),
            )
        };
        out.insert(
            c.clone(),
            obj([("de_novo", de_novo), ("compound_het", comp)]),
        );
    }
    Ok(Value::Object(out))
}

/// Whether the clinical filter (step 23) wrote the child's candidates, the
/// only variants step 38 pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Given {
    /// There, and not newer than `compound_het.tsv`.
    Here,
    /// The run is here without them (a file linking out of the run counts
    /// as absent).
    Absent,
    /// Written after `compound_het.tsv`, so step 38 may not have had them.
    Newer,
}

/// [`Given`] of `sample`'s run folder `d`, read only inside `root`; `None`
/// when the run is not on this site, so the page cannot tell.
pub fn candidates_given(
    root: &Path,
    d: Option<&Path>,
    sample: &str,
    since: Option<SystemTime>,
) -> Option<Given> {
    let d = d?;
    let p = d.join("clinical").join(format!("{sample}_clinical.vcf.gz"));
    if !(is_file(&p) && inside(&p, d) && inside(&p, root)) {
        return Some(Given::Absent);
    }
    let newer = since.is_some_and(|t| {
        fs::metadata(&p)
            .and_then(|m| m.modified())
            .is_ok_and(|m| m > t)
    });
    Some(if newer { Given::Newer } else { Given::Here })
}

/// The trio status with each child's compound-het line told by its step 23
/// candidates. `assessed` is null where the page cannot tell.
pub fn with_candidates(status: &mut Value, given: &HashMap<String, Option<Given>>) {
    let Value::Object(status) = status else {
        return;
    };
    for (child, st) in status.iter_mut() {
        let st = as_obj(st);
        let assessed = st
            .get("compound_het")
            .and_then(|c| get(c, "assessed").ok().flatten())
            .is_some_and(truthy);
        if !assessed {
            continue;
        }
        let new = match given.get(child).copied().flatten() {
            Some(Given::Here) => line(
                Some(true),
                "a parent is sequenced and the child's clinical-filter candidates (step 23) are here; pairs come \
                 only from them"
                    .into(),
            ),
            Some(Given::Absent) => line(
                Some(false),
                format!(
                    "the clinical filter (step 23) wrote no candidates for {child} (clinical/{child}_clinical.vcf.gz), \
                     so step 38 had no variant to pair"
                ),
            ),
            Some(Given::Newer) => line(
                None,
                format!(
                    "{child}'s clinical-filter candidates (step 23) are newer than compound_het.tsv, so step 38 may \
                     not have paired them"
                ),
            ),
            None => line(
                None,
                format!(
                    "pairs come only from the child's clinical-filter candidates (step 23), and {child}'s run is not \
                     on this site to tell whether step 23 wrote them"
                ),
            ),
        };
        st.insert("compound_het".into(), new);
    }
}

/// Which results of the families under `root` their relationship check holds.
pub fn refused_families(root: &Path) -> Gate {
    Gate::read(root)
}

/// Takes the results of the families that `gate` holds out of the summary of
/// the sample folder `dir`, which can be older than the check. The section says why, and so
/// does `not_assessed` ([`og_summary::collect::family_hold`]).
pub fn hold_refused(gate: &Gate, dir: &Path, summary: &mut Value) {
    og_summary::collect::family_hold::hold_steady(gate.clone(), dir, summary);
}

/// A member run's summary.json, or `None`: none yet, unreadable, not an
/// object, or a link out of the run folder or out of `root`.
pub fn member_summary(root: &Path, d: Option<&Path>) -> Option<Value> {
    let d = d?;
    let p = d.join("summary.json");
    if !is_file(&p) || !inside(&p, d) || !inside(&p, root) {
        return None;
    }
    let mut text = String::new();
    fs::File::open(&p).ok()?.read_to_string(&mut text).ok()?;
    match loads(&text) {
        Ok(mut v @ Value::Object(_))
            if crate::state::secondary_findings_enabled(d)
                || og_summary::secondary_findings::filtered(&v) =>
        {
            hold_saved(&mut v);
            Some(v)
        }
        _ => None,
    }
}

// --- the members side by side -----------------------------------------------------------

/// A summary of a shape the report never writes: that member's column says
/// so, and only that column.
#[derive(Debug)]
struct Malformed;

type Got<T> = Result<T, Malformed>;

fn empty_obj() -> &'static Value {
    static E: std::sync::OnceLock<Value> = std::sync::OnceLock::new();
    E.get_or_init(|| Value::Object(IndexMap::new()))
}

/// `d.get(k)`, `None` for a missing key; a `d` that is not an object is
/// malformed.
fn at<'a>(d: &'a Value, k: &str) -> Got<&'a Value> {
    static NULL: Value = Value::Null;
    Ok(get(d, k).map_err(|_| Malformed)?.unwrap_or(&NULL))
}

/// `v or {}`.
fn or_obj(v: &Value) -> &Value {
    if truthy(v) { v } else { empty_obj() }
}

/// What `for x in v or []` walks: a list's items, a string's characters, an
/// object's keys; anything else that is true cannot be walked.
fn walk(v: &Value) -> Got<Vec<Value>> {
    if !truthy(v) {
        return Ok(Vec::new());
    }
    match v {
        Value::Array(a) => Ok(a.clone()),
        Value::Str(x) => Ok(x.chars().map(|c| Value::Str(c.to_string())).collect()),
        Value::Object(o) => Ok(o.keys().map(|k| s(k)).collect()),
        _ => Err(Malformed),
    }
}

fn text(v: &Value) -> Got<String> {
    py_str(v).map_err(|_| Malformed)
}

/// A section's data while it is complete or stale (`{}` when it has none),
/// else `None`.
fn section(summary: &Value, key: &str) -> Got<Option<Value>> {
    let sec = or_obj(at(or_obj(at(summary, "sections")?), key)?);
    let state = at(sec, "state")?;
    let data = at(sec, "data")?;
    Ok(matches!(state, Value::Str(x) if x == "ok" || x == "stale").then(|| or_obj(data).clone()))
}

fn stale(summary: &Value, key: &str) -> Got<bool> {
    let sec = or_obj(at(or_obj(at(summary, "sections")?), key)?);
    Ok(matches!(at(sec, "state")?, Value::Str(x) if x == "stale"))
}

/// What a cell says when a section it reads is current and one of that
/// section's files is not.
fn older(summary: &Value, keys: &[&str]) -> Got<&'static str> {
    for key in keys {
        let sec = or_obj(at(or_obj(at(summary, "sections")?), key)?);
        if truthy(at(sec, "older_files")?) {
            return Ok(" (in part from an earlier run)");
        }
    }
    Ok("")
}

/// The section the Y haplogroup comes from, with its key: the placement on
/// the pinned tree when there is one, else Yleaf's call.
fn y_section(summary: &Value) -> Got<Option<(&'static str, Value)>> {
    if let Some(tree) = section(summary, "y_tree")?
        && truthy(&tree)
    {
        return Ok(Some(("y_tree", tree)));
    }
    Ok(section(summary, "y_haplogroup")?.map(|y| ("y_haplogroup", y)))
}

/// Whether the member's haplogroup in the row `label` was called. It reads
/// the summary's own value: the cell can add to it that a file is from an
/// earlier run, and a no-call with that text looks like a haplogroup.
fn haplogroup_is_called(summary: &Value, label: &str) -> Got<bool> {
    let sec = match label {
        "Mitochondrial" => section(summary, "haplogroup")?,
        "Y chromosome" => y_section(summary)?.map(|(_, y)| y),
        _ => None,
    };
    Ok(match &sec {
        Some(sec) => {
            matches!(at(sec, "haplogroup")?, Value::Str(h) if og_summary::collect::group_c::haplogroup_called(h))
        }
        None => false,
    })
}

/// One cell of the side-by-side table: group, label, value, stale.
type Cell = (String, Value, Value, bool);

/// The cells of one member's summary.json, as its report prints them;
/// nothing computed. A CPIC gene pypgx called differently carries pypgx's
/// call, and "not confirmed" unless both phenotypes are normal without a
/// copy-number change. A value is stale when its section is older than its
/// input (state `stale`).
fn side_values(summary: Option<&Value>) -> Got<Vec<Cell>> {
    let summary = summary.map_or(empty_obj(), or_obj);
    let mut out: Vec<Cell> = Vec::new();
    let c = or_obj(at(summary, "cyp2d6")?);
    let calls_v = or_obj(at(c, "calls")?);
    let Value::Object(calls_o) = calls_v else {
        return Err(Malformed);
    };
    let mut calls = Vec::new();
    for (k, v) in calls_o {
        if truthy(v) {
            calls.push(format!("{k} {}", text(v)?));
        }
    }
    let calls = calls.join(", ");
    if !calls.is_empty() {
        let agree = at(c, "agree")?;
        let words = if truthy(agree) {
            " (callers agree)"
        } else if *agree == Value::Bool(false) {
            " (callers differ)"
        } else {
            ""
        };
        // summary.json's cyp2d6 block reads pypgx and Cyrius only when complete; its PharmCAT call is cpic's
        let old = truthy(at(calls_v, "PharmCAT")?) && stale(summary, "cpic")?;
        out.push((
            "Medicines".into(),
            s("CYP2D6 (callers)"),
            Value::Str(calls + words + older(summary, &["cpic", "pypgx", "cyrius"])?),
            old,
        ));
    }
    // The genes PharmCAT and pypgx (step 32) both called with different
    // diplotypes: PharmCAT's call of one is not confirmed, unless both
    // phenotypes are normal.
    let conflicts = og_summary::pgx_disagreement::disagreements(summary);
    let cpic = section(summary, "cpic")?;
    for g in walk(at(cpic.as_ref().map_or(empty_obj(), or_obj), "genes")?)? {
        let ph = at(&g, "phenotype")?;
        let dip = at(&g, "diplotype")?;
        let dip = if truthy(dip) { text(dip)? } else { ".".into() };
        let ph = if truthy(ph) {
            format!(" \"{}\"", text(ph)?)
        } else {
            String::new()
        };
        // A call step 27 marked as array data or of unknown source says so.
        let review = og_render::sections::pgx::cpic_gene_review(&g)
            .map_or_else(String::new, |r| format!(" [{r}]"));
        let label = at(&g, "gene")?.clone();
        let name = text(&label)?;
        let other_call = match conflicts.iter().find(|d| d.gene == name) {
            None => String::new(),
            Some(d) => match &d.pypgx {
                Some(pg) if d.both_normal => format!(" (pypgx {pg})"),
                Some(pg) => format!(" (pypgx {pg}: not confirmed)"),
                None => " (not confirmed: step 27 compared an earlier pypgx call, which differed; run step 27 again)".to_owned(),
            },
        };
        out.push((
            "Medicines".into(),
            label,
            Value::Str(dip + &ph + &review + &other_call + older(summary, &["cpic"])?),
            stale(summary, "cpic")?,
        ));
    }
    let hla = section(summary, "hla")?;
    for l in walk(at(hla.as_ref().map_or(empty_obj(), or_obj), "loci")?)? {
        let alleles = at(&l, "alleles")?;
        let mut names = Vec::new();
        for a in walk(alleles)? {
            match a {
                Value::Str(x) => names.push(x),
                _ => return Err(Malformed),
            }
        }
        // The report's own text for a locus: each allele with its T1K
        // quality, "no confident call" for a quality-0 locus with many tied
        // candidates, the low-confidence and conflicting-rows marks, and
        // the HLA-HFE label. A bare allele list read as typed.
        let conflicting = truthy(at(&l, "conflicting_t1k_rows")?);
        let value = if names.is_empty() && !conflicting {
            s("not typed")
        } else {
            Value::Str(
                og_render::sections::hla::hla_text(&l).map_err(|_| Malformed)?
                    + older(summary, &["hla"])?,
            )
        };
        out.push((
            "HLA".into(),
            at(&l, "gene")?.clone(),
            value,
            stale(summary, "hla")?,
        ));
    }
    let dot = s(".");
    let or_dot = |v: &Value| if truthy(v) { v.clone() } else { dot.clone() };
    if let Some(mt) = section(summary, "haplogroup")? {
        out.push((
            "Haplogroups".into(),
            s("Mitochondrial"),
            Value::Str(text(&or_dot(at(&mt, "haplogroup")?))? + older(summary, &["haplogroup"])?),
            stale(summary, "haplogroup")?,
        ));
    }
    if let Some((ykey, y)) = y_section(summary)? {
        out.push((
            "Haplogroups".into(),
            s("Y chromosome"),
            Value::Str(text(&or_dot(at(&y, "haplogroup")?))? + older(summary, &[ykey])?),
            stale(summary, ykey)?,
        ));
    }
    if let Some(bt) = section(summary, "bloodtype")? {
        let old = stale(summary, "bloodtype")?;
        let mut systems = Vec::new();
        for x in walk(at(&bt, "systems")?)? {
            if truthy(at(&x, "system")?) {
                systems.push(x);
            }
        }
        // {system: phenotype}, a later row of one system winning
        let mut by: Vec<(Value, Value)> = Vec::new();
        for x in &systems {
            let k = at(x, "system")?.clone();
            if matches!(k, Value::Array(_) | Value::Object(_)) {
                return Err(Malformed);
            }
            let v = or_dot(at(x, "phenotype")?);
            match by.iter_mut().find(|(o, _)| same_key(o, &k)) {
                Some(e) => e.1 = v,
                None => by.push((k, v)),
            }
        }
        let look = |name: &str| {
            by.iter()
                .find(|(k, _)| same_key(k, &s(name)))
                .map_or(dot.clone(), |e| e.1.clone())
        };
        // A low or medium call says so in its cell, as the step's own table
        // does: the side-by-side view has no confidence column.
        let qualify = |v: Value, k: &Value| -> Got<Value> {
            let mut conf = None;
            for x in &systems {
                if same_key(at(x, "system")?, k) {
                    conf = Some(at(x, "confidence")?.clone());
                }
            }
            Ok(match (&v, conf) {
                (Value::Str(p), Some(Value::Str(c))) if c == "low" || c == "medium" => {
                    s(&format!("{p} ({c} confidence)"))
                }
                _ => v,
            })
        };
        let named = |k: &str, name: &str| -> Got<Value> {
            let v = at(&bt, k)?;
            qualify(if truthy(v) { v.clone() } else { look(name) }, &s(name))
        };
        out.push(("Blood groups".into(), s("ABO"), named("abo", "ABO")?, old));
        out.push(("Blood groups".into(), s("RhD"), named("rhd", "RhD")?, old));
        // every other system step 41 typed, in its order (Kell, Duffy, Kidd, MNS...)
        for x in &systems {
            let k = at(x, "system")?;
            if !matches!(k, Value::Str(v) if v == "ABO" || v == "RhD") {
                let v = by
                    .iter()
                    .find(|(o, _)| same_key(o, k))
                    .map_or(dot.clone(), |e| e.1.clone());
                out.push(("Blood groups".into(), k.clone(), qualify(v, k)?, old));
            }
        }
    }
    Ok(out)
}

/// Whether two labels are the same key, as Python compares them: numbers
/// by value (`True` is 1), strings by text.
fn same_key(a: &Value, b: &Value) -> bool {
    let num = |v: &Value| match v {
        Value::Bool(x) => Some(f64::from(u8::from(*x))),
        Value::Int(i) => Some(*i as f64),
        Value::Float(x) => Some(*x),
        _ => None,
    };
    match (a, b) {
        (Value::Null, Value::Null) => true,
        (Value::Str(x), Value::Str(y)) => x == y,
        _ => matches!((num(a), num(b)), (Some(x), Some(y)) if x == y),
    }
}

/// Step 41's own order of the blood group systems (`og bloodtype systems`).
pub fn step41_order() -> Vec<String> {
    og_bloodtype::rules::SYSTEMS
        .iter()
        .map(|(name, _)| name.clone())
        .collect()
}

/// The members' results in one table: `{members, rows: [{group, label,
/// values, stale}]}`, plus `caveat`, the blood group report note, when a
/// row is a blood group. A haplogroup row also has `note`, the report's
/// note, and `called`, per member. A member with no summary.json yet says so in its
/// column; a row a member's summary does not have is `.`. `stale` holds,
/// per member, whether that value comes from a section older than its
/// input. A summary whose fields are not of the shape the report writes
/// costs its own column only: it says so there, and the page still draws.
pub fn side_by_side(names: &[String], summaries: &HashMap<String, Option<Value>>) -> Value {
    side_by_side_in(names, summaries, &step41_order())
}

/// [`side_by_side`] with the blood group systems in `step41`'s order.
pub fn side_by_side_in(
    names: &[String],
    summaries: &HashMap<String, Option<Value>>,
    step41: &[String],
) -> Value {
    let mut per: HashMap<&str, Vec<Cell>> = HashMap::new();
    let mut bad: HashSet<&str> = HashSet::new();
    for n in names {
        let sum = summaries.get(n).and_then(Option::as_ref);
        match side_values(sum) {
            // a label that is a list or an object cannot key the table's rows
            Ok(got)
                if !got
                    .iter()
                    .any(|c| matches!(c.1, Value::Array(_) | Value::Object(_))) =>
            {
                per.insert(n, got);
            }
            _ => {
                per.insert(n, Vec::new());
                bad.insert(n);
            }
        }
    }
    let same = |a: &(String, Value), g: &str, l: &Value| a.0 == g && same_key(&a.1, l);
    // Each member's rows keep their own order (step 41's for the blood groups): a row first seen in a later
    // member goes right after the row before it in that member's list, not at the end.
    let mut keys: Vec<(String, Value)> = Vec::new();
    for n in names {
        let mut prev: Option<(String, Value)> = None;
        for (g, label, _, _) in &per[n.as_str()] {
            if !keys.iter().any(|k| same(k, g, label)) {
                let at = match &prev {
                    Some(p) => keys
                        .iter()
                        .position(|k| same(k, &p.0, &p.1))
                        .map_or(keys.len(), |i| i + 1),
                    None => keys.len(),
                };
                keys.insert(at, (g.clone(), label.clone()));
            }
            prev = Some((g.clone(), label.clone()));
        }
    }
    let rank41 = |l: &Value| match l {
        Value::Str(x) => step41.iter().position(|s_| s_ == x).unwrap_or(step41.len()),
        _ => step41.len(),
    };
    let mut ranked: Vec<(usize, usize, usize, (String, Value))> = keys
        .into_iter()
        .enumerate()
        .map(|(i, k)| {
            let g = GROUPS.iter().position(|x| *x == k.0).unwrap_or(9);
            let b = if k.0 == "Blood groups" {
                rank41(&k.1)
            } else {
                0
            };
            (g, b, i, k)
        })
        .collect();
    ranked.sort_by_key(|r| (r.0, r.1, r.2));
    let blood = ranked.iter().any(|r| r.3.0 == "Blood groups");
    let rows: Vec<Value> = ranked
        .into_iter()
        .map(|(_, _, _, (g, label))| {
            let mut values = Vec::new();
            let mut stale = Vec::new();
            let mut called = Vec::new();
            for n in names {
                let (v, st) = if bad.contains(n.as_str()) {
                    (s("summary not readable"), false)
                } else if summaries.get(n).and_then(Option::as_ref).is_none() {
                    (s("no summary yet"), false)
                } else {
                    match per[n.as_str()]
                        .iter()
                        .find(|c| c.0 == g && same_key(&c.1, &label))
                    {
                        Some(c) => (c.2.clone(), c.3),
                        None => (s("."), false),
                    }
                };
                // A summary the table could not read names no haplogroup.
                called.push(Value::Bool(
                    !bad.contains(n.as_str())
                        && matches!(&label, Value::Str(l) if g == "Haplogroups"
                            && summaries
                                .get(n)
                                .and_then(Option::as_ref)
                                .is_some_and(|m| haplogroup_is_called(m, l).unwrap_or(false))),
                ));
                values.push(v);
                stale.push(Value::Bool(st));
            }
            // A haplogroup row says which members have a called haplogroup, and carries the report's note when one
            // has: the page prints it when one of those is open.
            let note = match (g.as_str(), &label) {
                ("Haplogroups", Value::Str(l)) if l == "Mitochondrial" => {
                    Some(og_render::notes::MT_HAPLOGROUP_NOTE)
                }
                ("Haplogroups", Value::Str(l)) if l == "Y chromosome" => {
                    Some(og_render::notes::Y_HAPLOGROUP_NOTE)
                }
                _ => None,
            };
            let mut row = obj([
                ("group", Value::Str(g)),
                ("label", label),
                ("values", Value::Array(values)),
                ("stale", Value::Array(stale)),
            ]);
            if let (Some(n), Value::Object(o)) = (note, &mut row) {
                if called.contains(&Value::Bool(true)) {
                    o.insert("note".into(), s(n));
                }
                o.insert("called".into(), Value::Array(called));
            }
            row
        })
        .collect();
    let mut table = obj([
        (
            "members",
            Value::Array(names.iter().map(|n| s(n)).collect()),
        ),
        ("rows", Value::Array(rows)),
    ]);
    // The predicted groups are not for transfusion, transplant or pregnancy
    // decisions: the table says so as the reports do.
    if blood && let Value::Object(m) = &mut table {
        m.insert("caveat".into(), s(og_render::notes::BLOODTYPE_NOTE));
    }
    table
}

// --- with what the site knows -----------------------------------------------------------

/// A run folder by member name, from the input's `candidates` or
/// `summaries`; a member left out (or null) has no run on this site.
fn dirs(input: &Value, key: &str) -> Option<HashMap<String, Option<PathBuf>>> {
    let Value::Object(m) = get(input, key).ok().flatten()? else {
        return None;
    };
    Some(
        m.iter()
            .map(|(k, v)| {
                (
                    k.clone(),
                    if let Value::Str(d) = v {
                        Some(PathBuf::from(d))
                    } else {
                        None
                    },
                )
            })
            .collect(),
    )
}

/// family.json as the site serves it: the [`family_page`] `out`, then the member runs
/// of `input` (`runs`, copied as they are), each child's compound-het line
/// told by its run's step 23 candidates (`candidates`), and the members
/// side by side from each sequenced member's summary.json (`summaries`).
/// A run folder is read only inside `root`.
pub fn site_page(mut out: Value, d: &Path, root: &Path, input: &Value) -> Value {
    let root = realpath(root);
    let o = as_obj(&mut out);
    if let Some(runs) = get(input, "runs").ok().flatten() {
        o.insert("runs".into(), runs.clone());
    }
    if let Some(given_dirs) = dirs(input, "candidates") {
        let comp = d.join("compound_het.tsv");
        let since = if is_file(&comp) {
            fs::metadata(&comp).and_then(|m| m.modified()).ok()
        } else {
            None
        };
        let mut given = HashMap::new();
        if let Some(Value::Object(st)) = o.get("trio_status") {
            for c in st.keys() {
                let dir = given_dirs.get(c).cloned().flatten();
                given.insert(
                    c.clone(),
                    dir.and_then(|dir| candidates_given(&root, Some(&dir), c, since)),
                );
            }
        }
        if let Some(st) = o.get_mut("trio_status") {
            with_candidates(st, &given);
        }
    }
    if let Some(sum_dirs) = dirs(input, "summaries") {
        let members = o
            .get("state")
            .and_then(|st| get(st, "members").ok().flatten());
        let seq: Vec<String> = match members {
            Some(Value::Array(ms)) => ms
                .iter()
                .filter(|m| get(m, "sequenced").ok().flatten().is_some_and(truthy))
                .filter_map(|m| match get(m, "sample").ok().flatten() {
                    Some(Value::Str(x)) => Some(x.clone()),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        };
        let sums: HashMap<String, Option<Value>> = seq
            .iter()
            .map(|n| {
                let dir = sum_dirs.get(n).cloned().flatten();
                (
                    n.clone(),
                    dir.and_then(|dir| member_summary(&root, Some(&dir))),
                )
            })
            .collect();
        o.insert(
            "side_by_side".into(),
            if seq.is_empty() {
                Value::Null
            } else {
                side_by_side(&seq, &sums)
            },
        );
    }
    out
}

/// The members in the state of the [`family_page`] `page`, as [`Families`]
/// lists them; none while its pedigree cannot be read.
pub(crate) fn page_members(page: &Value) -> Vec<Value> {
    let state = get(page, "state").ok().flatten();
    match state.and_then(|st| get(st, "members").ok().flatten()) {
        Some(Value::Array(members)) => members.clone(),
        _ => Vec::new(),
    }
}

/// Each family folder under `root` as /runs.json lists it, without those that
/// cannot be listed or entered. `members` is [] while the pedigree cannot be
/// read; `unreadable` while family.json cannot be built from the folder.
pub fn families(root: &Path) -> Vec<Value> {
    known_families(root).open
}

/// The families under a results folder.
pub struct Families {
    /// Those a page may name ([`families`]).
    pub open: Vec<Value>,
    /// A folder that cannot be listed or entered can be a family's too. It
    /// counts for who is a child, and no page may name it. Its members are []
    /// unless its files can be read all the same.
    pub closed: Vec<Value>,
    /// Every folder that can be listed and entered, by name: the runs are
    /// looked for in these, so that one walk says who is there.
    pub folders: Vec<(String, PathBuf)>,
    /// Whether the results folder was listed to its end. If not, nothing is
    /// known of any name that is not in `folders`.
    pub whole: bool,
}

impl Families {
    /// Whether the pages of `sample` treat it as a child ([`child_of`]).
    ///
    /// [`child_of`]: crate::runs::child_of
    pub fn child(&self, sample: &str) -> bool {
        crate::runs::child_of(self.open.iter().chain(&self.closed), sample)
    }

    /// Whether `name` is that of a closed folder, or can be.
    pub fn hides(&self, name: &str) -> bool {
        let named = |f: &Value| matches!(get(f, "name"), Ok(Some(Value::Str(n))) if n == name);
        self.closed.iter().any(named)
            || (!self.whole && !self.folders.iter().any(|(n, _)| n == name))
    }

    /// The members of the family `name`, when a page may name it.
    pub fn members(&self, name: &str) -> Option<&[Value]> {
        let named = |f: &&Value| matches!(get(f, "name"), Ok(Some(Value::Str(n))) if n == name);
        match get(self.open.iter().find(named)?, "members") {
            Ok(Some(Value::Array(members))) => Some(members),
            _ => None,
        }
    }
}

/// Every family folder under `root`, from one walk.
pub fn known_families(root: &Path) -> Families {
    families_in(root, Folders::of(root))
}

fn families_in(root: &Path, folders: Folders) -> Families {
    let gate = Gate::read(root);
    let whole = !folders.closed.iter().any(|d| d == root);
    let closed = folders
        .closed
        .iter()
        .map(|d| {
            // A family that was not seen can hold anyone, whatever a file of the results folder itself lists.
            let (name, people) = if d == root {
                (String::new(), Vec::new())
            } else {
                let people = members_of(d).map(|p| people_rows(&p));
                (folder_name(d), people.unwrap_or_default())
            };
            obj([
                ("name", Value::Str(name)),
                ("members", Value::Array(people)),
                ("unreadable", Value::Bool(true)),
            ])
        })
        .collect();
    let open = families_of(folders.open.clone(), root)
        .into_iter()
        .map(|(n, d)| {
            let page = page_of(&n, &d, &gate, &mut members_of);
            let people = match &page {
                Ok(page) => page_members(page),
                Err(_) => members_of(&d).map(|p| people_rows(&p)).unwrap_or_default(),
            };
            let readable = page.is_ok() && !people.is_empty() && fs::read_dir(&d).is_ok();
            obj([
                ("name", s(&n)),
                ("dir", Value::Str(d.to_string_lossy().into_owned())),
                ("kind", s("family")),
                ("members", Value::Array(people)),
                ("unreadable", Value::Bool(!readable)),
            ])
        })
        .collect();
    Families {
        open,
        closed,
        folders: folders.open,
        whole,
    }
}

// --- the command line -------------------------------------------------------------------

struct Args {
    pos: Vec<String>,
    opts: HashMap<String, String>,
}

fn parse(args: &[String], known: &[&str]) -> Result<Args, String> {
    let mut a = Args {
        pos: Vec::new(),
        opts: HashMap::new(),
    };
    let mut it = args.iter();
    while let Some(x) = it.next() {
        if let Some(name) = x.strip_prefix("--") {
            if !known.contains(&name) {
                return Err(format!("unknown option --{name}"));
            }
            let v = it.next().ok_or_else(|| format!("--{name} needs a value"))?;
            a.opts.insert(name.to_owned(), v.clone());
        } else {
            a.pos.push(x.clone());
        }
    }
    Ok(a)
}

fn json_line(v: &Value) -> String {
    dumps(v, &Dump::default()).unwrap_or_else(|_| "null".into()) + "\n"
}

fn folder_name(d: &Path) -> String {
    absolute(d)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// `og live family ARGS`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let Some(verb) = args.first() else {
        let _ = write!(err, "{USAGE}");
        return 2;
    };
    let known: &[&str] = match verb.as_str() {
        "state" => &["name"],
        "page" => &["name", "root", "input"],
        "families" => &[],
        "svg" => &["title"],
        "files" => &[],
        "-h" | "--help" => {
            let _ = write!(out, "{USAGE}");
            return 0;
        }
        other => {
            let _ = writeln!(err, "{USAGE}og live family: unknown verb '{other}'");
            return 2;
        }
    };
    let a = match parse(&args[1..], known) {
        Ok(a) if a.pos.len() == 1 => a,
        Ok(_) => {
            let _ = writeln!(err, "{USAGE}og live family {verb}: one folder, please");
            return 2;
        }
        Err(e) => {
            let _ = writeln!(err, "{USAGE}og live family {verb}: {e}");
            return 2;
        }
    };
    let d = PathBuf::from(&a.pos[0]);
    let name = a
        .opts
        .get("name")
        .cloned()
        .unwrap_or_else(|| folder_name(&d));
    let answer = match verb.as_str() {
        "state" => family_state(&name, &d).map(|v| json_line(&v)),
        "families" => Ok(json_line(&Value::Array(families(&d)))),
        "files" => match members_of(&d) {
            Ok(p) => Ok(json_line(&Value::Array(
                served_files(&d, &p).iter().map(|f| s(f)).collect(),
            ))),
            Err(e) => {
                let _ = writeln!(err, "ERROR: {e}");
                return 2;
            }
        },
        "svg" => {
            let title = a
                .opts
                .get("title")
                .cloned()
                .unwrap_or_else(|| folder_name(&d));
            match members_of(&d).and_then(|p| layout::draw(&p, &title)) {
                Ok(svg) => Ok(svg),
                Err(e) => {
                    let _ = writeln!(err, "ERROR: {e}");
                    return 2;
                }
            }
        }
        _ => {
            let input = match a.opts.get("input").map(String::as_str) {
                None => Value::Object(IndexMap::new()),
                Some(f) => {
                    let mut text = String::new();
                    let read = if f == "-" {
                        io::stdin().read_to_string(&mut text)
                    } else {
                        fs::File::open(f).and_then(|mut h| h.read_to_string(&mut text))
                    };
                    match read
                        .map_err(|e| e.to_string())
                        .and_then(|_| loads(&text).map_err(|e| e.to_string()))
                    {
                        Ok(v @ Value::Object(_)) => v,
                        Ok(_) | Err(_) => {
                            let _ =
                                writeln!(err, "og live family page: --input is not a JSON object");
                            return 2;
                        }
                    }
                }
            };
            let root = a.opts.get("root").map_or_else(
                || d.parent().map(Path::to_path_buf).unwrap_or_default(),
                PathBuf::from,
            );
            family_page(&name, &d).map(|page| json_line(&site_page(page, &d, &root, &input)))
        }
    };
    match answer {
        Ok(text) => match out.write_all(text.as_bytes()) {
            Ok(()) => 0,
            Err(e) => {
                let _ = writeln!(err, "og live family: cannot write: {e}");
                1
            }
        },
        Err(Unreadable(kind)) => {
            let _ = writeln!(
                err,
                "og live family: a file of the family cannot be read ({kind})"
            );
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert!(valid_name("family_a") && valid_name("A.b-1"));
        assert!(!valid_name("") && !valid_name(".x") && !valid_name("-x") && !valid_name("a b"));
    }

    /// The walk over the results folder stops before the family of `kid`, and a
    /// pedigree beside the folders lists somebody else: it says nothing of `kid`.
    #[test]
    fn a_walk_that_stops_early_keeps_everyone_closed() {
        let root = std::env::temp_dir().join(format!("og-part-walk-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(root.join("kid/nextflow")).unwrap();
        fs::create_dir_all(root.join("fam")).unwrap();
        let rows = "sample\tfather\nkid\tdad\ndad\t.\n";
        fs::write(root.join("fam/pedigree.tsv"), rows).unwrap();
        fs::write(root.join("pedigree.tsv"), "sample\tsex\nadult\tmale\n").unwrap();
        assert!(members_of(&root).unwrap().contains_key("adult"));
        let part = |closed| Folders {
            open: vec![("kid".to_owned(), root.join("kid"))],
            closed,
        };
        let known = ["fam".to_owned()];
        let look = |f: &Families| {
            let runs = crate::runs::list(&root, &known, f);
            let runs: Vec<String> = runs.into_keys().collect();
            (f.child("kid"), f.child("adult"), f.hides("fam"), runs)
        };
        let names = |n: &[&str]| n.iter().map(|n| (*n).to_owned()).collect::<Vec<_>>();
        let stopped = families_in(&root, part(vec![root.clone()]));
        assert_eq!(look(&stopped), (true, true, true, names(&["kid"])));
        // Controls: a walk to the end with the family, and one without it.
        let whole = known_families(&root);
        assert_eq!(look(&whole), (true, false, false, names(&["fam", "kid"])));
        let alone = families_in(&root, part(Vec::new()));
        assert_eq!(look(&alone), (false, false, false, names(&["fam", "kid"])));
        fs::remove_dir_all(&root).unwrap();
    }

    /// All four people of `couple_A_B_C` are in the family that passed. The file
    /// is of A and B_C when the list is made, and of A_B and C, whom another
    /// family holds, when it is read.
    #[test]
    fn a_couple_file_is_sent_only_when_its_own_bytes_are_of_that_couple() {
        let root = std::env::temp_dir().join(format!("og-couple-bytes-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let d = root.join("fam");
        let family = |d: &Path, people: &[(&str, &str)], verdict: &str| {
            fs::create_dir_all(d).unwrap();
            let mut t = "sample\tsex\tfather\tmother\tpartner\tsequenced\trun\n".to_owned();
            for (p, partner) in people {
                t += &format!("{p}\tunknown\t\t\t{partner}\tyes\tr\n");
            }
            fs::write(d.join("members.tsv"), t).unwrap();
            let mark = run_mark::of_members(d.join("members.tsv")).unwrap();
            let mut pairs = "sample_a\tsample_b\tverdict\trun\n".to_owned();
            let mut sexes = "sample\tverdict\trun\n".to_owned();
            for (i, (a, _)) in people.iter().enumerate() {
                sexes += &format!("{a}\tok\t{mark}\n");
                for (b, _) in &people[i + 1..] {
                    pairs += &format!("{a}\t{b}\t{verdict}\t{mark}\n");
                }
            }
            fs::write(d.join("relationships.tsv"), pairs).unwrap();
            fs::write(d.join("sex_check.tsv"), sexes).unwrap();
        };
        let four = [("A", "B_C"), ("B_C", "A"), ("A_B", ""), ("C", "")];
        family(&d, &four, "ok");
        family(&root.join("other"), &[("A_B", ""), ("Z", "")], "mismatch");
        let (tsv, md) = ("couple_A_B_C.tsv", "couple_A_B_C.md");
        let table = |a: &str, b: &str| format!("partner_a\tpartner_b\n{a}\t{b}\n");
        let heading = |a: &str, b: &str| format!("# Couple carrier screen: {a} and {b}\n");
        fs::write(d.join(tsv), table("A", "B_C")).unwrap();
        fs::write(d.join(md), heading("A", "B_C")).unwrap();
        let gate = Gate::read(&root);
        let people = members_of(&d).unwrap();
        let sent = |f: &str, body: &str| of_its_couple(&d, f, body.as_bytes(), &people, &gate);
        for f in [tsv, md] {
            let body = fs::read(d.join(f)).unwrap();
            assert_eq!(served_file(&d, f, &gate), Some(body), "control: {f}");
        }
        // The files on the disk are still those of A and B_C.
        assert!(!sent(tsv, &table("A_B", "C")) && !sent(md, &heading("A_B", "C")));
        let both = table("A", "B_C") + "A_B\tC\n";
        assert!(!sent(tsv, &both) && !sent(tsv, "x"));
        // A table without a row is of the report beside it.
        let empty = "partner_a\tpartner_b\n";
        assert!(sent(tsv, empty));
        fs::write(d.join(md), heading("A_B", "C")).unwrap();
        assert!(!sent(tsv, empty) && served_file(&d, md, &gate).is_none());
        // The table is of A and B_C and its report is not: neither one is shown.
        let shown = || {
            let gate = Gate::read(&root);
            let rows = couple_table(&d, "A", "B_C", "couple_A_B_C", false);
            let files = [tsv, md].map(|f| served_file(&d, f, &gate).is_some());
            (matches!(rows, Ok(Some(_))), files)
        };
        let row = COUPLE_REQUIRED.map(|k| match k {
            "partner_a" => "A",
            "partner_b" => "B_C",
            "result" => "shared",
            _ => "x",
        });
        let whole = [COUPLE_REQUIRED, row].map(|cells| cells.join("\t") + "\n");
        fs::write(d.join(tsv), whole.concat()).unwrap();
        assert_eq!(shown(), (false, [false, false]));
        fs::write(d.join(md), heading("A", "B_C")).unwrap();
        assert_eq!(shown(), (true, [true, true]), "control");
        assert!(sent("members.tsv", "x"), "no couple's file");
        // The gate of before is no longer the one of now, with the same people.
        assert!(gate != gate.again());
        fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn keys_compare_as_python_does() {
        assert!(
            same_key(&Value::Int(1), &Value::Bool(true))
                && same_key(&Value::Float(1.0), &Value::Int(1))
        );
        assert!(!same_key(&s("1"), &Value::Int(1)) && same_key(&Value::Null, &Value::Null));
    }

    #[test]
    fn walking_a_value() {
        assert_eq!(walk(&s("ab")).unwrap(), vec![s("a"), s("b")]);
        assert!(walk(&Value::Int(3)).is_err() && walk(&Value::Int(0)).unwrap().is_empty());
    }

    #[test]
    fn verdict() {
        assert_eq!(
            verdict_words(&s(" OK ")),
            s("matches the declared relation")
        );
        assert_eq!(verdict_words(&s("mismatch")), s("mismatch"));
        assert_eq!(verdict_words(&Value::Null), Value::Null);
    }
}
