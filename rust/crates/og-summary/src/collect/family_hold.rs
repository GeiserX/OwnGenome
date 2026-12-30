//! Takes the results of a family that the relationship check (step 38) holds
//! back out of a summary: the couple screen, and the ranking of step 48. A
//! saved summary can be older than the check, so every reader of one asks
//! here again ([`og_pedigree::gate`] has the rule).
//!
//! The section says why instead, and so does `not_assessed`. That note is
//! also the record that the family part was left out: when the check has
//! passed since, a reader says that a new report shows it.

use indexmap::IndexMap;
pub use og_pedigree::gate::{Gate, Why};
use pycompat::json::Value;
use pycompat::text::html_escape;
use std::path::{Path, PathBuf};

const REFUSED: &str = "not shown: the relationship check (step 38) refused the family this \
    result came from, so its samples may be swapped. Correct the samples or the pedigree and run the \
    family check again (step 38, or the pipeline with the pedigree), then make this result and the \
    report again";
const NOT_FINISHED: &str = "not shown: the family's relationship check (step 38) is not finished. If \
    step 38 is running, wait until it ends. If not, run it again";
const LEFT: &str = "not shown: the family's relationship check (step 38) does not include both \
    people of this couple. Add both to the pedigree and run step 38 again, then make this result \
    again (step 39)";
/// Added to the reason of a held ranking.
const OWN_RANKING: &str = ". This person's own ranking (step 48) is hidden too, because its files \
    do not always say whether it was made with the family. The same is true for everyone who shares \
    a family folder with them";
/// The check has passed since the report was made without the family part.
pub const PASSED: &str = "The family check has passed since this report was made. Make a new report \
    to see the family results.";
/// A result that the refused check moved to `KIND.refused-family/`, while no
/// check holds it now.
pub const SET_ASIDE: &str = "not shown: this result was set aside when the relationship check \
    (step 38) refused the family. The check does not refuse it now: make this result again (step 39 \
    or 48), then make the report again";

/// On the person's page, and in place of the saved HTML report, while a
/// result that it can show is held.
pub const REPORT_CLOSED: &str = "The saved report is closed, because it shows a result that the \
    family check (step 38) holds back. Make a new report with scripts/24-html-report.sh SAMPLE; it \
    leaves that result out.";
/// After [`REPORT_CLOSED`], in place of the saved text report: a new one does
/// not open either, because nothing in it says that it has no family result.
pub const TEXT_REPORT_CLOSED: &str = "The text report stays closed while the family is held.";
/// The answer for a raw file of a held result.
pub const FILE_HELD: &str = "This file is held back until the family check (step 38) has passed.";

/// The two sections that rest on a family.
pub const SECTIONS: [&str; 2] = ["couple", "exomiser"];

/// The note of the section `key` that is held.
pub fn note(why: Why, key: &str) -> String {
    let text = match why {
        Why::Refused => REFUSED,
        Why::NotFinished => NOT_FINISHED,
        Why::Left => LEFT,
    };
    let more = if key == "exomiser" { OWN_RANKING } else { "" };
    format!("{text}{more}")
}

/// Puts [`PASSED`] in place of each of these notes in a saved HTML report.
pub fn passed_since(page: &str) -> String {
    let mut page = page.to_owned();
    for key in ["exomiser", "couple"] {
        for why in [Why::Refused, Why::NotFinished, Why::Left] {
            page = page.replace(&*html_escape(&note(why, key)), PASSED);
        }
    }
    page
}

/// Whether `text` is one of the notes above, whole. Versions before this one
/// wrote the first one alone for a ranking too.
pub fn is_note(text: &str) -> bool {
    let text = text.strip_suffix(OWN_RANKING).unwrap_or(text);
    [REFUSED, NOT_FINISHED, LEFT, PASSED].contains(&text)
}

fn at<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(o) => o.get(*k),
        _ => None,
    })
}

fn text<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    match at(v, path) {
        Some(Value::Str(s)) => Some(s),
        _ => None,
    }
}

/// The names of the person of `summary`, whose results are in the folder
/// `dir`: the folder can have a new name since. Without one in the summary
/// there is none.
fn names(dir: &Path, summary: &Value) -> Vec<String> {
    let Some(sample) = text(summary, &["sample"]) else {
        return Vec::new();
    };
    let dir = std::path::absolute(dir).unwrap_or_else(|_| dir.to_owned());
    let folder = dir.file_name().map(|n| n.to_string_lossy().into_owned());
    std::iter::once(sample.to_owned()).chain(folder).collect()
}

/// Why the results of a sample's two sections are held, in the order of
/// [`SECTIONS`]. A summary that names no sample is held with everybody's.
fn reasons(gate: &Gate, dir: &Path, summary: &Value) -> [Option<Why>; 2] {
    let names = names(dir, summary);
    if names.is_empty() {
        return [gate.holds_any().then_some(Why::NotFinished); 2];
    }
    let partner = text(summary, &["sections", "couple", "data", "partner"]);
    [
        names.iter().filter_map(|n| gate.couple(n, partner)).min(),
        names.iter().filter_map(|n| gate.sample(n)).min(),
    ]
}

/// Whether a section has a result to show.
fn has_result(sec: &IndexMap<String, Value>) -> bool {
    let data = match sec.get("data") {
        None | Some(Value::Null) => false,
        Some(Value::Object(d)) => !d.is_empty(),
        Some(_) => true,
    };
    data || matches!(sec.get("source"), Some(Value::Str(_)))
}

/// Why `summary` may not be shown as it is: it has a result that is held.
pub fn shows_held(gate: &Gate, dir: &Path, summary: &Value) -> Option<Why> {
    let sections = SECTIONS.into_iter().zip(reasons(gate, dir, summary));
    sections
        .filter(|(key, _)| {
            matches!(at(summary, &["sections", key]), Some(Value::Object(sec)) if has_result(sec))
        })
        .filter_map(|(_, why)| why)
        .min()
}

/// Why the person of `summary` has a held result, or could have one: the
/// check holds their ranking or a couple of theirs, whether the summary has
/// it or not.
pub fn held(gate: &Gate, dir: &Path, summary: &Value) -> Option<Why> {
    held_now(gate, dir, summary)
        .into_iter()
        .chain(lost(gate, summary))
        .min()
}

/// Why a couple that was taken out of `summary` before can be held still. The
/// partner's name went with it, so it counts as held while anyone is. A
/// report of before, which can show the couple, then stays closed. That is so
/// also for a summary that was saved after the check had passed, and says so.
fn lost(gate: &Gate, summary: &Value) -> Option<Why> {
    let old = text(summary, &["sections", "couple", "note"])?;
    let partner = text(summary, &["sections", "couple", "data", "partner"]);
    let mut whys = [Why::Refused, Why::NotFinished, Why::Left].into_iter();
    whys.find(|why| old == note(*why, "couple"))
        .or((old == PASSED).then_some(Why::NotFinished))
        .filter(|_| partner.is_none() && gate.holds_any())
}

/// Why the couple's own file of the person of `summary` is held. Without a
/// partner's name it is held with everything of theirs.
pub fn couple_held(gate: &Gate, dir: &Path, summary: &Value) -> Option<Why> {
    match text(summary, &["sections", "couple", "data", "partner"]) {
        Some(_) => reasons(gate, dir, summary)[0],
        None => held(gate, dir, summary),
    }
}

/// [`held`] by what the summary says itself.
fn held_now(gate: &Gate, dir: &Path, summary: &Value) -> Option<Why> {
    let names = names(dir, summary);
    let any = names.iter().filter_map(|p| gate.couple(p, None));
    let reasons = reasons(gate, dir, summary);
    reasons.into_iter().flatten().chain(any).min()
}

/// Takes the held results out of `summary`. True when there was one.
pub fn hold(gate: &Gate, dir: &Path, summary: &mut Value) -> bool {
    let reasons = reasons(gate, dir, summary);
    take(gate, dir, summary, reasons)
}

/// Takes each result out that has a reason in `reasons`, in the order of
/// [`SECTIONS`]. True when there was one.
fn take(gate: &Gate, dir: &Path, summary: &mut Value, reasons: [Option<Why>; 2]) -> bool {
    let passed = held_now(gate, dir, summary).is_none()
        && names(dir, summary).iter().any(|p| gate.passed(p));
    let couple_lost = lost(gate, summary).is_some();
    let Value::Object(o) = summary else {
        return false;
    };
    let mut taken = false;
    let mut lines = Vec::new();
    if let Some(Value::Object(sections)) = o.get_mut("sections") {
        for (key, why) in SECTIONS.into_iter().zip(reasons) {
            let Some(Value::Object(sec)) = sections.get_mut(key) else {
                continue;
            };
            let old = match sec.get("note") {
                Some(Value::Str(s)) => s.clone(),
                _ => String::new(),
            };
            let result = has_result(sec);
            let unreadable =
                matches!(sec.get("state"), Some(Value::Str(state)) if state == "unreadable");
            let new = match why {
                Some(why) if result || unreadable => note(why, key),
                None if passed && is_note(&old) && !(key == "couple" && couple_lost) => {
                    PASSED.to_owned()
                }
                _ => continue,
            };
            taken |= result;
            let title = match sec.get("title") {
                Some(Value::Str(t)) => t.clone(),
                _ => key.to_owned(),
            };
            for k in ["source", "file_date"] {
                sec.insert(k.into(), Value::Null);
            }
            sec.insert("state".into(), Value::Str("unreadable".into()));
            sec.insert("note".into(), Value::Str(new.clone()));
            sec.insert("data".into(), Value::Object(Default::default()));
            sec.shift_remove("older_files");
            lines.push((format!("{title}: {old}"), format!("{title}: {new}")));
        }
    }
    if lines.is_empty() {
        return taken;
    }
    let list = o
        .entry("not_assessed".to_owned())
        .or_insert(Value::Array(Vec::new()));
    if !matches!(list, Value::Array(_)) {
        *list = Value::Array(Vec::new());
    }
    if let Value::Array(list) = list {
        for (old, new) in lines {
            list.retain(|l| !matches!(l, Value::Str(l) if *l == old || *l == new));
            list.push(Value::Str(new));
        }
    }
    taken
}

/// [`hold_steady`] for a sample's own folder.
pub fn hold_in(sample_dir: &Path, summary: &mut Value) -> bool {
    hold_steady(Gate::around(sample_dir), sample_dir, summary)
}

/// [`hold_in`] for the summary read from `path`, when that file lies in the
/// folder of its sample. A copy anywhere else is a record of its own.
pub fn hold_file(path: &Path, summary: &mut Value) -> bool {
    folder_of(path, summary).is_some_and(|dir| hold_in(&dir, summary))
}

/// The folder of the file `path` when it is the one of the sample that the
/// summary (or a file made from it) names.
pub fn folder_of(path: &Path, summary: &Value) -> Option<PathBuf> {
    let dir = std::path::absolute(path).ok()?.parent()?.to_owned();
    (dir.file_name()? == text(summary, &["sample"])?).then_some(dir)
}

/// Takes the held results out of the `summary` of the folder `dir`, for the
/// check as it is when this returns, from a `gate` that is read already: the
/// check can change while a summary is read. What one look holds stays held.
/// True when there was a held result.
pub fn hold_steady(gate: Gate, dir: &Path, summary: &mut Value) -> bool {
    let mut taken = false;
    steady(gate, |gate| taken |= hold(gate, dir, summary));
    taken
}

/// Calls `look` with `gate`, and again for as long as the check has changed
/// since; after three times with the one that holds everything.
pub fn steady(mut gate: Gate, mut look: impl FnMut(&Gate)) {
    for _ in 0..3 {
        look(&gate);
        let again = gate.again();
        if again == gate {
            return;
        }
        gate = again;
    }
    look(&gate.shut());
}

/// [`hold_steady`] for a saved report. It can be read when the check of
/// another family has started to hold the person. So a report made while
/// anything of theirs is held gets no family result at all, also not one that
/// may be shown now. True when it was made so ([`mark_page`]).
pub fn hold_for_report(gate: Gate, dir: &Path, summary: &mut Value) -> bool {
    let mut none = false;
    steady(gate, |gate| none |= hold_all(gate, dir, summary));
    none
}

/// Takes every family result out when one is held or could be; else [`hold`].
fn hold_all(gate: &Gate, dir: &Path, summary: &mut Value) -> bool {
    let Some(why) = held(gate, dir, summary) else {
        hold(gate, dir, summary);
        return false;
    };
    let all = reasons(gate, dir, summary).map(|r| r.or(Some(why)));
    take(gate, dir, summary, all);
    true
}

/// The line of an HTML report that has no couple screen and no ranking of any
/// family. Only such a report opens while the check holds the person.
const NO_FAMILY: &str = r#"<meta name="owngenome-family-results" content="none">"#;
const TITLE: &str = "<title>";

/// Writes the line into a page that was made after [`hold_for_report`] took
/// every family result out.
pub fn mark_page(page: &str) -> String {
    page.replacen(TITLE, &format!("{NO_FAMILY}\n{TITLE}"), 1)
}

/// Whether the page has the line. It counts only before the title, where no
/// text of a result can stand.
pub fn is_marked(page: &str) -> bool {
    page.split_once(TITLE)
        .is_some_and(|(head, _)| head.lines().any(|l| l == NO_FAMILY))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hold_now(root: &Path, summary: &mut Value) -> bool {
        hold_steady(Gate::read(root), Path::new("results"), summary)
    }

    const PAIRS: &str = "sample_a\tsample_b\tverdict\treason\trun\n";

    /// One whole check of `people` in the folder `name`.
    fn check(d: &crate::testutil::Dir, name: &str, people: &[&str], verdict: &str) {
        let mut list = "sample\tpartner\tsequenced\trun\n".to_owned();
        for p in people {
            list += &format!("{p}\t.\tyes\tr\n");
        }
        let m = d.put(&format!("{name}/members.tsv"), list);
        let mark = og_pedigree::run_mark::of_members(m).unwrap();
        let (mut pairs, mut sexes) = (
            PAIRS.to_owned(),
            "sample\tverdict\treason\trun\n".to_owned(),
        );
        for (i, a) in people.iter().enumerate() {
            sexes += &format!("{a}\tok\t.\t{mark}\n");
            for b in &people[i + 1..] {
                pairs += &format!("{a}\t{b}\t{verdict}\t.\t{mark}\n");
            }
        }
        d.put(&format!("{name}/relationships.tsv"), pairs);
        d.put(&format!("{name}/sex_check.tsv"), sexes);
    }

    fn summary(sample: &str, partner: &str) -> Value {
        pycompat::json::loads(&format!(
            r#"{{"sample":"{sample}","sections":{{
            "coverage":{{"title":"Coverage","state":"ok","data":{{"mean":30}}}},
            "couple":{{"title":"Couple","state":"ok","source":"couple/x","note":null,
                       "data":{{"partner":{partner},"shared":[{{"gene":"PLANTC"}}]}}}},
            "exomiser":{{"title":"Ranking","state":"ok","source":"exomiser/x","note":null,
                         "data":{{"genes":[{{"gene":"PLANTR"}}]}}}}}},
            "not_assessed":["A line"]}}"#
        ))
        .unwrap()
    }

    fn words(v: &Value) -> String {
        pycompat::json::dumps(v, &Default::default()).unwrap()
    }

    fn held(d: &crate::testutil::Dir, sample: &str, partner: &str) -> (bool, bool, Value) {
        let mut v = summary(sample, partner);
        hold_now(&d.0, &mut v);
        let t = words(&v);
        assert!(t.contains("\"mean\": 30"), "the rest stays: {t}");
        (!t.contains("PLANTC"), !t.contains("PLANTR"), v)
    }

    #[test]
    fn a_refused_family_loses_both_results_and_nobody_else_does() {
        let d = crate::testutil::Dir::new("family-hold");
        assert!(!held(&d, "A", "\"B\"").0, "no family folder");
        // The folder of the person has a new name since the summary was made.
        check(&d, "fam0", &["NEW", "Z"], "mismatch");
        for (folder, shown) in [("other", true), ("NEW", false)] {
            let mut v = held(&d, "A", "\"B\"").2;
            hold_steady(Gate::read(&d.0), Path::new(folder), &mut v);
            let t = words(&v);
            for gene in ["PLANTC", "PLANTR"] {
                assert_eq!(t.contains(gene), shown, "{folder}: {t}");
            }
        }
        check(&d, "fam1", &["A", "B"], "mismatch");
        check(&d, "fam2", &["B", "C"], "ok");
        let (couple, ranking, v) = held(&d, "A", "\"B\"");
        assert!(couple && ranking);
        assert_eq!(
            text(&v, &["sections", "couple", "note"]),
            Some(REFUSED),
            "{v:?}"
        );
        let t = words(&v);
        assert!(t.contains("Ranking: not shown") && t.contains("A line"));
        assert!(is_note(
            text(&v, &["sections", "exomiser", "note"]).unwrap()
        ));
        // C is in no refused folder, but shares one with B: only the ranking goes.
        let (couple, ranking, _) = held(&d, "C", "\"D\"");
        assert!(!couple && ranking);
        // A table with no finding names no partner.
        assert!(held(&d, "A", "null").0);
        let (couple, ranking, _) = held(&d, "X", "\"Y\"");
        assert!(!couple && !ranking);
        check(&d, "fam1", &["A", "B"], "ok");
        let (couple, ranking, _) = held(&d, "A", "\"B\"");
        assert!(!couple && !ranking, "a new check accepts them");
    }

    #[test]
    fn a_report_without_the_family_part_says_when_the_check_has_passed() {
        let d = crate::testutil::Dir::new("family-hold-passed");
        check(&d, "fam", &["A", "B"], "mismatch");
        let mut v = summary("A", "\"B\"");
        assert!(hold_now(&d.0, &mut v));
        assert!(!hold_now(&d.0, &mut v), "nothing is left to take");
        // While the next check runs, its files are away.
        std::fs::remove_file(d.path("fam/sex_check.tsv")).unwrap();
        hold_now(&d.0, &mut v);
        assert_eq!(
            text(&v, &["sections", "couple", "note"]),
            Some(NOT_FINISHED)
        );
        check(&d, "fam", &["A", "B"], "ok");
        hold_now(&d.0, &mut v);
        for key in SECTIONS {
            assert_eq!(text(&v, &["sections", key, "note"]), Some(PASSED));
        }
        let t = words(&v);
        assert!(!t.contains("not shown"), "{t}");
        assert_eq!(t.matches(&format!("Couple: {PASSED}")).count(), 1, "{t}");
        assert!(!is_note(&format!("{REFUSED} for B")), "whole texts only");
    }

    /// A's ranking is held, because B is in a refused family too. The couple of
    /// A and C is not, until their own family is held.
    #[test]
    fn a_report_made_while_a_person_is_held_has_no_family_result_at_all() {
        let d = crate::testutil::Dir::new("family-hold-report");
        check(&d, "fam1", &["B", "D"], "mismatch");
        check(&d, "fam2", &["A", "B"], "ok");
        check(&d, "fam3", &["A", "C"], "ok");
        let (couple, ranking, _) = held(&d, "A", "\"C\"");
        assert!(!couple && ranking, "the live page shows the couple still");
        let mut v = summary("A", "\"C\"");
        assert!(hold_for_report(
            Gate::read(&d.0),
            Path::new("results"),
            &mut v
        ));
        let t = words(&v);
        assert!(!t.contains("PLANT") && t.contains("\"mean\": 30"), "{t}");
        // Data in a form that no version writes goes too.
        let odd = r#"{"sample":"A","sections":{"couple":{"state":"ok","data":["PLANTC"]}}}"#;
        let mut odd = pycompat::json::loads(odd).unwrap();
        assert!(hold_for_report(
            Gate::read(&d.0),
            Path::new("results"),
            &mut odd
        ));
        assert!(!words(&odd).contains("PLANT"));
        // One without any of the two is made so as well.
        let mut none = pycompat::json::loads(r#"{"sample":"A","sections":{}}"#).unwrap();
        assert!(hold_for_report(
            Gate::read(&d.0),
            Path::new("results"),
            &mut none
        ));
        // Nobody holds X.
        let mut v = summary("X", "\"Y\"");
        assert!(!hold_for_report(
            Gate::read(&d.0),
            Path::new("results"),
            &mut v
        ));
        assert_eq!(v, summary("X", "\"Y\""));
    }

    /// The partner alone is held, by a family without A. The summary without
    /// the couple does not say who that was, and is no word that it may show.
    #[test]
    fn a_couple_that_was_taken_out_counts_as_held_while_anyone_is() {
        let d = crate::testutil::Dir::new("family-hold-lost");
        check(&d, "fam1", &["B", "C"], "mismatch");
        check(&d, "fam2", &["A", "D"], "ok");
        let (dir, mut v) = (Path::new("results"), summary("A", "\"B\""));
        assert!(hold_now(&d.0, &mut v));
        let t = words(&v);
        assert!(!t.contains("PLANTC") && t.contains("PLANTR"), "{t}");
        let gate = || Gate::read(&d.0);
        assert_eq!(super::held(&gate(), dir, &v), Some(Why::Refused));
        // A has passed in a family of their own: that says nothing about B.
        assert!(!hold_now(&d.0, &mut v), "the ranking stays");
        assert_eq!(text(&v, &["sections", "couple", "note"]), Some(REFUSED));
        // A person whose couple was not taken out is as before.
        let other = summary("A", "\"D\"");
        assert_eq!(super::held(&gate(), dir, &other), None);
        assert_eq!(couple_held(&gate(), dir, &other), None);
        assert_eq!(couple_held(&gate(), dir, &v), Some(Why::Refused));
        // A new report has no family result, and its page says so.
        assert!(hold_for_report(gate(), dir, &mut v.clone()));
        check(&d, "fam1", &["B", "C"], "ok");
        assert_eq!(super::held(&gate(), dir, &v), None);
        hold_now(&d.0, &mut v);
        assert_eq!(text(&v, &["sections", "couple", "note"]), Some(PASSED));
        // Saved like this, it still does not say who the partner was.
        check(&d, "fam1", &["B", "C"], "mismatch");
        assert_eq!(super::held(&gate(), dir, &v), Some(Why::NotFinished));
        assert_eq!(super::held(&gate(), dir, &other), None);
    }

    /// The check changes after each look but the last.
    #[test]
    fn a_check_that_changes_is_looked_at_again() {
        let d = crate::testutil::Dir::new("family-hold-steady");
        check(&d, "fam", &["A", "B"], "ok");
        for (changes, looks, shut) in [(0, 1, false), (2, 3, false), (3, 4, true)] {
            check(&d, "fam", &["A", "B"], "ok");
            let (mut n, mut last) = (0, false);
            steady(Gate::read(&d.0), |gate| {
                n += 1;
                last = gate.person("X").is_some();
                if n <= changes {
                    d.put("fam/family_report.md", format!("Look {n}\n"));
                }
            });
            assert_eq!((n, last), (looks, shut), "{changes}");
            std::fs::remove_file(d.path("fam/family_report.md")).ok();
        }
    }

    #[test]
    fn the_line_of_a_report_counts_only_before_its_title() {
        let page = "<head>\n<title>R</title>\n</head><body>x</body>";
        let marked = mark_page(page);
        assert!(!is_marked(page) && is_marked(&marked));
        assert_eq!(marked.replace(&format!("{NO_FAMILY}\n"), ""), page);
        assert!(!is_marked(&page.replace('x', &format!("\n{NO_FAMILY}\n"))));
        assert!(!is_marked(NO_FAMILY));
    }
}
