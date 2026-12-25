//! The text report: the run facts with the research-only line under the
//! title, then each chapter under a banner with its question, then the steps
//! that did not run, what no step assesses, the manifest line and the
//! disclaimer.

use crate::chapters::{CHAPTERS, Failed, Sec, WriterFn, guarded, writer};
use crate::model::{Malformed, State, Summary, py};
use crate::notes::stale_note;
use crate::sections::{clinical_flags, coverage, run};

/// The research-only line of the HTML report ([`crate::html::RESEARCH_ONLY`]),
/// on two lines under the text report's title, before any result.
pub const RESEARCH_ONLY: [&str; 2] = [
    "  Research software, not a clinical report: confirm any finding in a",
    "  certified laboratory before acting on it.",
];

/// A section block's opening lines, and whether its step ran (its result
/// was read, from this run or an earlier one).
#[derive(Debug)]
pub struct Head {
    pub lines: Vec<String>,
    pub ran: bool,
}

/// `  [New since <date>]` when one of `keys` changed since the previous run.
pub fn new_since(s: &Summary, keys: &[&str]) -> Result<Option<String>, Malformed> {
    let ns = s.new_since();
    if keys.iter().any(|k| ns.lists(k)) {
        Ok(Some(format!("  [New since {}]", ns.previous()?)))
    } else {
        Ok(None)
    }
}

/// The opening of summary key `key`'s block: its title (or `title`), a rule,
/// the new-since mark, scope mark and state note. `None` when the step did not run,
/// so the block is left out.
pub fn head(s: &Summary, key: &str, title: Option<&str>) -> Result<Option<Head>, Malformed> {
    let sec = s.section(key);
    let ran = match sec.state {
        State::Missing => return Ok(None),
        State::Ok | State::Stale => true,
        State::Failed | State::Unreadable | State::Other => false,
    };
    let title = match title {
        Some(t) => t.to_owned(),
        None => py(sec.title)?,
    };
    let mut lines = vec![format!("## {title}"), "---".to_owned()];
    if let Some(line) = new_since(s, &[key])? {
        lines.push(line);
    }
    // With a step 23 heading the secondary-findings card has no
    // separate heading at which to show the scope of its step 6 screen.
    let scope_key = if key == "clinical" { "acmg_sf" } else { key };
    if let Some(partial) = coverage::partial_mark(s, &s.section(scope_key)) {
        lines.push(format!("  [{partial}]"));
    }
    let note = stale_note(&sec)?;
    if !note.is_empty() {
        lines.push(format!("  [{note}]"));
    }
    if sec.state == State::Failed {
        lines.push(String::new());
    }
    Ok(Some(Head { lines, ran }))
}

/// The block of a section whose summary data the report could not read: its
/// title and why, so the rest of the report is still written.
fn unreadable(sec: &Sec, why: &Malformed) -> Vec<String> {
    vec![
        format!("## {}", sec.title),
        "---".to_owned(),
        format!("  [could not be read: {why}]"),
        String::new(),
    ]
}

/// Older summaries omitted unreadable sections from not_run. Check the
/// actual sections too, and include failures of this report's own writers.
pub fn gaps(s: &Summary, failed: &[Failed]) -> Result<Vec<String>, Malformed> {
    let mut gaps = if s.get("not_run").is_some() {
        s.texts("not_run")?
    } else {
        Vec::new()
    };
    let mut add = |name: &str| {
        let line = format!("{name} (unreadable)");
        if !gaps.contains(&line) {
            gaps.push(line);
        }
    };
    for sec in s.sections() {
        match sec.state {
            State::Unreadable | State::Other => {
                let name = py(sec.title)?;
                add(if name.is_empty() { sec.key } else { &name });
            }
            State::Ok | State::Stale | State::Missing | State::Failed => {}
        }
    }
    for writer in failed {
        add(crate::chapters::section(&writer.part).map_or(&writer.part, |s| s.title));
    }
    Ok(gaps)
}

/// The text report of one summary.
pub fn report(s: &Summary) -> Result<String, Malformed> {
    report_using(s, writer).map(|(text, _)| text)
}

/// The text report of one summary with the section writers of `writers`,
/// and the sections that could not be written. A section whose data cannot
/// be read, or whose writer stops on an internal error, says so in its
/// block, and the rest of the report is still written.
pub fn report_using(s: &Summary, writers: WriterFn) -> Result<(String, Vec<Failed>), Malformed> {
    let mut failed = Vec::new();
    let mut lines = run::text_head(s)?;
    let at = lines
        .iter()
        .position(|l| l == "  GENOMICS ANALYSIS REPORT")
        .map_or(0, |i| i + 1);
    lines.splice(at..at, RESEARCH_ONLY.map(str::to_owned));
    for (n, chapter) in CHAPTERS.iter().enumerate() {
        let mut body = Vec::new();
        if chapter.id == "clinical" {
            let sec = &clinical_flags::SEC;
            body.extend(guarded(|| clinical_flags::text(s)).unwrap_or_else(|why| {
                failed.push(Failed {
                    part: sec.id.to_owned(),
                    why: why.to_string(),
                });
                unreadable(sec, &why)
            }));
        }
        for sec in chapter.sections {
            if let Some((text, _)) = writers(sec.id) {
                body.extend(guarded(|| text(s)).unwrap_or_else(|why| {
                    failed.push(Failed {
                        part: sec.id.to_owned(),
                        why: why.to_string(),
                    });
                    unreadable(sec, &why)
                }));
            }
        }
        if !body.is_empty() {
            let banner = "#".repeat(80);
            lines.push(banner.clone());
            lines.push(format!(
                "#  {}. {}: {}",
                n + 1,
                pycompat::text::upper(chapter.title),
                chapter.question
            ));
            lines.push(banner);
            lines.push(String::new());
            lines.extend(body);
        }
    }
    lines.push("## Steps Not Run".to_owned());
    lines.push("---".to_owned());
    let not_run = gaps(s, &failed)?;
    if not_run.is_empty() {
        lines.push("  All major steps completed.".to_owned());
    }
    lines.extend(not_run.iter().map(|t| format!("  - {t}")));
    lines.push(String::new());
    lines.push("## Not Assessed by This Pipeline".to_owned());
    lines.push("---".to_owned());
    lines.extend(s.texts("not_assessed")?.iter().map(|t| format!("  - {t}")));
    lines.push(String::new());
    lines.extend(run::text_manifest(s)?);
    let rule = "=".repeat(80);
    lines.push(rule.clone());
    lines.push("  DISCLAIMER: This is NOT a clinical report. Discuss findings with a".to_owned());
    lines.push("  qualified healthcare professional before making medical decisions.".to_owned());
    lines.push(rule);
    let mut out = lines.join("\n");
    out.push('\n');
    Ok((out, failed))
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_research_only_line_says_what_the_html_report_says() {
        assert_eq!(
            super::RESEARCH_ONLY.map(str::trim).join(" "),
            crate::html::RESEARCH_ONLY
        );
    }
}
