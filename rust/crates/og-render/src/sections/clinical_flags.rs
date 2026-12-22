//! The block that opens the Clinical chapter: one line for each result the
//! report files in another chapter that is still one to take to a doctor,
//! and where its full result is. A possible uniparental isodisomy and runs
//! of homozygosity at the level of parents related as first cousins or
//! closer sit in the Ancestry chapter (step 11); a named sex-chromosome
//! karyotype sits in the Quality chapter (steps 16 and 33), beside the
//! sample checks it also explains. Left out when none applies.
//!
//! It is not a section of [`crate::chapters::CHAPTERS`]: a section shows
//! its own summary keys, and these keys already have theirs.

use crate::chapters::{CHAPTERS, Sec};
use crate::escape::e;
use crate::model::{Card, HtmlPart, Line, Malformed, Summary};
use crate::notes::KARYOTYPE_NOTE;
use crate::sections::{qc, roh};

/// The block's anchor and title. It shows no summary key of its own.
pub const SEC: Sec = Sec {
    id: "clinical-flags",
    title: "Results from other chapters to discuss with a doctor",
    keys: &[],
};

/// One line, and the anchor of the section that holds the full result.
struct Pointer {
    line: String,
    sid: &'static str,
}

/// The lines, and whether one names a karyotype (then
/// [`KARYOTYPE_NOTE`] goes with them).
fn pointers(s: &Summary) -> Result<(Vec<Pointer>, bool), Malformed> {
    let mut out: Vec<Pointer> = roh::clinical_flags(&s.section("roh"))?
        .into_iter()
        .map(|f| Pointer {
            line: f.line,
            sid: "roh",
        })
        .collect();
    let karyotype = qc::karyotype_lines(s)?;
    let named = !karyotype.is_empty();
    out.extend(
        karyotype
            .into_iter()
            .map(|line| Pointer { line, sid: "qc" }),
    );
    Ok((out, named))
}

/// The title of section `sid` and of its chapter.
fn place(sid: &str) -> (&'static str, &'static str) {
    CHAPTERS
        .iter()
        .find_map(|c| {
            c.sections
                .iter()
                .find(|x| x.id == sid)
                .map(|x| (x.title, c.title))
        })
        .unwrap_or(("", ""))
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let (ps, named) = pointers(s)?;
    if ps.is_empty() {
        return Ok(Vec::new());
    }
    let mut w = vec![format!("## {}", SEC.title), "---".to_owned()];
    for p in &ps {
        let (sec, chapter) = place(p.sid);
        w.push(format!(
            "  {}. See {sec}, in the {chapter} chapter.",
            p.line
        ));
    }
    if named {
        w.push(format!("  {KARYOTYPE_NOTE}"));
    }
    w.push(String::new());
    Ok(w)
}

/// The HTML report's card, with a link to each full result.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let (ps, named) = pointers(s)?;
    if ps.is_empty() {
        return Ok(HtmlPart::default());
    }
    let body = ps
        .iter()
        .map(|p| {
            let (sec, chapter) = place(p.sid);
            Line::Raw(format!(
                "    <p class=\"note\">{}. See <a href=\"#{}\">{}</a>, in the {} chapter.</p>",
                e(&p.line),
                p.sid,
                e(sec),
                e(chapter)
            ))
        })
        .collect();
    Ok(HtmlPart {
        cards: vec![Card {
            title: SEC.title.to_owned(),
            caveats: if named {
                vec![KARYOTYPE_NOTE]
            } else {
                Vec::new()
            },
            body,
            ..Card::default()
        }],
        files: Vec::new(),
    })
}
