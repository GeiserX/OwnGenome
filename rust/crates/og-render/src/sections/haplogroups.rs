//! The haplogroups: the mitochondrial one with haplocheck's contamination
//! verdict (step 12), and the Y chromosome section, which shows Yleaf's
//! haplogroup (step 37), the second placement on the pinned YFull tree
//! ([`crate::sections::y_tree`]) and the Y-STR markers
//! ([`crate::sections::ystr`]). Each haplogroup carries the links where it
//! can be explored further.

use pycompat::json::Value;

use crate::model::{Card, HtmlPart, Inline, Line, Malformed, Section, State, Summary, py};
use crate::notes::{EXPLORE_NOTE, HAPLOCHECK_NOTE, MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};
use crate::sections::ancestry::{explore_html, explore_lines, get_text, need_text};
use crate::sections::{y_tree, ystr};
use crate::{html, text};

/// Whether a card's lines are shown: the card says Not run, Failed or
/// Unreadable in their place otherwise.
pub fn shows_body(sec: &Section<'_>) -> bool {
    !matches!(
        sec.state,
        State::Missing | State::Failed | State::Unreadable
    )
}

/// Whether the section names a haplogroup, and not why there is none. The Y
/// one-line note goes with the Y haplogroup the reader sees: Yleaf's call,
/// or else the current tree's placement ([`y_tree`]), so it shows once.
pub fn called(sec: &Section<'_>) -> Result<bool, Malformed> {
    Ok(og_summary::collect::group_c::haplogroup_called(&get_text(
        sec.data,
        "haplogroup",
        ".",
        &path(sec),
    )?))
}

fn path(sec: &Section<'_>) -> String {
    format!("sections.{}.data", sec.key)
}

/// haplocheck's verdict: whether the reads hold two mtDNA haplogroups.
pub fn contamination_text(sec: &Section<'_>) -> Result<String, Malformed> {
    let Some(status) = sec.get("contamination_status")? else {
        return Ok("not checked (needs step 20's Mutect2 chrM calls)".to_owned());
    };
    let word = match status {
        Value::Str(s) => match s.as_str() {
            "YES" => "YES, two mtDNA haplogroups in the reads (another person's DNA?)".to_owned(),
            // Haplocheck finds a mix only when the two lineages differ at
            // enough tree positions: a mix within one maternal line is unseen.
            "NO" => "no mix of distinguishable mtDNA lineages found (a mix within one maternal line can go unseen)".to_owned(),
            "ND" => "not determined".to_owned(),
            _ => s.clone(),
        },
        Value::Array(_) | Value::Object(_) => {
            return Err(Malformed(format!(
                "{}.contamination_status is not a value",
                path(sec)
            )));
        }
        v => py(v)?,
    };
    let level = get_text(sec.data, "contamination_level", ".", &path(sec))?;
    Ok(format!("{word} (level {level})"))
}

/// What the haplogroup line adds when haplocheck found two mtDNA lineages
/// in the reads: the haplogroup may then be neither person's, because the
/// sample's own alleles can fall under haplogrep3's 0.9 threshold. `None`
/// without a YES.
pub fn two_lineages(sec: &Section<'_>) -> Result<Option<String>, Malformed> {
    if !matches!(sec.get("contamination_status")?, Some(Value::Str(s)) if s == "YES") {
        return Ok(None);
    }
    let p = path(sec);
    let major = get_text(sec.data, "major_haplogroup", ".", &p)?;
    let minor = get_text(sec.data, "minor_haplogroup", ".", &p)?;
    let found = if major == "." && minor == "." {
        String::new()
    } else {
        format!("; haplocheck: major lineage {major}, minor {minor}")
    };
    Ok(Some(format!(
        "unreliable: two mtDNA lineages in the reads{found}"
    )))
}

/// The haplogroup with the two-lineage warning after it, when there is one.
fn with_warning(hg: String, sec: &Section<'_>) -> Result<String, Malformed> {
    Ok(match two_lineages(sec)? {
        Some(w) => format!("{hg} ({w})"),
        None => hg,
    })
}

/// The tree both step 12 paths classify on (`--tree`).
pub const MT_TREE: &str = "phylotree-fu-rcrs@1.2";

/// HaploGrep's Quality, the fit of the variants to the branch on
/// [`MT_TREE`] (a Kulczynski score, not a probability), with HaploGrep's
/// own bands: over 0.90 fine, 0.80 to 0.90 moderate, 0.80 or less low. A
/// moderate or low fit makes the haplogroup tentative. A summary without
/// it (an older or shorter report) says it was not recorded.
pub fn quality_text(sec: &Section<'_>) -> Result<String, Malformed> {
    let q = get_text(sec.data, "quality", ".", &path(sec))?;
    let Ok(x) = pycompat::num::parse_float(&q) else {
        return Ok(format!("not recorded (tree {MT_TREE})"));
    };
    let band = if x > 0.90 {
        ""
    } else if x > 0.80 {
        ": moderate, so the haplogroup is tentative"
    } else {
        ": low, so the haplogroup is tentative"
    };
    Ok(format!("{q} on {MT_TREE}{band}"))
}

/// Whether haplocheck found no second mtDNA haplogroup: the negative its
/// caveat qualifies.
fn negative(sec: &Section<'_>) -> Result<bool, Malformed> {
    Ok(matches!(sec.get("contamination_status")?, Some(Value::Str(s)) if s == "NO"))
}

/// The text report's mitochondrial block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "haplogroup", Some("Mitochondrial Haplogroup"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let sec = s.section("haplogroup");
        let p = path(&sec);
        w.push(format!(
            "  Haplogroup: {}",
            with_warning(need_text(sec.data, "haplogroup", &p)?, &sec)?
        ));
        w.push(format!(
            "  Fit to the tree (HaploGrep quality): {}",
            quality_text(&sec)?
        ));
        w.push(format!(
            "  Contamination (haplocheck): {}",
            contamination_text(&sec)?
        ));
        if called(&sec)? {
            w.push(format!("  {MT_HAPLOGROUP_NOTE}"));
        }
        if negative(&sec)? {
            w.push(format!("  {HAPLOCHECK_NOTE}"));
        }
        // The links would lead to a branch the reads may not support.
        if two_lineages(&sec)?.is_none() {
            w.extend(
                explore_lines(sec.data, &p)?
                    .iter()
                    .map(|l| format!("  {l}")),
            );
        }
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's mitochondrial card. It is always there, so a run
/// without step 12 says so.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("haplogroup");
    let mut c = Card {
        title: "Mitochondrial Haplogroup".to_owned(),
        ..Card::default()
    };
    if shows_body(&sec) {
        let p = path(&sec);
        c.body = vec![
            Line::Stat("Status".to_owned(), sec.done()),
            Line::Stat(
                "Haplogroup".to_owned(),
                Inline::Text(with_warning(
                    get_text(sec.data, "haplogroup", ".", &p)?,
                    &sec,
                )?),
            ),
            Line::Stat(
                "Fit to the tree (HaploGrep quality)".to_owned(),
                Inline::Text(quality_text(&sec)?),
            ),
            Line::Stat(
                "Contamination (haplocheck)".to_owned(),
                Inline::Text(contamination_text(&sec)?),
            ),
        ];
        if called(&sec)? {
            c.caveats.push(MT_HAPLOGROUP_NOTE);
        }
        if negative(&sec)? {
            c.caveats.push(HAPLOCHECK_NOTE);
        }
        if two_lineages(&sec)?.is_none() {
            let (links, note) = explore_html(sec.data, &p)?;
            c.body.extend(links);
            if note {
                c.caveats.push(EXPLORE_NOTE);
            }
        }
    }
    Ok(HtmlPart {
        cards: vec![html::card(&sec, c)?],
        files: Vec::new(),
    })
}

/// The text report's block of Yleaf's haplogroup.
fn y_text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "y_haplogroup", Some("Y-Chromosome Haplogroup (Yleaf)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let sec = s.section("y_haplogroup");
        let p = path(&sec);
        let n = |k: &str| need_text(sec.data, k, &p);
        w.push(format!(
            "  Haplogroup: {} ({} markers, QC-score {})",
            n("haplogroup")?,
            n("valid_markers")?,
            n("qc_score")?
        ));
        if called(&sec)? {
            w.push(format!("  {Y_HAPLOGROUP_NOTE}"));
        }
        w.extend(
            explore_lines(sec.data, &p)?
                .iter()
                .map(|l| format!("  {l}")),
        );
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card of Yleaf's haplogroup, when step 37 has a result.
fn y_card(s: &Summary) -> Result<Option<Card>, Malformed> {
    let sec = s.section("y_haplogroup");
    if sec.state == State::Missing {
        return Ok(None);
    }
    let mut c = Card {
        title: "Y-Chromosome Haplogroup".to_owned(),
        ..Card::default()
    };
    if shows_body(&sec) {
        let p = path(&sec);
        for (label, key) in [
            ("Haplogroup", "haplogroup"),
            ("Markers", "valid_markers"),
            ("QC-score", "qc_score"),
        ] {
            c.body.push(Line::Stat(
                label.to_owned(),
                Inline::Text(get_text(sec.data, key, ".", &p)?),
            ));
        }
        let (links, note) = explore_html(sec.data, &p)?;
        c.body.extend(links);
        if called(&sec)? {
            c.caveats.push(Y_HAPLOGROUP_NOTE);
        }
        if note {
            c.caveats.push(EXPLORE_NOTE);
        }
    }
    Ok(Some(html::card(&sec, c)?))
}

/// The text report's Y chromosome blocks: Yleaf, the second placement,
/// the Y-STR markers.
pub fn y_chromosome_text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let mut w = y_text(s)?;
    w.extend(y_tree::text(s)?);
    w.extend(ystr::text(s)?);
    Ok(w)
}

/// The HTML report's Y chromosome cards, each when its step has a result.
pub fn y_chromosome_html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let cards = [y_card(s)?, y_tree::card(s)?, ystr::card(s)?]
        .into_iter()
        .flatten()
        .collect();
    Ok(HtmlPart {
        cards,
        files: Vec::new(),
    })
}
