//! Fine-grained ancestry (step 26b): the continental and regional groups
//! with their bootstrap ranges, the groups the model leaves out, the share
//! of the genome each group paints, and the chromosome painting with its
//! legend.

use pycompat::json::Value;

use crate::escape::e;
use crate::model::{
    Card, Cell, HtmlPart, Inline, Layout, Line, Malformed, State, Summary, Table, get, need, py,
    truthy,
};
use crate::notes::ANCESTRY_FINE_NOTE;
use crate::sections::ancestry::{get_text, has, list, need_text, number, share};
use crate::sections::haplogroups::shows_body;
use crate::{html, text};

const PATH: &str = "sections.ancestry_fine.data";

/// The `group` of a `not_painted` row for a chromosome the panel has no
/// genetic map for (`og_ancestry::chroms::NO_MAP`, which the tests check).
pub const NO_MAP: &str = "no genetic map in the panel";

/// The two levels the model reports, with their headings.
pub const LEVELS: [(&str, &str); 2] = [
    ("continent", "Continental groups"),
    ("region", "Regional groups"),
];

/// The groups of one level worth a line: one of 1% or more, or whose
/// bootstrap range reaches 5%, at both levels. A small fraction with a wide
/// range is not nothing, and a regional group is never shown without its
/// continent.
pub fn rows(d: &Value, level: &str) -> Result<Vec<Value>, Malformed> {
    let at = format!("{PATH}.{level}[]");
    let mut out = Vec::new();
    for r in list(d, level, PATH)? {
        let f = need(&r, "fraction", &at)?;
        if matches!(f, Value::Null) {
            continue;
        }
        let keep = number(f, &format!("{at}.fraction"))? >= 0.01
            || match get(&r, "high", &at)?.filter(|v| truthy(v)) {
                Some(h) => number(h, &format!("{at}.high"))? >= 0.05,
                None => false,
            };
        if keep {
            out.push(r);
        }
    }
    Ok(out)
}

/// ` (93% to 97%)`: the bootstrap range of a row, when it has one.
pub fn spread(r: &Value, at: &str) -> Result<String, Malformed> {
    match get(r, "low", at)? {
        None | Some(Value::Null) => Ok(String::new()),
        Some(low) => Ok(format!(
            " ({} to {})",
            share(Some(low), at)?,
            share(Some(need(r, "high", at)?), at)?
        )),
    }
}

/// `(.*) \((.*) group\)` matched against the whole name: the group and its
/// kind (`Oceania (continental group)`), or the name alone.
fn name_and_kind(group: &str) -> (&str, &str) {
    let Some(inner) = group.strip_suffix(" group)") else {
        return (group, "");
    };
    match inner.rfind(" (") {
        Some(i) if !inner.contains('\n') => (&inner[..i], &inner[i + 2..]),
        _ => (group, ""),
    }
}

/// The groups the model leaves out, as one sentence, or "".
pub fn left_out(d: &Value) -> Result<String, Malformed> {
    if !has(d, "left_out", PATH)? {
        return Ok(String::new());
    }
    let at = format!("{PATH}.left_out[]");
    // One row per level ("Oceania (continental group)"); a group both
    // levels leave out reads as one name.
    let mut kinds: Vec<(String, Vec<String>)> = Vec::new();
    for r in list(d, "left_out", PATH)? {
        let Value::Str(group) = need(&r, "group", &at)? else {
            return Err(Malformed(format!("{at}.group is not a text")));
        };
        let (name, kind) = name_and_kind(group);
        let i = match kinds.iter().position(|(n, _)| n == name) {
            Some(i) => i,
            None => {
                kinds.push((name.to_owned(), Vec::new()));
                kinds.len() - 1
            }
        };
        if !kind.is_empty() && !kinds[i].1.iter().any(|k| k == kind) {
            kinds[i].1.push(kind.to_owned());
        }
    }
    let names: Vec<String> = kinds
        .iter()
        .map(|(n, k)| {
            if k.is_empty() {
                n.clone()
            } else {
                format!("{n} ({} group)", k.join(" and "))
            }
        })
        .collect();
    Ok(format!(
        "Left out of the model: {}. The panel has fewer than {} unrelated reference people for \
         it, so its ancestry is spread over the groups shown.",
        names.join(", "),
        get_text(d, "min_references", "10", PATH)?
    ))
}

/// The painted shares, or why there are none, and the chromosomes the
/// painting failed on or the panel has no genetic map for.
pub fn painted(d: &Value) -> Result<String, Malformed> {
    let at = format!("{PATH}.not_painted[]");
    let (mut codes, mut no_map) = (Vec::new(), Vec::new());
    for r in &list(d, "not_painted", PATH)? {
        let Value::Str(c) = need(r, "code", &at)? else {
            return Err(Malformed(format!(
                "{PATH}.not_painted[].code is not a text"
            )));
        };
        if matches!(get(r, "group", &at)?, Some(Value::Str(g)) if g == NO_MAP) {
            no_map.push(c.clone());
        } else {
            codes.push(c.clone());
        }
    }
    let failed = codes.join(", ");
    let mut text = if has(d, "painting", PATH)? {
        let at = format!("{PATH}.painting[]");
        list(d, "painting", PATH)?
            .iter()
            .map(|r| {
                Ok(format!(
                    "{} {}",
                    need_text(r, "group", &at)?,
                    share(Some(need(r, "fraction", &at)?), &at)?
                ))
            })
            .collect::<Result<Vec<_>, Malformed>>()?
            .join(", ")
    } else if failed.is_empty() && no_map.is_empty() {
        "none (no chromosome long enough)".to_owned()
    } else {
        "none".to_owned()
    };
    if !failed.is_empty() {
        text += &format!("; not painted: the painting failed on {failed}");
    }
    if !no_map.is_empty() {
        text += &format!(
            "; not painted: the panel has no genetic map for {} (reinstall the panel)",
            no_map.join(", ")
        );
    }
    Ok(text)
}

/// How far the fractions' evidence reaches (`coverage`, from the
/// projection of step 26b), as one line; `None` for a result without it.
fn coverage(d: &Value) -> Result<Option<String>, Malformed> {
    let Some(c) = get(d, "coverage", PATH)? else {
        return Ok(None);
    };
    let at = format!("{PATH}.coverage");
    let int = |k: &str| -> Result<Option<i128>, Malformed> {
        Ok(match get(c, k, &at)? {
            Some(Value::Int(n)) => Some(*n),
            _ => None,
        })
    };
    let (Some(snvs), Some(autosomes), Some(blocks)) =
        (int("snvs")?, int("autosomes")?, int("blocks")?)
    else {
        return Ok(None);
    };
    let blocks = if blocks == 0 {
        "no genetic map, so no blocks counted".to_owned()
    } else {
        format!(
            "in {blocks} {}",
            get_text(c, "blocks_label", "blocks", &at)?
        )
    };
    Ok(Some(format!(
        "Coverage of the fractions: {snvs} genotyped model SNVs on {autosomes} autosomes, {blocks}"
    )))
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "ancestry_fine", Some("Fine-Grained Ancestry"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if !head.ran {
        return Ok(w);
    }
    let d = s.section("ancestry_fine").data;
    for (level, title) in LEVELS {
        let rs = rows(d, level)?;
        if rs.is_empty() {
            continue;
        }
        w.push(format!("  {title} (fraction, bootstrap range):"));
        let at = format!("{PATH}.{level}[]");
        for r in &rs {
            let group = crate::sections::ancestry::need_align(
                r,
                "group",
                50,
                crate::sections::ancestry::Align::Left,
                &at,
            )?;
            let frac = share(Some(need(r, "fraction", &at)?), &at)?;
            w.push(format!(
                "    {group} {}{}",
                pycompat::fmt::rjust(&frac, 5),
                spread(r, &at)?
            ));
        }
    }
    if let Some(line) = coverage(d)? {
        w.push(format!("  {line}"));
    }
    let lo = left_out(d)?;
    if !lo.is_empty() {
        w.push(format!("  {lo}"));
    }
    let lead = if has(d, "painting", PATH)? {
        "  Chromosome painting, share of the painted genome: "
    } else {
        "  Chromosome painting: "
    };
    w.push(format!("{lead}{}", painted(d)?));
    w.push(format!("  {ANCESTRY_FINE_NOTE}"));
    w.push(String::new());
    Ok(w)
}

/// The HTML report's card, when step 26b has a result: one table per
/// level, the painted shares, and the painting with its legend.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("ancestry_fine");
    if sec.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut c = Card {
        title: "Fine-Grained Ancestry".to_owned(),
        full: true,
        ..Card::default()
    };
    if shows_body(&sec) {
        let d = sec.data;
        for (level, title) in LEVELS {
            let at = format!("{PATH}.{level}[]");
            let mut cells = Vec::new();
            for r in rows(d, level)? {
                let range = spread(&r, &at)?;
                let range = range.trim_matches([' ', '(', ')']);
                cells.push(vec![
                    Cell::Text(need_text(&r, "group", &at)?),
                    Cell::Text(share(Some(need(&r, "fraction", &at)?), &at)?),
                    Cell::Text(if range.is_empty() { "." } else { range }.to_owned()),
                ]);
            }
            if !cells.is_empty() {
                c.body.extend([
                    Line::Raw(format!("    <h3>{}</h3>", e(title))),
                    Line::Table(Table {
                        head: ["Group", "Fraction", "Bootstrap range"]
                            .map(str::to_owned)
                            .to_vec(),
                        rows: cells,
                        layout: Layout::RowLines,
                        ..Table::default()
                    }),
                ]);
            }
        }
        if let Some(line) = coverage(d)? {
            c.body.push(Line::Para(line));
        }
        let lo = left_out(d)?;
        if !lo.is_empty() {
            c.body.push(Line::Para(lo));
        }
        c.body.push(Line::Stat(
            "Painted genome".to_owned(),
            Inline::Text(painted(d)?),
        ));
        if let Some(png) = get(d, "painting_png", PATH)?.filter(|v| truthy(v)) {
            c.body.push(Line::Raw(format!(
                "    <img alt=\"Chromosome painting: chromosomes 1 to 22, two haplotypes each, \
                 coloured by continental group\" style=\"max-width:100%\" \
                 src=\"data:image/png;base64,{}\">",
                e(&py(png)?)
            )));
            let at = format!("{PATH}.legend[]");
            let keys = list(d, "legend", PATH)?
                .iter()
                .map(|x| {
                    Ok(format!(
                        "<span style=\"color:{}\">&#9632;</span> {}",
                        css_colour(&need_text(x, "colour", &at)?),
                        e(&need_text(x, "group", &at)?)
                    ))
                })
                .collect::<Result<Vec<_>, Malformed>>()?;
            c.body.push(Line::Raw(format!(
                "    <p>{} <span style=\"color:#e1e1e1\">&#9632;</span> not painted</p>",
                keys.join(" ")
            )));
        }
        c.caveats.push(ANCESTRY_FINE_NOTE);
    }
    Ok(HtmlPart {
        cards: vec![html::card(&sec, c)?],
        files: Vec::new(),
    })
}

/// A legend colour as CSS: the `#rrggbb` the collector writes, else a fixed
/// grey. Escaping keeps it inside the attribute but would still let a `;`
/// add a declaration, such as one that hides the swatch.
fn css_colour(c: &str) -> &str {
    let hex = c.len() == 7 && c.starts_with('#') && c[1..].bytes().all(|b| b.is_ascii_hexdigit());
    if hex { c } else { "#808080" }
}
