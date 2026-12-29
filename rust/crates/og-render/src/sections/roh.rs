//! Step 11's runs of homozygosity: the segments, the long runs, F_ROH with
//! the nearest relationship band, and a run concentrated on one chromosome
//! (a possible uniparental isodisomy) with the imprinted regions it covers.

use pycompat::json::Value;

use crate::model::{
    Card, Colour, HtmlPart, Inline, Line, Malformed, Section, State, Summary, get, list, need, num,
    py, truthy,
};
use crate::notes::{self, ROH_BAND_NOTE, ROH_F_NOTE, ROH_NOTE, ROH_UPD_NOTE, ROH_UPD_SCOPE_NOTE};
use crate::{html, text};

const PATH: &str = "sections.roh.data";

/// docs/11-roh-analysis.md's single-segment table: a run over 10 Mb means
/// recent shared ancestry.
const ROH_RECENT_MB: f64 = 10.0;

/// One long run: its region and length, and the part left out in a band.
pub fn region(r: &Value, path: &str) -> Result<String, Malformed> {
    let mut out = format!(
        "{}  {} Mb",
        py(need(r, "region", path)?)?,
        py(need(r, "mb", path)?)?
    );
    if let Some(m) = get(r, "masked_mb", path)?.filter(|v| truthy(v)) {
        out += &format!(" ({} Mb in a band left out)", py(m)?);
    }
    Ok(out)
}

/// One line of [`lines`]: a sentence, or caveats joined by spaces, which
/// the HTML card shows under its title.
enum Item {
    Text(String),
    Caveats(Vec<&'static str>),
}

fn items(d: &Section<'_>) -> Result<Vec<Item>, Malformed> {
    let mut out = Vec::new();
    let scope = d.get("scope")?.filter(|v| truthy(v));
    let scope_partial = match scope {
        Some(sc) => get(sc, "partial", &format!("{PATH}.scope"))?.is_some_and(truthy),
        None => false,
    };
    let scope_autosomes = match scope {
        Some(sc) => list(
            get(sc, "autosomes", &format!("{PATH}.scope"))?,
            &format!("{PATH}.scope.autosomes"),
        )?
        .len(),
        None => 0,
    };
    let f_roh = d.get("f_roh")?.filter(|v| num(Some(v)).is_some());
    if let Some(f) = f_roh {
        let band = match d.get("relationship")?.filter(|v| truthy(v)) {
            Some(b) => py(b)?,
            None if scope_partial => "no band (partial or unverified chromosome scope)".to_owned(),
            None => "no band (one chromosome holds most of the runs)".to_owned(),
        };
        let long = d.get("long_mb")?.map_or(Ok("None".to_owned()), py)?;
        let over = if scope_partial && scope_autosomes > 0 {
            format!(", over {scope_autosomes} covered autosomes")
        } else {
            String::new()
        };
        out.push(Item::Text(format!(
            "F_ROH: {} ({long} Mb in runs of 5 Mb or more{over}); nearest: {band}",
            pycompat::fmt::fixed(num(Some(f)).unwrap_or_default(), 4)
        )));
    }
    // A run this long comes from an ancestor a few generations back, so it
    // is a sign of related parents whatever F_ROH's band says. A one-
    // chromosome flag has its own reading (isodisomy or shared ancestry).
    let largest = num(d.get("largest_mb")?).unwrap_or_default();
    // The collector compares the unrounded length; an older summary has only the rounded one.
    let recent = match d.get("largest_recent")? {
        Some(v) => truthy(v),
        None => largest >= ROH_RECENT_MB,
    };
    if recent && !d.get("upd_flag")?.is_some_and(truthy) {
        // With part of the autosomes, the one-chromosome pattern was not assessed, not ruled out.
        let reading = if scope_partial {
            "points to recent shared ancestry between the parents, or to a one-chromosome pattern \
             the covered chromosomes cannot rule out"
        } else {
            "points to recent shared ancestry between the parents, whatever the band"
        };
        out.push(Item::Text(format!(
            "Largest autosomal run {} Mb: a run of 10 Mb or more {reading}",
            pycompat::fmt::fixed(largest, 1)
        )));
    }
    if let Some(sc) = scope
        && let Some(note) = get(sc, "note", &format!("{PATH}.scope"))?.filter(|v| truthy(v))
    {
        out.push(Item::Text(py(note)?));
    }
    if let Some(u) = d.get("upd_flag")?.filter(|v| truthy(v)) {
        let p = format!("{PATH}.upd_flag");
        let chrom = py(need(u, "chrom", &p)?)?;
        out.push(Item::Text(format!(
            "** {chrom} carries {} Mb, more than 50% of the length in runs of 5 Mb or more: both copies may \
             come from one parent (uniparental isodisomy) **",
            py(need(u, "mb", &p)?)?
        )));
        if let Some(note) = get(u, "note", &p)?.filter(|v| truthy(v)) {
            out.push(Item::Text(py(note)?));
        }
        let imprinted = get(u, "imprinted", &p)?;
        for r in list(imprinted, &format!("{p}.imprinted"))? {
            let q = format!("{p}.imprinted[]");
            let region = py(need(r, "region", &q)?)?;
            let mat = py(need(r, "maternal_upd", &q)?)?;
            let pat = py(need(r, "paternal_upd", &q)?)?;
            let pmid = py(need(r, "pmid", &q)?)?;
            if mat == "-" && pat == "-" {
                out.push(Item::Text(format!(
                    "Imprinted region on {chrom}: {region} (PMID {pmid})"
                )));
            } else {
                out.push(Item::Text(format!(
                    "Imprinted {region}: from the mother: {mat}; from the father: {pat} (PMID {pmid})"
                )));
            }
        }
        if !imprinted.is_some_and(truthy) {
            out.push(Item::Text(format!(
                "The summary lists no imprinted region on {chrom} (assets/imprinted_regions.tsv names \
                 whole chromosomes, not exact spans); a recessive variant in the run, if there is one, \
                 would read homozygous (check copy number: a deletion of one copy reads the same)"
            )));
        }
        out.push(Item::Caveats(vec![ROH_UPD_NOTE]));
    }
    if f_roh.is_some() {
        let mut c = vec![ROH_F_NOTE, ROH_UPD_SCOPE_NOTE];
        if d.get("relationship")?.is_some_and(truthy) {
            c.push(ROH_BAND_NOTE);
        }
        out.push(Item::Caveats(c));
    }
    if let Some(m) = d.get("masked_mb")?.filter(|v| truthy(v)) {
        out.push(Item::Text(format!(
            "Left out in centromere and heterochromatin bands: {} Mb",
            py(m)?
        )));
    }
    if let Some(n) = d.get("sex_chromosome_segments")?.filter(|v| truthy(v)) {
        out.push(Item::Text(format!(
            "Segments on chrX/chrY, not counted: {}",
            py(n)?
        )));
    }
    let key = notes::roh_note_key(d.get("af_used")?);
    out.push(Item::Caveats(vec![notes::text(key).unwrap_or(ROH_NOTE)]));
    Ok(out)
}

/// The relationship bands of parents related as first cousins or closer
/// (og summary collect's `roh_band`).
const CLOSE_BANDS: [&str; 3] = ["(F 1/16)", "(F 1/8)", "(F 1/4)"];

/// A result of this block to take to a doctor: the badge the HTML card
/// shows and the line the Clinical chapter points here with.
pub struct Flag {
    pub badge: String,
    pub line: String,
}

/// What this block, filed in the Ancestry chapter, holds that is a clinical
/// finding: a possible uniparental isodisomy, and runs of homozygosity at
/// the level of parents related as first cousins or closer. Both raise the
/// chance of a recessive condition, and a UPD over an imprinted region can
/// cause an imprinting disorder (ACMG, Genet Med 2020;22:1133 and
/// 2013;15:150). `mark` is the scope mark of the ROH result: the line on the
/// parents carries it, as its band does in this block. Empty when the step
/// did not run.
pub fn clinical_flags(d: &Section<'_>, mark: Option<&str>) -> Result<Vec<Flag>, Malformed> {
    let mut out = Vec::new();
    if !d.state.ran() {
        return Ok(out);
    }
    if let Some(u) = d.get("upd_flag")?.filter(|v| truthy(v)) {
        let p = format!("{PATH}.upd_flag");
        let chrom = py(need(u, "chrom", &p)?)?;
        let imprinted = !list(get(u, "imprinted", &p)?, &format!("{p}.imprinted"))?.is_empty();
        out.push(Flag {
            badge: format!("possible uniparental isodisomy ({chrom})"),
            line: format!(
                "{chrom}: possible uniparental isodisomy (both copies may come from one parent){}",
                if imprinted {
                    "; this chromosome has a listed imprinted region"
                } else {
                    ""
                }
            ),
        });
    }
    if let Some(b) = d.get("relationship")?.filter(|v| truthy(v)) {
        let band = py(b)?;
        if CLOSE_BANDS.iter().any(|c| band.contains(c)) {
            out.push(Flag {
                badge: "parents related as first cousins or closer".to_owned(),
                line: format!(
                    "Runs of homozygosity at the level expected for parents related as {band}: \
                     a higher chance of a recessive condition{}",
                    mark.map_or_else(String::new, |m| format!(" ({m})"))
                ),
            });
        }
    }
    Ok(out)
}

/// The lines under the headline, the same in both reports.
pub fn lines(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    Ok(items(d)?
        .into_iter()
        .map(|i| match i {
            Item::Text(t) => t,
            Item::Caveats(c) => c.join(" "),
        })
        .collect())
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "roh", Some("Runs of Homozygosity"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let d = s.section("roh");
        let long = list(
            Some(d.need("autosomal_over_5mb")?),
            &format!("{PATH}.autosomal_over_5mb"),
        )?;
        w.push(format!(
            "  Segments: {}  Total: {} Mb  Largest: {} Mb",
            py(d.need("segments")?)?,
            py(d.need("total_mb")?)?,
            py(d.need("largest_mb")?)?
        ));
        w.push(format!("  Autosomal ROH >= 5 Mb: {}", long.len()));
        for r in long {
            w.push(format!(
                "    {}",
                region(r, &format!("{PATH}.autosomal_over_5mb[]"))?
            ));
        }
        w.extend(lines(&d)?.into_iter().map(|l| format!("  {l}")));
        w.push(String::new());
    }
    Ok(w)
}

/// `f"{d.get(key, 0):.1f} Mb"`.
fn mb(d: &Section<'_>, key: &str) -> Result<String, Malformed> {
    let x = match d.get(key)? {
        None => 0.0,
        v => num(v).ok_or_else(|| Malformed(format!("{PATH}.{key} is not a number")))?,
    };
    Ok(format!("{} Mb", pycompat::fmt::fixed(x, 1)))
}

/// The HTML report's card, shown whether or not the step ran.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section("roh");
    let mut card = Card {
        title: "Runs of Homozygosity".to_owned(),
        ..Card::default()
    };
    if d.state.ran() || d.state == State::Other {
        let done = if d.state == State::Stale {
            ("Stale", Colour::Yellow)
        } else {
            ("Complete", Colour::State)
        };
        let long = list(
            d.get("autosomal_over_5mb")?,
            &format!("{PATH}.autosomal_over_5mb"),
        )?;
        let stat = |l: &str, v: String| Line::Stat(l.to_owned(), Inline::Text(v));
        card.body = vec![
            Line::Stat(
                "Status".to_owned(),
                Inline::Badge(done.0.to_owned(), done.1),
            ),
            stat("ROH total", mb(&d, "total_mb")?),
            stat("ROH largest segment", mb(&d, "largest_mb")?),
            stat(
                "Segments",
                d.get("segments")?.map_or(Ok("0".to_owned()), py)?,
            ),
            stat("Autosomal ROH >= 5 Mb", long.len().to_string()),
        ];
        for f in clinical_flags(&d, None)? {
            card.body.push(Line::Stat(
                "To discuss with a doctor".to_owned(),
                Inline::Badge(f.badge, Colour::Red),
            ));
        }
        for r in long {
            card.body.push(Line::Note(region(
                r,
                &format!("{PATH}.autosomal_over_5mb[]"),
            )?));
        }
        for i in items(&d)? {
            match i {
                Item::Text(t) => card.body.push(Line::Note(t)),
                Item::Caveats(c) => card.caveats.extend(c),
            }
        }
    }
    Ok(HtmlPart {
        cards: vec![html::card(&d, card)?],
        files: Vec::new(),
    })
}
