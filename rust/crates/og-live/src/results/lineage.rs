use super::*;
use crate::widgets;
use og_render::sections::{ancestry_fine, ancient, archaic, haplogroups, roh, y_tree, ystr};
use pycompat::fmt::fixed;
use pycompat::text::b64encode as base64;

fn share(v: &Value) -> String {
    num(Some(v)).map_or_else(|| ".".to_owned(), |n| format!("{}%", fixed(n * 100.0, 0)))
}

fn explore(d: &Value) -> Read<Value> {
    Ok(Value::Array(
        array(d, "explore")?
            .iter()
            .map(|x| {
                obj([
                    ("name", val(x, "name").clone()),
                    ("url", val(x, "url").clone()),
                ])
            })
            .collect(),
    ))
}

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "ancestry-fine" => {
            let d = summary.section("ancestry_fine").data;
            let mut rows = Vec::new();
            for (level, label) in ancestry_fine::LEVELS {
                rows.extend(ancestry_fine::rows(d, level)?.into_iter().map(|r| {
                    let (low, high) = (val(&r, "low"), val(&r, "high"));
                    // No bootstrap (ANCESTRY_FINE_BOOTSTRAP=0): one mark, not ". to .".
                    let range = if num(Some(low)).is_none() && num(Some(high)).is_none() {
                        ".".to_owned()
                    } else {
                        format!("{} to {}", share(low), share(high))
                    };
                    vec![
                        label.into(),
                        cell(val(&r, "group")),
                        share(val(&r, "fraction")),
                        range,
                    ]
                }));
            }
            out.table(&["Level", "Group", "Share", "Bootstrap range"], rows);
            out.fact("Chromosome painting", ancestry_fine::painted(d)?);
            // A group the panel cannot model is spread over the groups shown:
            // the reports name it, and so does this card.
            let left = ancestry_fine::left_out(d)?;
            if !left.is_empty() {
                out.lines.push(left);
            }
        }
        "mt-haplogroup" => {
            let sec = summary.section("haplogroup");
            let two = haplogroups::two_lineages(&sec)?;
            let hg = cell(val(sec.data, "haplogroup"));
            out.fact(
                "Haplogroup",
                match &two {
                    Some(w) => format!("{hg} ({w})"),
                    None => hg,
                },
            );
            out.fact(
                "Fit to the tree (HaploGrep quality)",
                haplogroups::quality_text(&sec)?,
            );
            out.fact(
                "Two mtDNA haplogroups in the reads",
                haplogroups::contamination_text(&sec)?,
            );
            // The links would lead to a branch the reads may not support.
            if two.is_none() {
                out.extra("explore", explore(sec.data)?);
            }
        }
        "y-chromosome" => {
            let y = summary.section("y_haplogroup").data;
            let t = summary.section("y_tree").data;
            if truthy(y) {
                out.facts(
                    y,
                    &[
                        ("Haplogroup (Yleaf)", "haplogroup"),
                        ("QC score", "qc_score"),
                    ],
                );
                out.extra("explore", explore(y)?);
            }
            if truthy(t) {
                out.fact(
                    format!("Placement on {}", text(val(t, "tree"))),
                    cell(val(t, "haplogroup")),
                );
                if let Some(b) = y_tree::breadth_text(t)? {
                    out.fact("Path breadth", b);
                }
                if let Some(cf) = y_tree::conflict_text(t)? {
                    out.fact("Conflict", cf);
                }
                // The named contradictions, as the reports show them: the
                // counts alone do not say which SNPs to check.
                for (label, key) in y_tree::ANCESTRAL {
                    let v = string(t, key);
                    if !v.is_empty() && v != "." {
                        out.fact(label, v);
                    }
                }
                if let Some(l) = y_tree::lineage_text(t)? {
                    out.fact("Lineage check", l);
                }
                out.fields_table(
                    &[
                        "Level",
                        "Branch",
                        "Derived",
                        "Ancestral",
                        "No call",
                        "Ancestral SNPs",
                    ],
                    array(t, "path")?,
                    &[
                        "Level",
                        "Branch",
                        "Derived",
                        "Ancestral",
                        "No_call",
                        "Ancestral_SNPs",
                    ],
                );
                out.extra("widget", widgets::y_path(t));
            }
            let ys = summary.section("y_str").data;
            let markers = array(ys, "markers")?;
            if !markers.is_empty() {
                out.fact(
                    "Y-STR markers read",
                    markers
                        .iter()
                        .filter(|m| truthy(val(m, "count")))
                        .count()
                        .to_string(),
                );
                out.lines.push(ystr::counts(ys)?);
            }
        }
        "archaic" => {
            let d = summary.section("archaic").data;
            out.fact(
                "Neanderthal",
                format!("{}%", text(val(d, "neanderthal_percent"))),
            );
            out.fact(
                "Denisovan",
                format!("{}%", text(val(d, "denisovan_percent"))),
            );
            out.lines = archaic::lines(d)?;
        }
        "ancient" => {
            let d = summary.section("ancient").data;
            let nearest = array(d, "nearest")?;
            // A group of one or two people has a noisy mean: show how many.
            out.fields_table(
                &[
                    "Rank",
                    "Group",
                    "Dates (range of sample estimates)",
                    "Country",
                    "People",
                    "Distance",
                ],
                &nearest[..nearest.len().min(10)],
                &["rank", "group", "dates", "country", "n", "distance"],
            );
            out.fact(
                "Sites used",
                format!(
                    "{} of {}",
                    text(val(d, "sites_used")),
                    text(val(d, "panel_sites"))
                ),
            );
            out.lines.extend(ancient::site_line(d)?);
            let svg = string(d, "plot_svg");
            if !svg.trim().is_empty() {
                // Historical summaries may hold raw SVG, not the collector's base64.
                let body = if svg.trim_start().starts_with('<') {
                    base64(svg.as_bytes())
                } else {
                    svg.to_owned()
                };
                out.extra(
                    "image",
                    obj([
                        (
                            "alt",
                            s("PCA of ancient genomes with this genome projected"),
                        ),
                        ("src", s(&format!("data:image/svg+xml;base64,{body}"))),
                    ]),
                );
            }
        }
        "roh" => {
            let sec = summary.section("roh");
            let d = sec.data;
            out.fact("Segments", cell(val(d, "segments")));
            out.fact("Total", format!("{} Mb", text(val(d, "total_mb"))));
            out.fact("Largest", format!("{} Mb", text(val(d, "largest_mb"))));
            out.facts(d, &[("F_ROH", "f_roh"), ("Nearest band", "relationship")]);
            out.lines = roh::lines(&sec)?;
            out.attention = truthy(val(d, "upd_flag"));
        }
        _ => unreachable!(),
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The live card shows HaploGrep's fit beside the haplogroup, as both
    /// reports do.
    #[test]
    fn the_mt_haplogroup_card_shows_the_fit_to_the_tree() {
        let summary = Summary::parse(
            r#"{"sections": {"haplogroup": {"state": "ok", "data":
                {"haplogroup": "H1a", "quality": "0.8512", "explore": []}}}}"#,
        )
        .unwrap();
        let out = card("mt-haplogroup", &summary).unwrap();
        let facts = format!("{:?}", out.facts);
        assert!(
            facts.contains("Fit to the tree (HaploGrep quality)"),
            "{facts}"
        );
        assert!(
            facts.contains(
                "0.8512 on phylotree-fu-rcrs@1.2: moderate, so the haplogroup is tentative"
            ),
            "{facts}"
        );
    }
}
