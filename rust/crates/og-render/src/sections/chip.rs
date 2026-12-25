//! Step 49's clonal haematopoiesis (CHIP): the calls, the read-support limit
//! at this depth, and the genes too shallow to read.

use pycompat::json::Value;

use crate::model::{
    Card, HtmlPart, Inline, Line, Malformed, Section, State, Summary, get, list, need, num, py,
    truthy,
};
use crate::notes::CHIP_NOTE;
use crate::{html, text};

/// U2AF1 with no read-support limit: on the default GRCh38 reference more
/// depth does not help (docs/49-chip.md, "U2AF1 on the default reference").
/// The summary does not say which reference the run used, so this line comes
/// after the coverage line, which still names U2AF1 for a masked reference.
pub const U2AF1_NOT_READ: &str = "U2AF1 on the default GRCh38 reference: a false copy of it on chr21 leaves its reads at mapping quality 0, so more depth does not help; realign to the masked reference (setup.sh --masked-reference) to read it. No call at S34 or Q157 does not rule one out.";

const PATH: &str = "sections.chip.data";

fn calls<'a>(d: &Section<'a>) -> Result<&'a [Value], Malformed> {
    list(d.get("calls")?, &format!("{PATH}.calls"))
}

/// Older summaries carry no separate list.
pub fn high_fraction_hotspots<'a>(d: &Section<'a>) -> Result<&'a [Value], Malformed> {
    list(
        d.get("high_fraction_hotspots")?,
        &format!("{PATH}.high_fraction_hotspots"),
    )
}

/// `f"{x:.0f}"` of a number of the summary.
fn whole(v: &Value, key: &str) -> Result<String, Malformed> {
    num(Some(v))
        .map(|x| pycompat::fmt::fixed(x, 0))
        .ok_or_else(|| Malformed(format!("{PATH}.{key} is not a number")))
}

/// Whether the summary has the hotspot column: a gene counted only at its
/// hotspots is then read over its hotspot codons' bases. An older summary
/// reads every gene over its coding bases.
fn by_hotspot(d: &Section<'_>) -> Result<bool, Malformed> {
    Ok(match d.get("genes")? {
        Some(Value::Array(genes)) => genes.iter().any(|gene| {
            matches!(
                get(gene, "hotspot_depth", "sections.chip.data.genes[]"),
                Ok(Some(_))
            )
        }),
        _ => false,
    })
}

/// The read-support sentence: the VAF at which a clone shows 3 reads with
/// the change 8 times in 10, averaged over the bases of a gene and then the
/// median over the genes (the caller finds fewer),
/// or that no gene has the depth to find a clone.
fn read_support_line(
    d: &Section<'_>,
    shares_present: bool,
    n_calls: usize,
) -> Result<String, Malformed> {
    let by_hotspot = by_hotspot(d)?;
    match d.get("median_limit")?.filter(|v| !matches!(v, Value::Null)) {
        Some(l) => {
            let pct = num(Some(l))
                .ok_or_else(|| Malformed(format!("{PATH}.median_limit is not a number")))?;
            if shares_present {
                // The share line after this one says which bases are
                // assessed.
                let bases = if by_hotspot {
                    "assessed base ("
                } else {
                    "coding base and splice site (CDS plus 10 bp; "
                };
                return Ok(format!(
                    "Read-support limit: at a VAF of about {}%, a clone in the median CHIP gene has enough reads with the change 8 times in 10, calculated from the depth at each {bases}median gene depth {}x). The caller and its filters can miss more, and a call at a VAF of 35% or more is outside the CHIP count, so below about 25x a clone near that VAF is counted less often still. No call here does not rule out CHIP.",
                    pycompat::fmt::fixed(pct * 100.0, 0),
                    whole(d.need("median_depth")?, "median_depth")?
                ));
            }
            let bases = if by_hotspot {
                "assessed bases (its coding bases and splice sites, CDS plus 10 bp, or its hotspot codons' bases for a gene counted only at its hotspots)"
            } else {
                "coding bases and splice sites (CDS plus 10 bp)"
            };
            Ok(format!(
                "Read-support limit: in the median CHIP gene, a clone of VAF about {}% or more shows at \
                 least 3 reads with the change 8 times in 10, averaged over the gene's {bases}, \
                 each at its own depth (median gene depth {}x); the \
                 caller and its filters find fewer. CHIP starts at a \
                 VAF of 2%: smaller clones are likely missed, so no call does not rule one out.",
                pycompat::fmt::fixed(pct * 100.0, 0),
                whole(d.need("median_depth")?, "median_depth")?
            ))
        }
        // A call can have the reads at its own position while no gene has
        // them across its coding bases: the call stands, the rest is open.
        None if n_calls > 0 => Ok(format!(
            "No CHIP gene has the depth for a gene-wide read-support limit. The call{} above still {} for review, but the rest of the screen has no result either way.",
            if n_calls == 1 { "" } else { "s" },
            if n_calls == 1 { "stands" } else { "stand" }
        )),
        None => Ok("No CHIP gene has the depth to find a clone: no result either way.".to_owned()),
    }
}

fn assessable_shares(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let Some(Value::Array(genes)) = d.get("genes")? else {
        return Ok(Vec::new());
    };
    let mut shares = Vec::new();
    for gene in genes {
        let fraction = match get(gene, "assessable_fraction", "sections.chip.data.genes[]")? {
            Some(Value::Str(value)) => pycompat::num::parse_float(value).ok(),
            value => num(value),
        };
        if let Some(fraction) = fraction.filter(|n| (0.0..=1.0).contains(n)) {
            let name = py(need(gene, "gene", "sections.chip.data.genes[]")?)?;
            shares.push(format!("{name} {}", pycompat::fmt::percent(fraction, 0)));
        }
    }
    Ok(shares)
}

/// The fewest reads at each counted hotspot codon, per gene with one
/// (`hotspot_depth` of the depth table: `V617F:31,K700:-`), as
/// `JAK2 V617F 31`. A codon under 3 reads, where no clone can show the 3
/// reads with the change a call needs, says so; `-` is a codon the
/// transcript does not hold.
fn hotspot_reads(d: &Section<'_>) -> Result<Vec<String>, Malformed> {
    let Some(Value::Array(genes)) = d.get("genes")? else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for gene in genes {
        let Some(Value::Str(cell)) = get(gene, "hotspot_depth", "sections.chip.data.genes[]")?
        else {
            continue;
        };
        if cell.is_empty() || cell == "." {
            continue;
        }
        let name = py(need(gene, "gene", "sections.chip.data.genes[]")?)?;
        for spot in cell.split(',') {
            let (label, reads) = spot.split_once(':').unwrap_or((spot, ""));
            out.push(match reads.parse::<u64>() {
                Ok(n) if n < 3 => format!("{name} {label} {n} (under 3 reads: not assessable)"),
                Ok(n) => format!("{name} {label} {n}"),
                Err(_) => format!("{name} {label} (not on the transcript: not assessable)"),
            });
        }
    }
    Ok(out)
}

/// Each filter Mutect2 can run with, as `og chip report --filters` names
/// it, and what a run without it lets through.
const FILTERS: [(&str, &str); 3] = [
    (
        "gnomad",
        "gnomAD's germline resource (an inherited variant can pass as a clone)",
    ),
    (
        "pon",
        "a panel of normals (a recurring sequencing artefact is not removed)",
    ),
    (
        "contamination",
        "the contamination estimate (another person's DNA in the sample can pass as a small clone)",
    ),
];

/// The filters the run lacked, or that it does not say, beside a call:
/// a missing filter lets more calls through and never hides one. The live
/// site's finding of a call shows the same line.
pub fn filters_line(d: &Section<'_>) -> Result<Option<String>, Malformed> {
    let used = match d.get("filters")? {
        None | Some(Value::Null) => {
            return Ok(Some(
                "This run does not record whether Mutect2 had gnomAD's germline resource, a panel of normals and the contamination estimate: without them an inherited variant, a sequencing artefact or another person's DNA can pass as a clone.".to_owned(),
            ));
        }
        Some(Value::Str(s)) => s.split(',').collect::<Vec<_>>(),
        Some(_) => return Err(Malformed(format!("{PATH}.filters is not a string"))),
    };
    let missing: Vec<&str> = FILTERS
        .iter()
        .filter(|(k, _)| !used.contains(k))
        .map(|(_, what)| *what)
        .collect();
    // FilterMutectCalls weighs the estimate by gnomAD's population frequency
    // (docs/49-chip.md, "How it decides", step 2).
    let unweighed = if used.contains(&"contamination") && !used.contains(&"gnomad") {
        " Without gnomAD the contamination estimate removes few calls, so another person's DNA in the sample can still pass as a small clone."
    } else {
        ""
    };
    Ok(match missing.len() {
        0 => None,
        n => Some(format!(
            "Mutect2 ran without {}.{unweighed} scripts/setup.sh --somatic-data installs {}.",
            missing.join("; without "),
            if n == 1 { "it" } else { "them" }
        )),
    })
}

/// The CHIP section's lines, the same in both reports, without the caveat:
/// the calls, the read-support limit, the genes too shallow to read and the
/// table of the other changes.
pub fn lines(d: &Section<'_>, sample: &str) -> Result<Vec<String>, Malformed> {
    let mut out = Vec::new();
    let calls = calls(d)?;
    for c in calls {
        let p = format!("{PATH}.calls[]");
        let f = |k: &str| need(c, k, &p).and_then(py);
        out.push(format!(
            "{} {}: VAF {} ({} of {} reads), {}",
            f("gene")?,
            f("protein_change")?,
            f("vaf")?,
            f("alt_reads")?,
            f("depth")?,
            f("note")?
        ));
    }
    let high = high_fraction_hotspots(d)?;
    if calls.is_empty() && high.is_empty() {
        out.push("No CHIP call.".to_owned());
    } else {
        if !high.is_empty() {
            let lead = if calls.is_empty() {
                "No CHIP call in the screened VAF range. "
            } else {
                ""
            };
            out.push(format!(
                "{lead}High-fraction hotspots for review outside the CHIP count:"
            ));
            for c in high {
                let p = format!("{PATH}.high_fraction_hotspots[]");
                let f = |k: &str| need(c, k, &p).and_then(py);
                out.push(format!(
                    "{} {}: VAF {} ({} of {} reads), FILTER {}. {}",
                    f("gene")?,
                    f("protein_change")?,
                    f("vaf")?,
                    f("alt_reads")?,
                    f("depth")?,
                    f("filter")?,
                    f("note")?
                ));
            }
        }
        out.extend(filters_line(d)?);
    }
    let shares = assessable_shares(d)?;
    out.push(read_support_line(
        d,
        !shares.is_empty(),
        calls.len() + high.len(),
    )?);
    let by_hotspot = by_hotspot(d)?;
    if !shares.is_empty() {
        out.push(if by_hotspot {
            format!(
                "Share of each gene's assessed bases (its coding bases and splice sites, CDS plus 10 bp, or its hotspot codons' bases for a gene counted only at its hotspots) assessable at the stated VAF: {}.",
                shares.join(", ")
            )
        } else {
            format!(
                "Share of each gene's coding bases and splice sites (CDS plus 10 bp) assessable at the stated VAF: {}.",
                shares.join(", ")
            )
        });
    }
    let spots = hotspot_reads(d)?;
    if !spots.is_empty() {
        out.push(format!(
            "Reads at each counted hotspot codon (the fewest over its 3 bases; a gene counted only at its hotspots is assessed there): {}.",
            spots.join(", ")
        ));
    }
    if let Some(nc) = d.get("not_covered")?.filter(|v| truthy(v)) {
        let Value::Array(genes) = nc else {
            return Err(Malformed(format!("{PATH}.not_covered is not a list")));
        };
        let genes = genes.iter().map(py).collect::<Result<Vec<_>, _>>()?;
        out.push(format!(
            "{}: {}.",
            if shares.is_empty() {
                "Too shallow or not on the reference"
            } else if by_hotspot {
                "No read-support limit over the gene's assessed bases (too shallow or not on the reference)"
            } else {
                "No read-support limit for the whole gene (too shallow or not on the reference)"
            },
            genes.join(", ")
        ));
        // On the default reference U2AF1 is not a depth problem: its false
        // copy on chr21 leaves the reads at mapping quality 0.
        if genes.iter().any(|g| g == "U2AF1") {
            out.push(U2AF1_NOT_READ.to_owned());
        }
    }
    out.push(format!(
        "{} other protein changes listed, not counted: chip/{sample}_chip.tsv.",
        d.get("other")?.map_or(Ok("0".to_owned()), py)?
    ));
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "chip", Some("Clonal Haematopoiesis (CHIP, step 49)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let sample = py(s.need("sample")?)?;
        w.extend(
            lines(&s.section("chip"), &sample)?
                .into_iter()
                .map(|l| format!("  {l}")),
        );
        w.push(format!("  {CHIP_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the step ran or was meant to.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let d = s.section("chip");
    if d.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut card = Card {
        title: "Clonal Haematopoiesis (CHIP)".to_owned(),
        full: true,
        caveats: vec![CHIP_NOTE],
        ..Card::default()
    };
    if d.state.ran() || d.state == State::Other {
        let sample = py(s.need("sample")?)?;
        card.body.push(Line::Stat(
            "CHIP calls".to_owned(),
            Inline::Text(calls(&d)?.len().to_string()),
        ));
        card.body
            .extend(lines(&d, &sample)?.into_iter().map(Line::Para));
    }
    Ok(HtmlPart {
        cards: vec![html::card(&d, card)?],
        files: Vec::new(),
    })
}
